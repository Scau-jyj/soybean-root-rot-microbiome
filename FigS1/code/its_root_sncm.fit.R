sncm.fit <- function(spp, pool=NULL, stats=TRUE, taxon=NULL){
  require(minpack.lm)
  require(Hmisc)
  require(stats4)
  
  options(warn=-1)
  
  # 计算每个群落的平均个体数（测序深度）
  N <- mean(apply(spp, 1, sum))
  
  # 计算每个物种的平均相对丰度
  if(is.null(pool)){
    p.m <- apply(spp, 2, mean)
    p.m <- p.m[p.m != 0]
    p <- p.m/N
  } else {
    p.m <- apply(pool, 2, mean)
    p.m <- p.m[p.m != 0]
    p <- p.m/N
  }
  
  # 计算每个物种的出现频率
  spp.bi <- 1*(spp>0)
  freq <- apply(spp.bi, 2, mean)
  freq <- freq[freq != 0]
  
  # 合并丰度与频率，去除零值
  C <- merge(p, freq, by=0)
  C <- C[order(C[,2]),]
  C <- as.data.frame(C)
  C.0 <- C[!(apply(C, 1, function(y) any(y == 0))),]
  p <- C.0[,2]
  freq <- C.0[,3]
  names(p) <- C.0[,1]
  names(freq) <- C.0[,1]
  
  # 过滤极端丰度物种，提升数值稳定性
  keep <- p > 1e-5 & p < 0.999
  p <- p[keep]
  freq <- freq[keep]
  
  # 计算检测限
  d = 1/N
  
  # NLS拟合m值
  m.fit <- nlsLM(freq ~ pbeta(d, N*m*p, N*m*(1-p), lower.tail=FALSE), start=list(m=0.1))
  m.ci <- confint(m.fit, 'm', level=0.95)
  
  # 提取NLS结果作为MLE初始值
  m_init <- coef(m.fit)
  sigma_init <- sd(freq - fitted(m.fit))
  if(sigma_init <= 0) sigma_init <- 0.01
  
  # MLE拟合（数值稳定版）
  sncm.LL <- function(m, sigma){
    shape1 <- pmax(N * m * p, 1e-6)
    shape2 <- pmax(N * m * (1 - p), 1e-6)
    pred <- pbeta(d, shape1, shape2, lower.tail = FALSE)
    R <- freq - pred
    dens <- pmax(dnorm(R, 0, sigma), 1e-300)
    -sum(log(dens))
  }
  m.mle <- mle(sncm.LL, start=list(m=m_init, sigma=sigma_init), nobs=length(p))
  
  # AIC/BIC计算
  aic.fit <- AIC(m.mle, k=2)
  bic.fit <- BIC(m.mle)
  
  # 中性模型拟合优度
  freq.pred <- pbeta(d, N*coef(m.fit)*p, N*coef(m.fit)*(1-p), lower.tail=FALSE)
  Rsqr <- 1 - (sum((freq - freq.pred)^2))/(sum((freq - mean(freq))^2))
  RMSE <- sqrt(sum((freq-freq.pred)^2)/(length(freq)-1))
  pred.ci <- binconf(freq.pred*nrow(spp), nrow(spp), alpha=0.05, method="wilson", return.df=TRUE)
  
  # 二项模型
  bino.pred <- pbinom(d, N, p, lower.tail=FALSE)
  bino.LL <- function(mu, sigma){
    R = freq - bino.pred
    dens <- pmax(dnorm(R, mu, sigma), 1e-300)
    -sum(log(dens))
  }
  bino.mle <- mle(bino.LL, start=list(mu=0, sigma=sd(freq-bino.pred)), nobs=length(p))
  aic.bino <- AIC(bino.mle, k=2)
  bic.bino <- BIC(bino.mle)
  Rsqr.bino <- 1 - (sum((freq - bino.pred)^2))/(sum((freq - mean(freq))^2))
  RMSE.bino <- sqrt(sum((freq - bino.pred)^2)/(length(freq) - 1))
  bino.pred.ci <- binconf(bino.pred*nrow(spp), nrow(spp), alpha=0.05, method="wilson", return.df=TRUE)
  
  # 泊松模型
  pois.pred <- ppois(d, N*p, lower.tail=FALSE)
  pois.LL <- function(mu, sigma){
    R = freq - pois.pred
    dens <- pmax(dnorm(R, mu, sigma), 1e-300)
    -sum(log(dens))
  }
  pois.mle <- mle(pois.LL, start=list(mu=0, sigma=sd(freq-pois.pred)), nobs=length(p))
  aic.pois <- AIC(pois.mle, k=2)
  bic.pois <- BIC(pois.mle)
  Rsqr.pois <- 1 - (sum((freq - pois.pred)^2))/(sum((freq - mean(freq))^2))
  RMSE.pois <- sqrt(sum((freq - pois.pred)^2)/(length(freq) - 1))
  pois.pred.ci <- binconf(pois.pred*nrow(spp), nrow(spp), alpha=0.05, method="wilson", return.df=TRUE)
  
  # 结果输出
  if(stats==TRUE){
    fitstats <- data.frame(m=numeric(), m.ci=numeric(), m.mle=numeric(), maxLL=numeric(), binoLL=numeric(), poisLL=numeric(), Rsqr=numeric(), Rsqr.bino=numeric(), Rsqr.pois=numeric(), RMSE=numeric(), RMSE.bino=numeric(), RMSE.pois=numeric(), AIC=numeric(), BIC=numeric(), AIC.bino=numeric(), BIC.bino=numeric(), AIC.pois=numeric(), BIC.pois=numeric(), N=numeric(), Samples=numeric(), Richness=numeric(), Detect=numeric())
    fitstats[1,] <- c(coef(m.fit), coef(m.fit)-m.ci[1], m.mle@coef['m'], m.mle@details$value, bino.mle@details$value, pois.mle@details$value, Rsqr, Rsqr.bino, Rsqr.pois, RMSE, RMSE.bino, RMSE.pois, aic.fit, bic.fit, aic.bino, bic.bino, aic.pois, bic.pois, N, nrow(spp), length(p), d)
    return(fitstats)
  } else {
    A <- cbind(p, freq, freq.pred, pred.ci[,2:3], bino.pred, bino.pred.ci[,2:3])
    A <- as.data.frame(A)
    colnames(A) <- c('p', 'freq', 'freq.pred', 'pred.lwr', 'pred.upr', 'bino.pred', 'bino.lwr', 'bino.upr')
    if(is.null(taxon)){
      B <- A[order(A[,1]),]
    } else {
      B <- merge(A, taxon, by=0, all=TRUE)
      row.names(B) <- B[,1]
      B <- B[,-1]
      B <- B[order(B[,1]),]
    }
    return(B)
  }
}




