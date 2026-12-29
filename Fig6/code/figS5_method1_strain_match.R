#!/usr/bin/env Rscript
# =============================================================================
#  Figure S5, method 1: strain-anchored ASVs
#
#  The 16S rRNA sequences of the 83 reproducible inhibitors (round-2 dual-culture
#  screening against Fusarium sp. QL1-1, recorded in strain_collection.csv as
#  round2_dual_culture = strong / exceptionally_strong / weak) are compared with every core
#  ASV by local alignment, in both orientations. An ASV is anchored when at
#  least one inhibitor matches it at >= 97% identity over an alignment covering
#  >= 90% of the ASV length.
#
#  Input   data/strain_collection.csv            isolate collection with the round-2
#                                                dual-culture outcome and 16S sequences
#          data/core1683_ASV.fasta               representative sequences of the 1683
#                                                16S core ASVs (root 1001 + rhizosphere
#                                                1312, union 1683)
#          data/16s_ASV_taxonomy.csv             ASV taxonomy
#  Output  data/method1_99.csv                   one row per anchored ASV, best hit
#          output/figS5_method1_pairs.csv        every qualifying ASV x strain pair
#  Usage   Rscript code/figS5_method1_strain_match.R
#
#  The result was cross-validated against BLASTn (BLAST+ 2.17.0, task blastn,
#  E <= 1e-5) with the same identity and coverage thresholds; both approaches
#  return the same 268 qualifying pairs and 99 anchored ASVs.
# =============================================================================

suppressPackageStartupMessages({ library(Biostrings); library(pwalign) })

## ---- Project root -----------------------------------------------------------
if (!exists("FIG6_ROOT")) {
  FIG6_ROOT <- "."
  if (!dir.exists(file.path(FIG6_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG6_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIG6_ROOT, "data")
DIR_OUT  <- file.path(FIG6_ROOT, "output")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

MIN_ID   <- 97     # percent identity
COV_MIN  <- 0.90   # fraction of the ASV length covered by the alignment
K        <- 8      # k-mer length for the pre-screen
MIN_K    <- 30     # shared k-mers required before an alignment is attempted

## Release labels of the 12 core strains (README, Strain identifiers). The two
## strain-anchored tables carry the collection numbers used by the other Fig. 6
## tables; strain_collection.csv keeps the original isolation codes, so the
## substitution is made here, at write time.
STRAIN_LABEL <- c(
  CD03 = "BAF32", G011N3 = "BM80", KLY11 = "BM4", KLY14 = "BG73",
  KLY7 = "BL06", LB10 = "BAW69", M2 = "BAS51", ZL05 = "BAF29",
  ZL11 = "BAF30", ZL18 = "BAO23", `Z-4` = "BAF31")

## ---- The 83 reproducible inhibitors -----------------------------------------
st <- read.csv(file.path(DIR_DATA, "strain_collection.csv"), stringsAsFactors = FALSE,
               check.names = FALSE)
round2_keep <- c("strong", "exceptionally_strong", "weak")
st$round2 <- trimws(st$round2_dual_culture)
rep <- st[st$round2 %in% round2_keep, ]
cat("reproducible inhibitors selected from the collection:", nrow(rep), "\n")

rep$seq <- toupper(trimws(rep$seq16s))
rep$seq[is.na(rep$seq)] <- ""
rep$len <- nchar(rep$seq)
rep$usable <- grepl("^[ACGT]+$", rep$seq) & rep$len >= 300
cat("with a usable sequence (>= 300 bp):", sum(rep$usable),
    " without:", sum(!rep$usable), "\n")

## ---- Core ASVs ---------------------------------------------------------------
## The fasta holds the representative sequence of every 16S core ASV, i.e. the
## union of the root (1001) and rhizosphere (1312) core lists.
fa <- readDNAStringSet(file.path(DIR_DATA, "core1683_ASV.fasta"))
names(fa) <- sub("\\s.*$", "", names(fa))
core_ids <- sub("^ASV_", "", names(fa))
stopifnot(length(fa) == 1683, !anyDuplicated(names(fa)))
cat("core ASV sequences:", length(fa),
    " length range:", range(width(fa)), "\n")

## ---- k-mer pre-screen and local alignment ------------------------------------
sm <- nucleotideSubstitutionMatrix(match = 2, mismatch = -3, baseOnly = TRUE)

kmer <- function(s) {
  n <- nchar(s)
  if (n < K) return(character(0))
  unique(substring(s, 1:(n - K + 1), K:n))
}

idx <- which(rep$usable)
pos <- lapply(rep$seq[idx], function(s) DNAString(s))
rev <- lapply(pos, reverseComplement)
kpos <- lapply(rep$seq[idx], kmer)
krev <- lapply(lapply(rev, as.character), kmer)

res <- vector("list", length(fa))
n_cand <- 0L
t0 <- Sys.time()
for (i in seq_along(fa)) {
  ak <- kmer(as.character(fa[[i]]))
  asv_len <- width(fa)[i]
  hit <- list()
  for (m in seq_along(idx)) {
    for (dirn in c("+", "-")) {
      sk <- if (dirn == "+") kpos[[m]] else krev[[m]]
      shared <- sum(ak %in% sk)
      if (shared < MIN_K) next
      n_cand <- n_cand + 1L
      subj <- if (dirn == "+") pos[[m]] else rev[[m]]
      aln <- pwalign::pairwiseAlignment(fa[[i]], subj, type = "local",
                                        substitutionMatrix = sm,
                                        gapOpening = 5, gapExtension = 2)
      p <- pwalign::pid(aln)
      ## Alignment length is taken from the pattern side, i.e. the ASV side, so
      ## that coverage is measured against the ASV rather than the strain.
      L <- nchar(as.character(pattern(aln)))
      if (is.na(p) || p < MIN_ID || L < COV_MIN * asv_len) next
      j <- idx[m]
      hit[[length(hit) + 1]] <- data.frame(
        ASV_ID      = names(fa)[i],
        strain      = rep$strain_id[j],
        strain_len  = rep$len[j],
        strand      = dirn,
        identity    = round(p, 2),
        aln_len     = L,
        asv_len     = asv_len,
        coverage    = round(L / asv_len, 3),
        stringsAsFactors = FALSE)
    }
  }
  if (length(hit)) res[[i]] <- do.call(rbind, hit)
  if (i %% 100 == 0 || i == length(fa))
    cat("  ASV", i, "/", length(fa), " candidate alignments so far", n_cand,
        " elapsed", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}

res <- do.call(rbind, res)
if (is.null(res)) stop("No ASV reached the identity and coverage thresholds.", call. = FALSE)
cat("\nalignments attempted:", n_cand, "\n")
cat("qualifying pairs:", nrow(res),
    " ASVs anchored:", length(unique(res$ASV_ID)),
    " strains with hits:", length(unique(res$strain)), "\n")

## One row per ASV x strain, keeping the best alignment
res <- res[order(res$ASV_ID, res$strain, -res$identity, -res$aln_len), ]
res <- res[!duplicated(res[, c("ASV_ID", "strain")]), ]

## collection numbers in place of the isolation codes (mapping above)
relab <- res$strain %in% names(STRAIN_LABEL)
res$strain[relab] <- unname(STRAIN_LABEL[res$strain[relab]])

write.csv(res, file.path(DIR_OUT, "figS5_method1_pairs.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

## ---- Best hit per ASV, with taxonomy -----------------------------------------
tax <- read.csv(file.path(DIR_DATA, "16s_ASV_taxonomy.csv"), stringsAsFactors = FALSE)
tid <- match(res$ASV_ID, tax$ASV_ID)
res$Phylum <- tax$Phylum[tid]
res$Family <- tax$Family[tid]
res$Genus  <- tax$Genus[tid]
for (cl in c("Phylum", "Family", "Genus")) {
  v <- as.character(res[[cl]])
  v[is.na(v)] <- ""
  v <- trimws(sub("^\\s*[a-z]__", "", v))
  v[v %in% c("uncultured", "unclassified", "unknown", "uncultured_bacterium")] <- ""
  res[[cl]] <- v
}

agg <- do.call(rbind, lapply(split(res, res$ASV_ID), function(d) {
  d <- d[order(-d$identity, -d$aln_len), ]
  data.frame(ASV = d$ASV_ID[1],
             n_strain = length(unique(d$strain)),
             best_strain = d$strain[1],
             best_pident = d$identity[1],
             best_aln = d$aln_len[1],
             Phylum = d$Phylum[1],
             Family = d$Family[1],
             Genus = d$Genus[1],
             stringsAsFactors = FALSE)
}))
agg <- agg[order(as.integer(sub("^ASV_", "", agg$ASV))), ]
agg$identity_cutoff <- MIN_ID
agg$coverage_cutoff <- round(COV_MIN * 100)
agg$criteria <- "identity>=97% & coverage>=90% of ASV length"

n1 <- nrow(agg)
cat("ASVs anchored:", n1, "(expected 99)\n")
stopifnot(n1 == 99)
outfile <- file.path(DIR_DATA, "method1_99.csv")
write.csv(agg, outfile, row.names = FALSE, fileEncoding = "UTF-8")
cat("[out] ", outfile, " rows:", n1, "\n")
cat("[out] ", file.path(DIR_OUT, "figS5_method1_pairs.csv"), "\n")
