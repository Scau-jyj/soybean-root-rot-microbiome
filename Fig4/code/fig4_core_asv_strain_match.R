#!/usr/bin/env Rscript
# =============================================================================
#  Figure 4  Match the associated core ASVs to the cultured strain collection
#
#  Each core ASV retained by fig4_core_asv_association.R is compared with every
#  16S sequence in the strain collection by local alignment, in both orientations.
#  A match is retained when sequence identity is at least 97% over an alignment
#  of at least 200 bp. Strains without a sequence, or with a sequence shorter than
#  200 bp, cannot satisfy the length criterion and are skipped.
#
#  Input   output/fig4_sig_ASV.fasta        (from fig4_core_asv_association.R)
#          output/fig4_asv_associations_sig.csv
#          data/strain658.csv
#  Output  output/fig4_asv_strain_matches.csv    one row per ASV and strain
#          output/fig4_asv_strain_covered.csv    one row per matched ASV
#  Usage   Rscript code/fig4_core_asv_strain_match.R
#
#  Strains are identified by the original isolation code (原始编号), which is
#  unique across the collection. The culture collection number in the same sheet
#  is incomplete and not one-to-one, so it is not carried into the output.
# =============================================================================

suppressPackageStartupMessages({ library(Biostrings); library(pwalign) })

## ---- Project root -----------------------------------------------------------
if (!exists("FIG4_ROOT")) {
  FIG4_ROOT <- "."
  if (!dir.exists(file.path(FIG4_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG4_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIG4_ROOT, "data")
DIR_OUT  <- file.path(FIG4_ROOT, "output")

K       <- 8     # k-mer length for the pre-screen
MIN_K   <- 30    # shared k-mers required before an alignment is attempted
MIN_ID  <- 97    # percent identity
MIN_LEN <- 200   # alignment length in bp

fa_path <- file.path(DIR_OUT, "fig4_sig_ASV.fasta")
if (!file.exists(fa_path))
  stop("Run code/fig4_core_asv_association.R first: fig4_sig_ASV.fasta is missing.",
       call. = FALSE)

fa <- readDNAStringSet(fa_path)
names(fa) <- sub("\\s.*$", "", names(fa))

st <- read.csv(file.path(DIR_DATA, "strain658.csv"),
               stringsAsFactors = FALSE, check.names = FALSE)
st$seq <- toupper(trimws(st[["16S序列"]]))
st$seq[is.na(st$seq)] <- ""
st$len <- nchar(st$seq)
st$usable <- grepl("^[ACGT]+$", st$seq) & st$len >= MIN_LEN
cat("strains in the collection:", nrow(st),
    " without a usable sequence:", sum(!st$usable),
    " compared (>= ", MIN_LEN, " bp):", sum(st$usable), "\n")

sm <- nucleotideSubstitutionMatrix(match = 2, mismatch = -3, baseOnly = TRUE)

kmer <- function(s) {
  n <- nchar(s)
  if (n < K) return(character(0))
  unique(substring(s, 1:(n - K + 1), K:n))
}

idx <- which(st$usable)
pos <- lapply(st$seq[idx], function(s) DNAString(s))
rev <- lapply(pos, reverseComplement)
kpos <- lapply(st$seq[idx], kmer)
krev <- lapply(lapply(rev, as.character), kmer)

res <- vector("list", length(fa))
n_cand <- 0L
t0 <- Sys.time()
for (i in seq_along(fa)) {
  ak <- kmer(as.character(fa[[i]]))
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
      ## Alignment length is taken from the pattern side. aligned() returns the
      ## full subject sequence, which would report the strain length (up to
      ## 1,500 bp) as the alignment length and defeat the 200 bp threshold.
      L <- nchar(as.character(pattern(aln)))
      if (is.na(p) || p < MIN_ID || L < MIN_LEN) next
      j <- idx[m]
      hit[[length(hit) + 1]] <- data.frame(
        ASV_ID        = names(fa)[i],
        strain_orig   = st[["原始编号"]][j],
        annotation    = ifelse(is.na(st[["注释信息"]][j]), "", st[["注释信息"]][j]),
        strain_len_bp = st$len[j],
        strand        = dirn,
        identity_pct  = round(p, 2),
        aln_len_bp    = L,
        stringsAsFactors = FALSE)
    }
  }
  if (length(hit)) res[[i]] <- do.call(rbind, hit)
  if (i %% 20 == 0 || i == length(fa))
    cat("  ASV", i, "/", length(fa), " candidate alignments so far", n_cand,
        " elapsed", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}

res <- do.call(rbind, res)
cat("\nalignments attempted:", n_cand, "\n")
if (is.null(res)) stop("No ASV reached the identity and length thresholds.", call. = FALSE)

## One row per ASV x strain, keeping the best alignment
res <- res[order(res$ASV_ID, res$strain_orig, -res$identity_pct, -res$aln_len_bp), ]
res <- res[!duplicated(res[, c("ASV_ID", "strain_orig")]), ]
cat("matches retained:", nrow(res),
    " ASVs matched:", length(unique(res$ASV_ID)),
    " strains matched:", length(unique(res$strain_orig)), "\n")
cat("identity range:", range(res$identity_pct),
    " alignment length range:", range(res$aln_len_bp), "\n")

## ---- Attach the association that defines each ASV --------------------------
sig <- read.csv(file.path(DIR_OUT, "fig4_asv_associations_sig.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
names(sig) <- c("ASV_ID", "Phylum", "Class", "Order", "Family", "Genus",
                "Pathogen", "Compartment", "Stage_block", "n", "m", "rho", "P", "q")
sig$rho_num <- as.numeric(sig$rho)

## For each ASV take the association with the largest absolute rho, and list
## every pathogen the ASV is associated with
best <- do.call(rbind, lapply(split(sig, sig$ASV_ID), function(s) {
  b <- s[which.max(abs(s$rho_num)), ]
  data.frame(ASV_ID = b$ASV_ID, Phylum = b$Phylum, Class = b$Class,
             Order = b$Order, Family = b$Family, Genus = b$Genus,
             Pathogen = paste(sort(unique(s$Pathogen)), collapse = "; "),
             Compartment = b$Compartment, Stage_block = b$Stage_block,
             rho = b$rho, q = b$q, n_assoc = nrow(s),
             stringsAsFactors = FALSE)
}))

## ---- Name of the genus assigned to a strain ---------------------------------
## The annotation field mixes plain genus names, full taxonomies and short
## descriptions, so the genus is read as the first usable token.
genus_of_annotation <- function(a) {
  if (is.na(a) || !nzchar(trimws(a))) return("")
  if (grepl("g__", a)) {
    parts <- strsplit(a, ";", fixed = TRUE)[[1]]
    g <- parts[grepl("^\\s*g__", parts)]
    if (length(g)) return(trimws(sub("^\\s*g__", "", g[length(g)])))
  }
  parts <- trimws(strsplit(a, ";", fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  parts <- parts[!grepl("^[kpcodf]__", parts)]
  parts <- gsub("\\([^)]*\\)", "", parts)          # Dyadobacter(100) -> Dyadobacter
  parts <- trimws(parts)
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return("")
  ## skip a family name if it precedes the genus
  if (grepl("aceae$", parts[1]) && length(parts) > 1) parts <- parts[-1]
  parts[1]
}

out <- merge(res, best, by = "ASV_ID", all.x = FALSE, sort = FALSE)
out$strain_genus <- vapply(out$annotation, genus_of_annotation, character(1), USE.NAMES = FALSE)

## The ASV genus can carry several names (A-B), any of which may match
## Case is folded by hand: grepl(fixed = TRUE) ignores ignore.case
genus_match <- function(asv_g, st_g) {
  if (!nzchar(asv_g) || !nzchar(st_g)) return(NA_character_)
  toks <- strsplit(gsub("/", "-", asv_g), "-", fixed = TRUE)[[1]]
  toks <- toks[nchar(toks) >= 4]
  if (!length(toks)) return(NA_character_)
  s <- tolower(st_g)
  if (any(vapply(toks, function(t) grepl(tolower(t), s, fixed = TRUE),
                 logical(1)))) "yes" else "no"
}
out$genus_match <- mapply(genus_match, out$Genus, out$strain_genus, USE.NAMES = FALSE)

## Ties in identity are broken by the strain name in byte order, so the row
## order and the strain quoted as the best match do not depend on the locale.
out <- out[order(out$Pathogen,
                 factor(out$Compartment, levels = c("Root", "Rhizosphere")),
                 match(out$Stage_block, c("Seedling", "Podding", "Maturity", "All")),
                 -abs(as.numeric(out$rho)), out$ASV_ID, -out$identity_pct,
                 out$strain_orig, method = "radix"), ]

final <- data.frame(
  `ASV ID`                = out$ASV_ID,
  Phylum                  = out$Phylum,
  Class                   = out$Class,
  Order                   = out$Order,
  Family                  = out$Family,
  Genus                   = out$Genus,
  Pathogen                = out$Pathogen,
  Compartment             = out$Compartment,
  `Stage block`           = out$Stage_block,
  rho                     = out$rho,
  `q (BH)`                = out$q,
  `N associations`        = out$n_assoc,
  `Strain (original ID)`  = out$strain_orig,
  `Strain annotation`     = out$annotation,
  `Strain length (bp)`    = out$strain_len_bp,
  Strand                  = out$strand,
  `Identity (%)`          = sprintf("%.2f", out$identity_pct),
  `Alignment length (bp)` = out$aln_len_bp,
  `Genus match`           = out$genus_match,
  check.names = FALSE, stringsAsFactors = FALSE)

write.csv(final, file.path(DIR_OUT, "fig4_asv_strain_matches.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

cat("\nrows written:", nrow(final),
    " ASVs:", length(unique(final[["ASV ID"]])),
    " strains:", length(unique(final[["Strain (original ID)"]])), "\n")
cat("genus match: yes", sum(final[["Genus match"]] == "yes", na.rm = TRUE),
    " no", sum(final[["Genus match"]] == "no", na.rm = TRUE),
    " not assessable", sum(is.na(final[["Genus match"]])), "\n")

## ---- One row per matched ASV, for the sentence that quotes the count --------
covered <- do.call(rbind, lapply(split(final, final[["ASV ID"]]), function(s) {
  b <- s[which.max(as.numeric(s[["Identity (%)"]])), ]
  data.frame(
    `ASV ID`                = b[["ASV ID"]],
    Phylum                  = b[["Phylum"]],
    Class                   = b[["Class"]],
    Order                   = b[["Order"]],
    Family                  = b[["Family"]],
    Genus                   = b[["Genus"]],
    Pathogen                = b[["Pathogen"]],
    Compartment             = b[["Compartment"]],
    `Stage block`           = b[["Stage block"]],
    rho                     = b[["rho"]],
    `q (BH)`                = b[["q (BH)"]],
    `N strains`             = nrow(s),
    `Best strain (original ID)` = b[["Strain (original ID)"]],
    `Best identity (%)`     = b[["Identity (%)"]],
    `Longest alignment (bp)` = max(as.integer(s[["Alignment length (bp)"]])),
    check.names = FALSE, stringsAsFactors = FALSE)
}))
covered <- covered[order(covered$Pathogen,
                         factor(covered$Compartment, levels = c("Root", "Rhizosphere")),
                         match(covered[["Stage block"]], c("Seedling", "Podding", "Maturity", "All")),
                         -abs(as.numeric(covered$rho)), covered[["ASV ID"]]), ]

write.csv(covered, file.path(DIR_OUT, "fig4_asv_strain_covered.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("ASVs with at least one strain:", nrow(covered),
    " of", length(unique(sig$ASV_ID)), " associated ASVs\n")

print(utils::head(final[, c("ASV ID", "Pathogen", "Compartment", "Strain (original ID)",
                            "Strain annotation", "Identity (%)", "Alignment length (bp)")], 8),
      row.names = FALSE)
