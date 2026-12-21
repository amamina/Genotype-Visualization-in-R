# ------------------------------------------------------------------------
# Exploration of the 1000 Genomes Phase 3 chr22 phased VCF (GRCh38)
#
# Steps
#   1. Load a subset of the VCF
#   2. Describe the callset (variant density along the chromosome)
#   3. Classify variants (SNV / indel / other)
#   4. Encode biallelic SNVs as alternate-allele dosage (0/1/2)
#   5. Allele frequency spectrum
#   6. Genotype matrix, unpolarized (Figure 4a)
#   7. Minor-allele polarization + MAF filter + clustered matrix (Figure 4b)
#   8. PCA of the dosage matrix (illustrative: single chr22 window)
#
# Run from the repository root (in RStudio: Session > Set Working Directory),
# or from a terminal:  Rscript scripts/01_chr22_vcf_exploration.R
#
# All key numbers are written to results/summary_statistics.txt so they can
# be copied into the README Results section.
# ------------------------------------------------------------------------

# ---- 0. Setup ----------------------------------------------------------
options(repos = c(CRAN = "https://cloud.r-project.org"))   # avoids the CRAN mirror menu
pkgs <- c("vcfR", "ggplot2")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) install.packages(missing_pkgs)
suppressPackageStartupMessages(invisible(lapply(pkgs, library, character.only = TRUE)))

# Parameters (edit as needed)
vcf_path     <- "data/ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
panel_path   <- "data/integrated_call_samples_v3.20130502.ALL.panel"  # optional, for PCA colours
n_variants   <- 20000   # number of VCF records to load (increase if RAM allows)
af_low       <- 0.01    # Figure 4a: keep variants with af_low < alt AF < af_high
af_high      <- 0.99
maf_min      <- 0.05    # Figure 4b: minimum minor allele frequency
n_show_var   <- 100     # variants displayed in the genotype matrices
n_show_smp   <- 50      # samples displayed in the genotype matrices
save_figures <- TRUE    # FALSE = only display plots in the RStudio Plots pane

stopifnot("VCF not found: check vcf_path and working directory" = file.exists(vcf_path))
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Helpers: display a plot, optionally save it; record a line of results
show_fig <- function(p, file, width, height) {
  print(p)
  if (save_figures) ggsave(file.path("figures", file), p, width = width, height = height, dpi = 300)
  invisible(p)
}
res  <- character(0)
note <- function(...) {
  line <- sprintf(...)
  res <<- c(res, line)
  cat(line, "\n")
}

# ---- 1. Load a subset of the VCF --------------------------------------
vcf <- read.vcfR(vcf_path, nrows = n_variants, verbose = FALSE)
note("Records loaded: %d; samples: %d", nrow(vcf@fix), ncol(vcf@gt) - 1)

# ---- 2. Variant density along the chromosome (Figure 1) ----------------
fix     <- as.data.frame(getFIX(vcf), stringsAsFactors = FALSE)
fix$POS <- as.numeric(fix$POS)
pos     <- sort(fix$POS)

note("Span: %.2f-%.2f Mb", min(pos) / 1e6, max(pos) / 1e6)
i <- which.max(diff(pos))
note("Largest gap: %.2f-%.2f Mb (%.2f Mb); variants before / after gap: %d / %d",
     pos[i] / 1e6, pos[i + 1] / 1e6, (pos[i + 1] - pos[i]) / 1e6,
     sum(pos <= pos[i]), sum(pos > pos[i]))

brks <- seq(floor(min(pos) / 1e6), ceiling(max(pos) / 1e6), by = 0.1)  # 100 kb windows
h    <- hist(pos / 1e6, breaks = brks, plot = FALSE)
d    <- data.frame(start_Mb = head(h$breaks, -1), n = h$counts)
occ  <- d$n[d$n > 0]
note("Occupied 100-kb windows: %d; median %.1f; mean %.1f; IQR %.1f-%.1f; range %d-%d",
     length(occ), median(occ), mean(occ), quantile(occ, 0.25), quantile(occ, 0.75),
     min(occ), max(occ))
top3 <- d[order(-d$n), ][1:3, ]
note("Three densest windows start at %s Mb: %d variants (%.1f%% of loaded)",
     paste(top3$start_Mb, collapse = ", "), sum(top3$n), 100 * sum(top3$n) / length(pos))

p_density <- ggplot(fix, aes(POS / 1e6)) +
  geom_histogram(breaks = brks, fill = "steelblue", colour = "white", linewidth = 0.1) +
  labs(title = "Variant density along chr22 (GRCh38)",
       x = "Position (Mb)", y = "Variants per 100 kb") +
  theme_minimal(base_size = 11)
show_fig(p_density, "01_variant_density.png", 7, 4)

# ---- 3. Variant classes (Figure 2) -------------------------------------
fix$type <- ifelse(grepl(",", fix$ALT), "Multi-allelic",
             ifelse(nchar(fix$REF) == 1 & nchar(fix$ALT) == 1, "SNV",
             ifelse(nchar(fix$REF) != nchar(fix$ALT), "Indel", "Other (e.g. MNV)")))
tab <- as.data.frame(table(type = fix$type))
for (k in seq_len(nrow(tab))) {
  note("Variant class %s: %d (%.1f%%)", as.character(tab$type[k]), tab$Freq[k],
       100 * tab$Freq[k] / nrow(fix))
}

p_type <- ggplot(tab, aes(reorder(type, -Freq), Freq)) +
  geom_col(fill = "darkorange") +
  geom_text(aes(label = format(Freq, big.mark = ",")), vjust = -0.3, size = 3.5) +
  labs(title = "Variant classes in the loaded chr22 subset", x = NULL, y = "Number of variants") +
  theme_minimal(base_size = 11)
show_fig(p_type, "02_variant_types.png", 5, 4)

# ---- 4. Biallelic SNVs -> alternate-allele dosage ----------------------
keep_v  <- is.biallelic(vcf) & nchar(getREF(vcf)) == 1 & nchar(getALT(vcf)) == 1
vcf_snv <- vcf[keep_v, ]
note("Biallelic SNVs retained: %d of %d", sum(keep_v), length(keep_v))

gt      <- extract.gt(vcf_snv)                    # phased genotypes such as "0|1"
dos_raw <- matrix(as.integer(substr(gt, 1, 1) == "1") + as.integer(substr(gt, 3, 3) == "1"),
                  nrow = nrow(gt), dimnames = dimnames(gt))
rownames(dos_raw) <- make.unique(as.character(getPOS(vcf_snv)))   # row names = position (bp)
alt_af <- rowMeans(dos_raw, na.rm = TRUE) / 2     # cohort-wide alternate allele frequency

# ---- 5. Allele frequency spectrum (Figure 3) ---------------------------
af_info <- as.numeric(sapply(strsplit(extract.info(vcf, element = "AF"), ","), `[`, 1))
af_plot <- if (all(is.na(af_info))) alt_af else af_info   # INFO/AF if present, else from genotypes
af_plot <- af_plot[!is.na(af_plot)]
tb <- table(cut(af_plot, c(0, 0.01, 0.05, 0.5, 0.95, 1), include.lowest = TRUE))
note("AF bins (n = %d): %s", length(af_plot),
     paste0(names(tb), " = ", tb, " (", round(100 * tb / sum(tb), 1), "%)", collapse = "; "))
note("Median AF: %.4f; variants with AF > 0.5: %d", median(af_plot), sum(af_plot > 0.5))

p_af <- ggplot(data.frame(af = af_plot), aes(af)) +
  geom_histogram(breaks = seq(0, 1, by = 0.02), fill = "seagreen",
                 colour = "white", linewidth = 0.1) +
  scale_y_log10(labels = scales::comma) +
  labs(title = "Allele frequency spectrum, chr22 subset",
       x = "Alternate allele frequency", y = "Variants (log10 scale)") +
  theme_minimal(base_size = 11)
show_fig(p_af, "03_allele_frequency_spectrum.png", 6, 4)

# ---- Genotype-matrix plotting function ---------------------------------
plot_gt <- function(mat, title, subtitle, xlab, dose_labels, cluster = FALSE) {
  if (cluster) mat <- mat[, hclust(dist(t(mat)))$order, drop = FALSE]   # order samples by similarity
  df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  names(df) <- c("Variant", "Sample", "Dosage")
  df$Variant <- factor(df$Variant, levels = rownames(mat))
  df$Sample  <- factor(df$Sample,  levels = colnames(mat))
  df$Dosage  <- factor(df$Dosage,  levels = 0:2, labels = dose_labels)
  ggplot(df, aes(Sample, Variant, fill = Dosage)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = c("#F0F0F0", "#6BAED6", "#08306B"),
                      na.value = "grey60", name = "Dosage") +
    scale_y_discrete(limits = rev, breaks = rownames(mat)[seq(1, nrow(mat), by = 10)]) +
    labs(title = title, subtitle = subtitle, x = xlab, y = "Position (bp)") +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(face = "bold"))
}

# ---- 6. Figure 4a: unpolarized genotype matrix -------------------------
dos_af <- dos_raw[alt_af > af_low & alt_af < af_high, , drop = FALSE]
note("Variants with %.2f < alt AF < %.2f: %d", af_low, af_high, nrow(dos_af))

blk <- dos_af[seq_len(min(n_show_var, nrow(dos_af))),
              seq_len(min(n_show_smp, ncol(dos_af))), drop = FALSE]
note("Figure 4a block: %d variants x %d samples; span %.3f-%.3f Mb",
     nrow(blk), ncol(blk), as.numeric(rownames(blk)[1]) / 1e6,
     as.numeric(rownames(blk)[nrow(blk)]) / 1e6)
pr <- round(100 * prop.table(table(factor(blk, levels = 0:2))), 1)
note("Figure 4a dosage 0 / 1 / 2: %.1f%% / %.1f%% / %.1f%%", pr[1], pr[2], pr[3])

share2 <- rowMeans(blk == 2)
for (v in names(share2)[share2 >= 0.98]) {
  note("Near-fixed alternate variant chr22:%s: dosage 2 in %d of %d samples; cohort alt AF %.3f",
       v, sum(blk[v, ] == 2), ncol(blk), mean(dos_raw[v, ]) / 2)
}

p_4a <- plot_gt(blk,
                title = "Genotype matrix, chr22 (GRCh38): alternate-allele dosage",
                subtitle = paste0(nrow(blk), " variants x ", ncol(blk), " samples (file order)"),
                xlab = "Samples (file order)",
                dose_labels = c("0 (hom. ref.)", "1 (het.)", "2 (hom. alt.)"))
show_fig(p_4a, "04a_genotype_matrix_raw.png", 8, 6)

# ---- 7. Figure 4b: polarize to minor allele, MAF filter, cluster -------
flip    <- alt_af > 0.5                          # alternate allele is the major allele
dos_pol <- dos_raw
dos_pol[flip, ] <- 2L - dos_pol[flip, ]          # dosage now counts the minor allele
maf     <- pmin(alt_af, 1 - alt_af)
dos_maf <- dos_pol[maf > maf_min, , drop = FALSE]
note("Variants polarized (alt allele was major): %d; variants with MAF > %.2f: %d",
     sum(flip), maf_min, nrow(dos_maf))

blk2 <- dos_maf[seq_len(min(n_show_var, nrow(dos_maf))),
                seq_len(min(n_show_smp, ncol(dos_maf))), drop = FALSE]
note("Figure 4b block: %d variants x %d samples; span %.3f-%.3f Mb",
     nrow(blk2), ncol(blk2), as.numeric(rownames(blk2)[1]) / 1e6,
     as.numeric(rownames(blk2)[nrow(blk2)]) / 1e6)
pr2 <- round(100 * prop.table(table(factor(blk2, levels = 0:2))), 1)
note("Figure 4b dosage 0 / 1 / 2: %.1f%% / %.1f%% / %.1f%%", pr2[1], pr2[2], pr2[3])

p_4b <- plot_gt(blk2,
                title = "Genotype matrix, chr22 (GRCh38): minor-allele dosage",
                subtitle = paste0(nrow(blk2), " common variants (MAF > ", maf_min, ") x ",
                                  ncol(blk2), " samples, polarized to the minor allele"),
                xlab = "Samples (hierarchically clustered)",
                dose_labels = c("0 (hom. major)", "1 (het.)", "2 (hom. minor)"),
                cluster = TRUE)
show_fig(p_4b, "04b_genotype_matrix_polarized.png", 8, 6)

# ---- 8. PCA (illustrative: single chr22 window) ------------------------
dos_pca  <- dos_maf[complete.cases(dos_maf), , drop = FALSE]
pca      <- prcomp(t(dos_pca), scale. = TRUE)
var_expl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
note("PCA on %d variants: PC1 %.1f%%, PC2 %.1f%% of variance", nrow(dos_pca), var_expl[1], var_expl[2])
pc <- data.frame(Sample = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2])

if (file.exists(panel_path)) {
  panel <- read.delim(panel_path)
  pc    <- merge(pc, panel[, c("sample", "pop", "super_pop")], by.x = "Sample", by.y = "sample")
  note("Samples matched to panel: %d of %d", nrow(pc), ncol(dos_pca))
  cols  <- c(AFR = "#E69F00", AMR = "#009E73", EAS = "#D55E00", EUR = "#0072B2", SAS = "#CC79A7")
  p_pca <- ggplot(pc, aes(PC1, PC2, colour = super_pop)) +
    geom_point(size = 1.8, alpha = 0.75) +
    stat_ellipse(level = 0.95, linewidth = 0.4, show.legend = FALSE) +
    scale_colour_manual(values = cols, name = "Super-population") +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
} else {
  message("Panel file not found: PCA drawn without population colours.")
  p_pca <- ggplot(pc, aes(PC1, PC2)) + geom_point(size = 1.8, alpha = 0.75, colour = "grey30")
}
p_pca <- p_pca +
  labs(title = "PCA of genotype dosage, 1000 Genomes chr22 (GRCh38)",
       subtitle = paste0(nrow(dos_pca), " SNVs, MAF > ", maf_min, "; n = ", nrow(pc),
                         " individuals (single chr22 window)"),
       x = paste0("PC1 (", var_expl[1], "% of variance)"),
       y = paste0("PC2 (", var_expl[2], "% of variance)")) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))
show_fig(p_pca, "05_pca.png", 7.5, 5.5)

# ---- 9. Record results and session -------------------------------------
writeLines(res, "results/summary_statistics.txt")
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("\nDone. Numbers: results/summary_statistics.txt | Figures: figures/\n")
