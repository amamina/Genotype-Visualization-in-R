# Exploring the 1000 Genomes chr22 VCF in R
# Data: ALL.chr22 phased VCF, GRCh38, 2504 samples
# Run the code step by step in RStudio (Ctrl + Enter)

install.packages(c("vcfR", "ggplot2", "reshape2"))   # only needed once
library(vcfR)
library(ggplot2)
library(reshape2)


# ---------- 1. Load the data ----------
# the full file is too big for R, so I only read the first 20000 variants
f <- "data/ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
file.exists(f)     # should be TRUE

vcf <- read.vcfR(f, nrows = 20000)
vcf


# ---------- 2. Where are the variants on chr22? ----------
fix <- as.data.frame(getFIX(vcf), stringsAsFactors = FALSE)
fix$POS <- as.numeric(fix$POS)
head(fix)

# variants per 100 kb
ggplot(fix, aes(POS / 1e6)) +
  geom_histogram(breaks = seq(10, 17, by = 0.1), fill = "steelblue") +
  labs(x = "Position on chr22 (Mb)", y = "Variants per 100 kb")

# numbers for the results
pos <- sort(fix$POS)
range(pos) / 1e6                                   # start and end (Mb)
i <- which.max(diff(pos))
c(pos[i], pos[i + 1]) / 1e6                        # edges of the biggest gap
(pos[i + 1] - pos[i]) / 1e6                        # size of the gap (Mb)
c(before = sum(pos <= pos[i]), after = sum(pos > pos[i]))

h <- hist(fix$POS / 1e6, breaks = seq(10, 17, by = 0.1), plot = FALSE)
d <- data.frame(start_Mb = head(h$breaks, -1), n = h$counts)
d[order(-d$n), ][1:5, ]                            # densest windows
summary(d$n[d$n > 0])


# ---------- 3. SNVs and indels ----------
fix$type <- ifelse(grepl(",", fix$ALT), "Multi-allelic",
             ifelse(nchar(fix$REF) == 1 & nchar(fix$ALT) == 1, "SNV",
             ifelse(nchar(fix$REF) != nchar(fix$ALT), "Indel", "Other")))

tab <- as.data.frame(table(type = fix$type))
tab
round(100 * prop.table(table(fix$type)), 1)

ggplot(tab, aes(reorder(type, -Freq), Freq)) +
  geom_col(fill = "darkorange") +
  geom_text(aes(label = format(Freq, big.mark = ",")), vjust = -0.3) +
  labs(x = NULL, y = "Number of variants")


# ---------- 4. Allele frequency ----------
af_info <- extract.info(vcf, element = "AF")
af_info <- as.numeric(sapply(strsplit(af_info, ","), `[`, 1))   # first ALT allele

ggplot(data.frame(af_info), aes(af_info)) +
  geom_histogram(breaks = seq(0, 1, by = 0.02), fill = "seagreen") +
  scale_y_log10() +
  labs(x = "Alternate allele frequency", y = "Variants (log10)")

table(cut(af_info, breaks = c(0, 0.01, 0.05, 0.5, 0.95, 1), include.lowest = TRUE))
median(af_info, na.rm = TRUE)


# ---------- 5. Keep SNVs and make a dosage matrix ----------
# only biallelic SNVs, because dosage = number of alt alleles (0, 1, 2)
keep_v <- is.biallelic(vcf) & nchar(getREF(vcf)) == 1 & nchar(getALT(vcf)) == 1
sum(keep_v)
vcf2 <- vcf[keep_v, ]

gt <- extract.gt(vcf2)       # genotypes like 0|1
dos <- matrix(as.integer(substr(gt, 1, 1) == "1") + as.integer(substr(gt, 3, 3) == "1"),
              nrow = nrow(gt), dimnames = dimnames(gt))
rownames(dos) <- make.unique(as.character(getPOS(vcf2)))   # row names = position

af <- rowMeans(dos) / 2      # alt allele frequency of each variant


# ---------- 6. Genotype heatmap (before minor allele fix) ----------
dos_a <- dos[af > 0.01 & af < 0.99, ]
nrow(dos_a)

blk <- dos_a[1:100, 1:50]    # first 100 variants, first 50 samples
range(as.numeric(rownames(blk))) / 1e6
round(100 * prop.table(table(blk)), 1)      # % of 0, 1, 2

heatmap(blk, Rowv = NA, Colv = NA, revC = TRUE, scale = "none",
        col = c("white", "skyblue", "navy"),
        main = "Alt-allele dosage (100 variants x 50 samples)")
legend("topright", legend = c("0", "1", "2"), fill = c("white", "skyblue", "navy"),
       title = "Dosage", cex = 0.8)

# some rows were dark in (almost) all samples, which ones?
share2 <- rowMeans(blk == 2)
head(sort(share2, decreasing = TRUE), 3)
rowMeans(dos[names(head(sort(share2, decreasing = TRUE), 3)), ]) / 2


# ---------- 7. Use the minor allele instead ----------
# if the alt allele is the common one (freq > 0.5), flip the dosage
dos_m <- dos
flip <- af > 0.5
dos_m[flip, ] <- 2 - dos_m[flip, ]
sum(flip)

maf <- pmin(af, 1 - af)
dos_m <- dos_m[maf > 0.05, ]      # keep common variants only
nrow(dos_m)

blk2 <- dos_m[1:100, 1:50]
range(as.numeric(rownames(blk2))) / 1e6
round(100 * prop.table(table(blk2)), 1)

# group similar samples together
blk2 <- blk2[, hclust(dist(t(blk2)))$order]

df <- melt(blk2, varnames = c("Variant", "Sample"), value.name = "Dosage")
df$Variant <- factor(df$Variant, levels = rownames(blk2))
df$Dosage <- factor(df$Dosage, levels = 0:2,
                    labels = c("0 (hom. major)", "1 (het.)", "2 (hom. minor)"))

ggplot(df, aes(Sample, Variant, fill = Dosage)) +
  geom_tile(colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = c("#F0F0F0", "#6BAED6", "#08306B"), name = "Minor-allele\ndosage") +
  scale_y_discrete(limits = rev, breaks = rownames(blk2)[seq(1, 100, by = 10)]) +
  labs(title = "Genotype matrix, chr22 (GRCh38)",
       subtitle = "100 common variants x 50 samples",
       x = "Samples (clustered)", y = "Position (bp)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())


# ---------- 8. PCA ----------
pca <- prcomp(t(dos_m), scale. = TRUE)
var_expl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
var_expl[1:2]

pc <- data.frame(Sample = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2])

# sample panel gives the population of each person (download it from the 1000 Genomes FTP)
panel <- read.delim("data/integrated_call_samples_v3.20130502.ALL.panel")
pc <- merge(pc, panel[, c("sample", "super_pop")], by.x = "Sample", by.y = "sample")
table(pc$super_pop)

cols <- c(AFR = "#E69F00", AMR = "#009E73", EAS = "#D55E00", EUR = "#0072B2", SAS = "#CC79A7")

ggplot(pc, aes(PC1, PC2, colour = super_pop)) +
  geom_point(size = 1.8, alpha = 0.75) +
  scale_colour_manual(values = cols, name = "Super-population") +
  labs(title = "PCA of genotype dosage, chr22",
       x = paste0("PC1 (", var_expl[1], "%)"),
       y = paste0("PC2 (", var_expl[2], "%)")) +
  theme_classic(base_size = 12)
