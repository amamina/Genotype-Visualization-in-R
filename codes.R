1. Load the VCF subset
# install required pacakges
install.packages(c("vcfR", "ggplot2"))  

#call libarries
library(vcfR)
library(ggplot2)


# check path
f <- "Path/ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
file.exists(f)
# should return TRUE; if FALSE, the path or filename is wrong


# first 20,000 variants
vcf <- read.vcfR(f, nrows = 20000)   
# output: File attributes:
# meta lines: 19
# header_line: 20
# variant count: 20000
# column count: 2557
# Meta line 19 read in.
# All meta lines processed.
# gt matrix initialized.
# Character matrix gt created.
# Character matrix gt rows: 20000
# Character matrix gt cols: 2557
# skip: 0
# nrows: 20000
# row_num: 0
# Processed variant: 20000

# CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO
head(getFIX(vcf))    

# lists the INFO fields available (AF, AC, AN, ...)
queryMETA(vcf, element = "INFO")    




2. Variant Density
fix <- as.data.frame(getFIX(vcf), stringsAsFactors = FALSE)
fix$POS <- as.numeric(fix$POS)

ggplot(fix, aes(POS / 1e6)) +
  geom_histogram(binwidth = 0.1, fill = "steelblue") +
  labs(x = "Position on chr22 (Mb)", y = "Variants per 100 kb")


3. SNVs Vs Indel
fix$type <- ifelse(nchar(fix$REF) == 1 & nchar(fix$ALT) == 1, "SNV", "Indel / other")
ggplot(fix, aes(type)) + geom_bar(fill = "darkorange") + labs(x = NULL, y = "Count")

4. MAF
#4
af <- extract.info(vcf, element = "AF")
af <- as.numeric(sapply(strsplit(af, ","), `[`, 1))   # first ALT allele if multi-allelic
ggplot(data.frame(af), aes(af)) +
  geom_histogram(bins = 50, fill = "seagreen") +
  scale_y_log10() +
  labs(x = "Alternate allele frequency", y = "Variants (log10)")


5. HeatMap
# keep biallelic SNVs only
keep_v <- is.biallelic(vcf) & nchar(getREF(vcf)) == 1 & nchar(getALT(vcf)) == 1
vcf2   <- vcf[keep_v, ]

gt  <- extract.gt(vcf2)
dos <- matrix(as.integer(substr(gt, 1, 1) == "1") + as.integer(substr(gt, 3, 3) == "1"),
              nrow = nrow(gt), dimnames = dimnames(gt))

# alternate allele frequency and MAF filter (removes fixed-alt sites like your bottom row)
af  <- rowMeans(dos, na.rm = TRUE) / 2
dos <- dos[af > 0.01 & af < 0.99, ]

# set readable row names (position only)
rownames(dos) <- sub("^22_(\\d+)_.*", "\\1", rownames(dos))

# plot with correct orientation
heatmap(dos[1:100, 1:50], Rowv = NA, Colv = NA, revC = TRUE, scale = "none",
        col = c("white", "skyblue", "navy"),
        main = "Alt-allele dosage (100 variants × 50 samples)")
legend("topright", legend = c("0", "1", "2"), fill = c("white", "skyblue", "navy"),
       title = "Dosage", cex = 0.8)









