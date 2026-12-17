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












