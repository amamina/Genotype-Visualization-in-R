A reproducible R workflow that loads a population-scale VCF data of chr22 consisting of 2,504 samples, applies variant quality filters, encodes genotypes as allele dosages, and visualizes haplotype structure (linkage disequilibrium) across individuals.




**Key words:**
VCF parsing and filtering, allele-frequency–based QC, genotype encoding, minor-allele polarization, hierarchical clustering, ggplot2.




**Objective:**

Genome-wide association studies (GWAS) rely on large genotype matrices stored in formats such as VCF. Before any association testing, the data must be inspected, filtered, and understood. This project is a first-pass that answer three questions:

What does a population-scale VCF contain (variant types, density, allele-frequency distribution)?
How should raw genotype calls be encoded and filtered for downstream analysis?
Can genotype structure, specifically linkage disequilibrium (LD) and shared haplotypes, be seen directly in the data?




**Data Description**




-Resource:	1000 Genomes Project, Phase 3 (open access)





File:	ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ 




**Samples:	2,504 individuals from 26 populations**




**Reference: GRCh38**




Genotypes: SNVs and indels




Source:	https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/



**Chromosome 22 was choosen for following reasons**:

Chromosome 22 is the second-smallest human autosome (about 51 Mb, roughly 1.5% of the genome), it provides a **manageable size**. A full phased chromosome contains on the order of one million variants across 2,504 samples. Chromosome 22 fits in the memory of a standard laptop; larger chromosomes (e.g., chr1) are about five times bigger.
It gives **identical structure**. The file format, annotation fields, and phasing are the same for every chromosome, so a workflow developed on chr22 scales to the others by changing the input path.
Smaller data shorten each debug cycle while the pipeline is being built.




**Methodology for VCF (chr22, 2,504 samples)***
1. Load first N variants
2. Describe the callset
3. Keep biallelic SNVs
4. Encode dosage (0/1/2)
5. Polarize to minor allele + MAF filter
6. Cluster samples & plot





**Methodology**:




1. VCF data loading
```r

install.packages(c("vcfR", "ggplot2"))   # once
library(vcfR)
library(ggplot2)

f <- "Path/ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
file.exists(f)   # should return TRUE; if FALSE, the path or filename is wrong

vcf <- read.vcfR(f, nrows = 20000)   # first 20,000 variants
vcf <- read.vcfR(f, nrows = 20000)   
vcf                                   
head(getFIX(vcf))                     
queryMETA(vcf, element = "INFO")
   
```

Before loading, file.exists() was used to confirm the path.
A vcfR object holding the first 20,000 variant records for all 2,504 samples. Complete matrix would contain about 1 million variants that can exhaust RAM in R. 




2. Describe the callset
```r

fix <- as.data.frame(getFIX(vcf), stringsAsFactors = FALSE)
fix$POS <- as.numeric(fix$POS)

ggplot(fix, aes(POS / 1e6)) +
  geom_histogram(binwidth = 0.1, fill = "steelblue") +
  labs(x = "Position on chr22 (Mb)", y = "Variants per 100 kb")

```
This step was proformed to check how variants are distributed along the chromosome, which variant classes are present, and what the allele-frequency distribution looks like. 
Variant density histogram (100 kb bins), SNV vs. indel counts, and an allele-frequency spectrum (log-scaled y-axis).
Expected result: Most variants are rare, giving an L-shaped allele-frequency spectrum, which is the typical site-frequency spectrum in human populations. This is why a minor-allele-frequency (MAF) filter is applied before association testing.

<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/Histogram%201.png" width="400">
</div>



variant type SNP vs Indel

```r

fix$type <- ifelse(nchar(fix$REF) == 1 & nchar(fix$ALT) == 1, "SNV", "Indel / other")
ggplot(fix, aes(type)) + geom_bar(fill = "darkorange") + labs(x = NULL, y = "Count")

```

<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/SNP%20vs%20Indel.png" width="400">
</div>

Allele frequency spectrum

```r

af <- extract.info(vcf, element = "AF")
af <- as.numeric(sapply(strsplit(af, ","), `[`, 1))   # first ALT allele if multi-allelic
ggplot(data.frame(af), aes(af)) +
  geom_histogram(bins = 50, fill = "seagreen") +
  scale_y_log10() +
  labs(x = "Alternate allele frequency", y = "Variants (log10)")

```
Most variants are rare, giving an L-shaped allele-frequency spectrum, which is the typical site-frequency spectrum in human populations. This is why a minor-allele-frequency (MAF) filter is applied before association testing

<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/allele_frequency.png" width="400">
</div>

3. Genotype heatmap (variants × samples)
   
```r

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

```
Each phased genotype (a|b) is converted to (a == 1) + (b == 1), giving 0 (homozygous reference), 1 (heterozygous), or 2 (homozygous alternate).
Result: An integer matrix of variants × samples.

Indels and multi-allelic sites need different encoding. Counting only allele "1" would mis-score a genotype such as 2|2 as zero. Restricting to biallelic SNVs makes the 0/1/2 dosage unambiguous. is.biallelic() combined with single-base REF and ALT alleles.
Result: A cleaned set of biallelic SNVs.

<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/heatmap%202.png" width="600">
</div>



4. Population Structure (PCA)

```r

keep <- rowMeans(dos, na.rm = TRUE) / 2 > 0.05 & rowMeans(dos, na.rm = TRUE) / 2 < 0.95
pca  <- prcomp(t(dos[keep, ]), scale. = TRUE)
plot(pca$x[, 1], pca$x[, 2], xlab = "PC1", ylab = "PC2", pch = 16, cex = 0.6)

```
To color points by population, download the sample panel file from the same FTP site (integrated_call_samples_v3.20130502.ALL.panel), match it to colnames(dos). 

**Scientific outputs**

The project is the foundation for the next stage: convert to PLINK 2, run standard QC and LD pruning, compute ancestry PCs, simulate a phenotype with known causal variants, and run a GWAS. Recovering the simulated causal variants would then validate the whole pipeline. That extension would turn this from an exploration project into a complete GWAS demonstration, which is a stronger portfolio piece.



-------------------------------------------------------------------------------------------------------------------------------------------------


***Author:
Amina Ayub***




