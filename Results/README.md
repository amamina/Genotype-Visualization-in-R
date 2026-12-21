vcfR object holding the first 20,000 variant records showed following attributes:




**File attributes:**




  meta lines: 19



  
  header_line: 20



  
  variant count: 20000



  
  column count: 2557



  
Meta line 19 read in.




All meta lines processed.




gt matrix initialized.




Character matrix gt created.




  Character matrix gt rows: 20000



  
  Character matrix gt cols: 2557



  
  skip: 0



  
  nrows: 20000



  
  row_num: 0



  
Processed variant: 20000






Next _getFIX(vcf) extracts the fixed columns of the VCF (CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO) almost 7 variables into a table.
First 100 among 20,000 is displayed belows, 




fix object




<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/variant_01.png" width="400">
</div>


<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/variant_02.png" width="400">
</div>


<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/variant_03.png" width="400">
</div>


<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/variant_04.png" width="400">
</div>



<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/Histogram%201.png" width="400">
</div>

Most variants are rare, giving an L-shaped allele-frequency spectrum, which is the typical site-frequency spectrum in human populations. This is why a minor-allele-frequency (MAF) filterwas necessary before association testing.

summary(d$n[d$n > 0])   


    Min.  |1st Qu. | Median   | Mean  |3rd Qu.  |  Max. 
   
    1.0  | 62.0   |180.5     | 555.6 | 484.0   | 3632.0 
    
The first 20,000 records of the chr22 VCF spanned 10.52–16.27 Mb (5.76 Mb, about 11% of the chromosome) (Figure 1). Variants were distributed very unevenly. The loaded records formed two blocks separated by a 2.35 Mb interval (12.82–15.17 Mb) that contained no variants; 9,129 variants (45.6%) lay proximal to the gap and 10,871 (54.4%) distal to it. Across the 36 occupied 100 kb windows, the median density was 180.5 variants per window (interquartile range 62–484; mean 555.6; range 1–3,632). Density was strongly concentrated: the three densest windows, spanning 16.0–16.3 Mb, contained 9,652 variants (48.3% of the total), followed by the windows at 10.7–10.8 Mb (1,996 variants) and 11.0–11.1 Mb (1,044 variants).




Of the 20,000 loaded records, 19,085 (95.4%) were single-nucleotide variants (SNVs) and 915 (4.6%) were insertions or deletions, a ratio of approximately 21 SNVs per indel (Figure 2). No multi-allelic or other variant types were observed in this subset. Restricting the analysis to SNVs therefore retained 95.4% of the loaded records.


<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/SNP%20vs%20Indel.png" width="400">
</div>


The first bin (frequency near 0) holds about 14,000 to 15,000 variants, roughly 70% of the loaded set, and counts fall steeply across the next bins. This L-shaped spectrum is the typical pattern in human population data, where most variants arose recently and are carried by few individuals.
Common variants are the minority. Only a few hundred variants lie at intermediate frequencies, and these are the variants with enough power for association testing and LD analysis.
Bumps at about 0.33, 0.48, 0.63 and 0.74. Variants that sit on the same haplotype are carried by the same individuals and therefore share almost the same frequency, so peaks in the spectrum probably reflect LD blocks. This fits the dense region at 16.0 to 16.3 Mb, but I have not tested it here, so present it as a possible explanation.
A small rise near 1.0 (about 25 variants). At these sites nearly everyone carries the alternate allele, so the reference genome probably carries the rare allele. This is the reason for the minor-allele polarization step, since those rows appeared fully dark in your first heatmap.

<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/allele_frequency.png" width="400">
</div>


<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/alternate%20MAF.png" width="400">
</div>


The excess of rare variants is characteristic of human populations. Peaks at intermediate frequencies may reflect groups of variants on shared haplotypes, in line with the strong local linkage disequilibrium seen in the genotype matrix, although this was not tested directly.

Genotypes of the biallelic SNVs were encoded as alternate-allele dosage (0, 1 or 2). After restricting to variants with an alternate allele frequency between 0.01 and 0.99, 5,516 variants remained. A genotype matrix of the first 100 of these variants ([start]–[end] Mb) in 50 individuals is shown in Figure 4a. Most genotypes were homozygous reference (86.7%), with 7.8% heterozygous and 5.5% homozygous alternate; 13.3% of genotypes carried at least one alternate allele. Genotypes were not randomly distributed: several individuals carried homozygous alternate genotypes at consecutive variants, producing vertical blocks of shared alleles, consistent with shared haplotypes and linkage disequilibrium. One variant (chr22:10,526,445) was homozygous alternate in all 50 displayed individuals, with a cohort-wide alternate allele frequency of 0.971, indicating that the alternate allele was the major allele at this site. [If the check above confirms a second row: "A second variant (chr22:[position]) was homozygous alternate in [49] of 50 individuals."] Because such sites dominated the display, genotypes were polarized to the minor allele and filtered at MAF > 0.05 in subsequent analyses.

<div align="center">
  <img src="https://github.com/amamina/Genotype-Visualization-in-R/blob/main/Results/heatmap%202.png" width="400">
</div>

