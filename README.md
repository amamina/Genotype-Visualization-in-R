A reproducible R workflow that loads a phased population-scale VCF, applies variant quality filters, encodes genotypes as allele dosages, and visualizes haplotype structure (linkage disequilibrium) across individuals.




**Key words**:
VCF parsing and filtering, allele-frequency–based QC, genotype encoding, minor-allele polarization, hierarchical clustering, ggplot2.




**Objective**

Genome-wide association studies (GWAS) rely on large genotype matrices stored in formats such as VCF. Before any association testing, the data must be inspected, filtered, and understood. This project is a first-pass exploration of such data to answer three questions:

What does a population-scale VCF contain (variant types, density, allele-frequency distribution)?
How should raw genotype calls be encoded and filtered for downstream analysis?
Can genotype structure, specifically linkage disequilibrium (LD) and shared haplotypes, be seen directly in the data?




2. Data
Item	Description
Resource	1000 Genomes Project, Phase 3 (open access)
File	ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz
Samples	2,504 individuals from 26 populations
Reference build	GRCh38
Genotypes	Phased (0|1 notation), SNVs and indels
Source	https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/

Chromosome 22 is the second-smallest human autosome (about 51 Mb, roughly 1.5% of the genome). It was chosen for practical reasons:

Manageable size. A full phased chromosome contains on the order of one million variants across 2,504 samples. Chromosome 22 fits in the memory of a standard laptop; larger chromosomes (e.g., chr1) are about five times bigger.
Identical structure. The file format, annotation fields, and phasing are the same for every chromosome, so a workflow developed on chr22 scales to the others by changing the input path.
Fast iteration. Smaller data shorten each debug cycle while the pipeline is being built.




Variants begin near 10.5 Mb because the short arm of chr22 is acrocentric and largely not callable.




VCF (chr22, 2,504 samples)
   │
   ▼
1. Load first N variants ──► 2. Describe the callset ──► 3. Keep biallelic SNVs
                                                              │
                                                              ▼
              6. Cluster samples & plot  ◄── 5. Polarize to minor allele + MAF filter ◄── 4. Encode dosage (0/1/2)



Methods, purpose, and results by step
Step 1: Load the VCF subset
Purpose: The complete matrix (about 1 million variants × 2,504 samples) can exhaust RAM in R. Reading a defined block keeps the analysis tractable and allows the window size to be increased later.
Method: vcfR::read.vcfR(path, nrows = 20000). Before loading, file.exists() was used to confirm the path (this caught an earlier path error).
Result: A vcfR object holding the first 20,000 variant records for all 2,504 samples.
Step 2: Describe the callset
Purpose: To check what the file contains before filtering: how variants are distributed along the chromosome, which variant classes are present, and what the allele-frequency distribution looks like.
Method: Variant density histogram (100 kb bins), SNV vs. indel counts, and an allele-frequency spectrum (log-scaled y-axis).
Expected result: Most variants are rare, giving an L-shaped allele-frequency spectrum, which is the typical site-frequency spectrum in human populations. This is why a minor-allele-frequency (MAF) filter is applied before association testing.
Outputs: figures/01_variant_density.png, figures/02_variant_types.png, figures/03_allele_frequency_spectrum.png.

Step 3: Keep biallelic SNVs
Purpose: Indels and multi-allelic sites need different encoding. Counting only allele "1" would mis-score a genotype such as 2|2 as zero. Restricting to biallelic SNVs makes the 0/1/2 dosage unambiguous.
Method: is.biallelic() combined with single-base REF and ALT alleles.
Result: A cleaned set of biallelic SNVs.
Step 4: Encode genotypes as allele dosage
Purpose: Statistical methods need numbers. Dosage counts the copies of the alternate allele carried by each individual.
Method: Each phased genotype (a|b) is converted to (a == 1) + (b == 1), giving 0 (homozygous reference), 1 (heterozygous), or 2 (homozygous alternate).
Result: An integer matrix of variants × samples.
Step 5: Polarize to the minor allele and filter by MAF
Purpose: In the first heatmap, two rows were homozygous alternate in every displayed sample. This happens when the alternate allele is the major allele in the cohort (the reference sequence carries the minor allele). Such rows are valid variants but dominate the figure and make the dosage scale hard to interpret. Polarizing every variant so that dosage counts the minor allele gives a consistent scale. A MAF threshold also removes very rare variants that carry little LD information.
Method: Compute alternate allele frequency from genotypes; where it exceeds 0.5, replace dosage with 2 − dosage; keep variants with MAF > 0.05.




Result: The fixed-alternate rows became low-frequency rows, and the dosage scale now consistently means "copies of the minor allele".
Step 6: Cluster samples and visualize the genotype matrix
Purpose: To make genotype structure visible. Neighbouring variants are inherited together (linkage disequilibrium), so individuals carrying the same haplotype share the same pattern across adjacent sites. Ordering samples by genotype similarity reveals these groups.
Method: The first 100 filtered variants and 50 samples were selected, samples were ordered by hierarchical clustering (hclust on Euclidean distance between genotype vectors), and the matrix was drawn as a ggplot2 tile plot.
Result:

Genotype matrix

Positions run top to bottom in genomic order across about 10.53 to 10.68 Mb (about 150 kb).
A cluster of samples on the right shares blocks of minor alleles across roughly 10.64 to 10.68 Mb, with homozygous-minor cells (dark) adjacent to heterozygous cells (light blue). This pattern is consistent with a shared haplotype, where carriers of one copy are heterozygous and carriers of two copies are homozygous.
A few rows with many homozygous-minor samples are probably common variants with MAF near 0.5; their allele frequencies should be confirmed from maf before drawing conclusions.




Step 7 : Principal component analysis
Purpose: To summarize genotype variation across all samples.
Method: prcomp() on the dosage matrix; if the 1000 Genomes sample panel file is present, points are coloured by super-population.
Caveat: PCA on a single short region is dominated by local LD, so it is not a substitute for genome-wide ancestry PCA, which uses LD-pruned variants from many chromosomes.
Output: figures/05_pca.png.





