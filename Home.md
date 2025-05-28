# Welcome to the GWAS-Analysis-Rheumatoid-Arthritis wiki!

## Part 1: Data Preprocessing and PCA
In this project, we will explore genetic data to investigate its relationship to Rheumatoid Arthritis
(RA). In order to perform a proper GWAS analysis, we must first clean the data. There are
multiple measurements used to filter data. We first filter for a minor allele frequency greater than
0.1. This eliminates unreliable statistical estimates and reduces genotyping error. The second
factor we filter on is a genotype missing rate of fewer than 5%. On the control samples we
perform hardy-weinberg equilibrium. This is a test that measures the heterozygosity for bi-allelic
variants. To ensure random mating on the genotypes, we set the threshold to 1e-6. Finally we
check on an individual basis to ensure every sample has a genotype missingness of less than 5%.
During this analysis, 0 people were removed due to missing genotypes. There were, however,
18402 variants removed due to missing genotype data. The Hardy Weinberg test removed 663
variants. Finally, 22907 variants were removed due to the minor allele frequency. After this step
502304 variants and 2062 individuals remained for analysis.

A sex check was performed to ensure the phenotypic assignment of sex matches that of the
genotype. This analysis revealed 7 individuals that failed the sex check. These individuals were
then removed from the dataset for quality control leaving 2055 individuals.

The individuals were then tested for relatedness. The instructions for this assignment noted that
this step was unnecessary, but for quality assurance reasons, we performed it regardless. As
expected, no individuals were related in the dataset.

Before we can move forward to perform PCA, we must first LD prune the variants. This step
will remove markers with low correlation. During this step in the analysis we utilized a 10000 kb
window size, a variant shift of 1 and a maximum r2 correlation of 0.2. Once the variants are
pruned, we extract those that are left in for our PCA. During this step 394662 of 502304 variants
were removed leaving 107642 variants.

The PCA analysis produced 10 principal components using the default normalization method.
The resulting PCA featured an ANOV A test for population differences along each principal
component. This test yielded 4 significant principal components where the p-value threshold is
set at 0.01. PC1 had a p-value of 1.88738e-15, PC2 had a p-value of 1.33227e-15, PC4 yielded a
p-value of 3.33067e-16, and PC8 yields a p-value of 0.00229878.

![](https://github.com/sydneysorbello/GWAS-Analysis-Rheumatoid-Arthritis/blob/main/figures/PCA_analysis.png)

With respect to outliers, there is only one cluster in PC1 that raises concern. There is a clear
separation in the cluster of individuals with PC1 measurement less than about -0.065 (Fig.1
furthest right). For this reason we will decide to remove them from the dataset to avoid
unnecessary noise. This cluster featured 66 individuals, 6 of which were in the case group. The
resulting number of individuals is 1989 where 860 are cases and 1129 are controls.

Although there were 4 significant PCs (PC1, PC2, PC4, PC8), 3 of the PCs were highly
significant in their detection of differences between each PC. PC8 was moderately significant so,
to reduce noise during the analysis, we recommend moving forward with PC1, PC2, and PC4
only for further analysis.

## Part 2: Sex-Stratified Analysis

It is well known that females are affected by RA much more frequently than males. For this
reason we will perform GWAS analysis on the respective populations individually. We expect
there to be a slightly stronger signal from the female population, but roughly similar overall
signals. To begin we add the principal components PC1, PC2, and PC4 to the covariate file so
that we can call on them during the analysis.

We stratify the covariate file by sex by separating the samples based on their assigned sex. In this
dataset a 1 indicates male and a 2 indicates female. The result is two covariate files exclusive to
the sex. We now perform GWAS on the male and female datasets using the same parameters. We
cite the principal components as covariates and the confidence interval as 0.95.

