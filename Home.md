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

![](https://github.com/sydneysorbello/GWAS-Analysis-Rheumatoid-Arthritis/blob/main/figures/sex_stratified_qqplot.png)

In order to visualize the results of the GWAS analysis, we make a QQ plot using the provided
script from class. The QQ plot visualizes the quantiles of the data against the theoretical
quantiles of the distribution. The QQ plots produced from both GWAS analyses show a very
strong signal (Fig. 2). The actual p-values were much higher than expected as reflected in the
lambda measurements. The female dataset received a lambda value of 1.035 and the male dataset
1.026. Both measurements are above 1 indicating that the signal is likely significant. As
expected, the female dataset has a slightly larger lambda value reflecting the known fact that
women tend to have RA at a higher frequency than males.

Moving forward in the analysis, we visualized a Manhattan plot for both analyses (Figure 3).
This plot allows us to visualize and summarize the significant variants across the genome and
help place their location. The p-values for each variant are plotted against the genomic locus.
Variants are deemed significant when their p-value is less than 0.00000001. In both populations
all significant variants are located on chromosome 6. This is consistent with previous findings
showing the chromosome 6 region 6p21.31 to be linked to RA. The female population saw
significant SNPs on the order of 1e-40. This is an incredibly significant finding as there are many
SNPs that are also highly significant. The male population also saw highly significant SNPs.
However, they were on the order of 1e-19. Both findings are highly interesting are the signal is
very clean.

![](https://github.com/sydneysorbello/GWAS-Analysis-Rheumatoid-Arthritis/blob/main/figures/sex_stratified_manhattan_plot.png)

To validate the results, we take a look at the 5 most significant SNPs from both populations. Three
significant SNPs are shared between the populations. Among those SNPs, rs660895
was the most significant in both populations with a p-value of 3.849e-40 and 5.905e-19 for the
female and male populations respectively. As part of further validation we query SNPedia for the
biological underpinning of the variant. Rs660895 has been associated with RA such that the
minor allele is associated with an increased risk (https://www.snpedia.com/index.php/Rs660895).
It is reported that individuals with the minor allele homozygosity are estimated to be at 6x higher
risk for the disease.

In order to compare the results from the two populations and further investigate significant
variants, we will perform a meta analysis. First we reformat our files so that they can be read by
the required program ‘metal’. During the analysis we provide the individual results from GWAS.
The meta analysis yielded promising results as the top 10 most significant genes all agreed in
effect direction between the two samples (Table 2). Here again, the top SNP is rs660895
followed by other variants located on chromosome 6. Due to the significance of the variants in
addition to the agreement in direction, the meta analysis returned more significant p-value. The
lowest p-value from rs660895 was 2.564e-55. These results are very promising and corroborate
the expected findings within the 6p21.31 region.

![](https://github.com/sydneysorbello/GWAS-Analysis-Rheumatoid-Arthritis/blob/main/figures/metaanalysis_summary_table.png)

Once again, we visualized the data by creating a QQ plot and a manhattan plot (Figure 4). The
QQ plot revealed a stronger lambda score than either of the initial GWAS analyses with a
measurement of 1.043. This indicates that the significant findings saw a higher statistical power
when combined into one analysis. Similarly in the Manhattan plot, we see an even stronger
signal from chromosome 6 with the most significant SNP being on the order of 1e-55.

![](https://github.com/sydneysorbello/GWAS-Analysis-Rheumatoid-Arthritis/blob/main/figures/metaanalysis_diagnostic_plots.png)

## Part 3: LD Score Regression

In order to investigate the heritability of RA we perform LD score regression. LD score
regression utilizes statistical methods to estimate heritability and genetic correlations. We began
analyzing the data collected from both European and Asian populations. This data was gathered
from Okada et. al. who performed a study in 2014. We first process the datafile so that it is in the
right format for measurement using sumstats.py. After the correct file format is obtained, we
perform LD score regression using LDSC. An important note is that the UK BioBank SNP
information was provided as reference from the European population. This decision was made as
roughly 75% of the dataset were from the European population.

The combined population revealed an estimated inheritance of 11%. A mean chi square of
1.1703 indicates a strong polygenic trait and the intercept of below 1 shows little to no inflation
from confounder. Overall this was a clean analysis (Table 3).

The previous steps were repeated for the European and Asian populations individually. The
analysis for the European population was provided the UK BioBank reference for EUR and the
Asian population analysis was provided the UK BioBank reference for EAS. The individual
analyses revealed similar results to the initial combined test. The Eurpoean population saw a
much greater inheritance compared to the Asian population at 10.3% compared to only 4.9%.
Both mean chi square statistics were above 1 indicating a strong polygenic trait. This
measurement was higher in European populations, consistent with the inheritance findings
(1.1359 compared to 1.0623). Both intercepts were below 1 indicating clean data with little effect
from confounders (Table 3).

![](https://github.com/sydneysorbello/GWAS-Analysis-Rheumatoid-Arthritis/blob/main/figures/ld_score_regression_summary_table.png)

The various analyses throughout this project reflected previously published literature with
respect to genetic association of RA. The genetic analysis studies yielded very strong results that
would typically cause a mild warning sign. However, consistent validation of QC measurements
as well as cross checking of variants reassured proper analysis. The genetic association and
inheritance of RA was further supported through LD score regression, revealing subtle
differences between populations self assigned to geographic locations. Further research may
reveal more about polygenic risk factors or variants associated with RA at other locusts of the
genome.

### Work Cited:
Okada, Y., Wu, D., Trynka, G. et al. Genetics of rheumatoid arthritis contributes to biology
and drug discovery. Nature 506, 376–381 (2014).
https://doi-org.ezproxy.bu.edu/10.1038/nature12873