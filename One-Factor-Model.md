# The One Factor Model

The One Factor model is the natural extension of most standard genome-wide association study (GWAS) techniques. 

In standard GWAS analyses, a phenotype is iteratively regressed on each single nucleotide polymorphism (SNP) in the users genomic data file (as well as a fixed set of covariate).  The phenotype can be a directly measured variable, and individual's case-control status, or a composite measure (i.e. sum- or factor-score) of multiple responses.  

The One Factor Model in GW-SEM  allows users to regress a latent factor on each SNP (as well as a fixed set of covariate). This allows users to explicitly construct a measurement model (i.e. factor analysis) within the GWAS context.


*** 
## Conduction the Analysis

The GW-SEM workflow is split up into two separate functions.  The first function specifies the model and the second function runs the GWAS analysis.

### Specifying the Model

To specify the model, it is possible to use the 

***
THIS SECTION NEEDS TO BE EDITED

To demonstrate how to use this function, we use simulated data for a one factor model with XXX observations and XXX SNPs. A schematic representation of the one factor GW-SEM model is present on the right. In the Figure, the latent factor (F1) causes the observed items (xk). The association between the latent factor and the observed indicators are estimated by the factor loadings (λk). The residual variances (δk) indicate the variance in (xk) that is not shared with the latent factor. The regression of the latent factor on the SNP (for all SNPs in the analysis) is depicted by (βk). It is important to mention that in order for a one factor model to be identified, you will need at least three items, but more items will improve the measurement components of the latent variable. While there are statistical tricks to that can be used to identify latent variables with two indicators, GW-SEM does not incorporate these tricks. The phenotype data and SNP data for the example can be downloaded by clicking here [Phenotype file] [SNP file]. The files should be saved in the same directory. The code to calculate the correlation between the SNPs and the items/covariates is presented below.
The final step in GW-SEM procedure fits one of the SEMs. To continue the example from above, we use the same data. The function to fit the one factor SEM is gwasDWLS():

gwasDWLS( itemData, snpCov, snpWei, VarNames, Controls, runs, output, inc )
itemData the path to the text file (outside R) with the item and control data.
snpCov the path to the text file (outside R) with covariances between the SNPs and the items/covariates.
snpWei the path to the text file (outside R) with the weights.
VarNames the list of items.
Controls the list of control variables.
runs the number of batches of SNPs to be analyzed.
output the file name for the output file.
inc the number of SNPs included in each batch.
Using the output from the snpCovs() function as input for the gwasDWLS() the code to fit the one factor SEM to the data is:

gwasDWLS( itemData = "Ord1fac.txt", snpCov = "Ord1faccov.txt", snpWei = "Ord1facwei.txt", VarNames = c("i1","i2","i3","i4","i5"), Controls = c("c1","c2","c3"), output = "Ord1Facout.txt")
Again, the runs and inc options can be used to conduct a limited analysis on a subset of the SNPs.
