# The One Factor Model

The One Factor model is the natural extension of most standard genome-wide association study (GWAS) techniques. 

In standard GWAS analyses, a phenotype is iteratively regressed on each single nucleotide polymorphism (SNP) in the users genomic data file (as well as a fixed set of covariate).  The phenotype can be a directly measured variable, and individual's case-control status, or a composite measure (i.e. sum- or factor-score) of multiple responses.  

The One Factor Model in GW-SEM  allows users to regress a latent factor on each SNP (as well as a fixed set of covariate). This allows users to explicitly construct a measurement model (i.e. factor analysis) within the GWAS context.


*** 
## Conducting the Analysis

The GW-SEM workflow is split up into two separate functions.  The first function specifies the model and the second function runs the GWAS analysis.

### Specifying the Model

To specify the model, it is possible to use the **buildOneFac** function.

buildOneFac(phenoData, itemNames, covariates=NULL, ..., fitfun = c("WLS","ML"), minMAF=0.01, modelType=c('RAM','LISREL'))

**phenoData**  

**itemNames**

**covariates**  =NULL

**fitfun**  = c("WLS","ML")

**minMAF** =0.01

**modelType** =c('RAM','LISREL')

### Running the GWAS
To run the GWAS, use the **GWAS** function.

GWAS(model, snpData, SNP=NULL, out="out.log")

**model**
**snpData**
**SNP** =NULL
**out**="out.log"

***
## Demonstration

To demonstrate how to use this function, we use simulated data for a one factor model with XXX observations and XXX SNPs. A schematic representation of the one factor GW-SEM model is present on the right. In the Figure, the latent factor (F1) causes the observed items (xk). The association between the latent factor and the observed indicators are estimated by the factor loadings (λk). The residual variances (δk) indicate the variance in (xk) that is not shared with the latent factor. The regression of the latent factor on the SNP (for all SNPs in the analysis) is depicted by (βk). It is important to mention that in order for a one factor model to be identified, you will need at least three items, but more items will improve the measurement components of the latent variable. While there are statistical tricks to that can be used to identify latent variables with two indicators, GW-SEM does not incorporate these tricks. The phenotype data and SNP data for the example can be downloaded by clicking here [Phenotype file] [SNP file]. The files should be saved in the same directory. The code to calculate the correlation between the SNPs and the items/covariates is presented below.
The final step in GW-SEM procedure fits one of the SEMs. To continue the example from above, we use the same data. 

Again, the runs and inc options can be used to conduct a limited analysis on a subset of the SNPs.
