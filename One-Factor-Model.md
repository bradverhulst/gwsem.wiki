# The One Factor Model

The One Factor model is the natural extension of most standard genome-wide association study (GWAS) techniques. 

In standard GWAS analyses, a phenotype is iteratively regressed on each single nucleotide polymorphism (SNP) in the users genomic data file (as well as a fixed set of covariate).  The One Factor Model in GW-SEM  allows users to regress a latent factor on each SNP (as well as a fixed set of covariate). This allows users to explicitly construct a measurement model (i.e. factor analysis) within the GWAS context. This framework allows users to go beyond thinking of phenotypes as directly measured variables or case-control status, opening up a whole array of innovative applications.  A general schematic depiction of the one factor model is presented in the figure below, but users should keep in mind that the number of items in the analysis and the specific parameterization of the model can be adjusted to suit the a specific research question. 

In the Figure below , the latent factor (F<sub>1</sub>) is the underlying (unmeasured) cause the observed items (x<sub>k</sub>). The association between the latent factor and the observed indicators are estimated by the factor loadings (&lambda;<sub>k</sub>). The residual variances (&delta;<sub>k</sub>) indicate the remaining variance in (x<sub>k</sub>) that is not shared with the latent factor. The regression of the latent factor on the SNP (for all SNPs in the analysis) is depicted by (&beta;<sub>k</sub>). It is important to mention that in order for a one factor model to be identified, you will need at least three items, but more items will improve the measurement components of the latent variable. While there are statistical tricks to that can be used to identify latent variables with two indicators, GW-SEM does not incorporate utilize these tricks. 

***

![Schematic Depiction of the One-Factor GWAS Model](https://github.com/bradverhulst/gwsem/blob/master/exampleFigs/singleFactor.jpg)


***
## Example
To demonstrate how to use these function, we use simulated data for a one factor GWAS model with 25,000 individuals consisting of 10,000 SNPs, three correlated items and 6 covariates (that are a proxy for age, sex, ancestry principle components or other confounds). The simulated data are loosely based upon the data used in the demonstration of Pritikin et al (under review). In the paper, we examined the association a latent substance use frequency variable that used tobacco, cannabis, and alcohol as indicators.  The latent variable was regressed on each SNP with a minor allele frequency larger than 1%.  As we are not allowed to post the data online, we simulated similar data that we use in this demonstration. All of the data and scripts that we used in this demonstration can be found here (https://github.com/bradverhulst/gwsem/tree/master/gwsemOneFacExample).
















***

## Suggestions for Successfully Conducting the Analysis

Before running any sort of analysis in GW-SEM, users should have a general understanding of the latent traits that they are interested in examining. Specifically, for the one-factor model, the items that load onto the latent variable should be established prior to running the GWAS, or the user risks conducting an analysis that does not test their intended hypothesis.  For example, if the structure of the latent factor differs from the model written in GW-SEM (model misspecification), any conclusions that are drawn from the analysis are questionable.  Alternatively, if there are items that do not load onto the latent factor, this may dilute the GWAS signal.  The best, and most interpretable, results will come from a clearly defined, well specified, phenotypic model. 

***

### Specifying the Model

The GW-SEM workflow is split up into two separate functions.  The first function specifies the model and the second function runs the GWAS analysis.

The **buildOneFac** function can be used to easily specify the one-factor model. In essence, users declare which items load on the latent variable and which variable should be treated as covariates, and GW-SEM will build a one-factor model that will be used to conduct a GWAS. The syntax of the **buildOneFac** model is presented below:

buildOneFac(phenoData, itemNames, covariates=NULL, ..., fitfun = c("WLS","ML"), minMAF=0.01, modelType=c('RAM','LISREL'))

**phenoData**: the file pathway for the phenotypic data (e.g. "myData.txt" or "phenotype/myData.txt"). This data file can include more variables than those included in the analysis, but GW-SEM will only utilize the items/covariates that are specified.  (The dangers of very large dataset is that they can take a long time to load and can take up space in the R environment.  This should not affect processing speed for the GWAS analysis, but can create headaches for pre-processing).

**itemNames**: a character list of the names of the items that load onto the latent variable.  These names must match variable names in the **phenoData** file.

**covariates**: a character list of covariates that the latent variable will be regressed upon.  The default vaule is **NULL**, but this is really a silly value as typically analysts will include e.g. age, sex, and ancestry principle components in the analysis.

**fitfun**:  The **fitfun** argument specifies which fit function should be used in evaluating the GWAS model. Users may choose between the relatively rapid "WLS", or the slower but asymptotically optimal "ML". In many cases the the differences between the fit functions is trivial and the faster "WLS" option should be used, but in some situations the differences can be quite meaningful (such as when data are Missing at Random - MAR).

**minMAF**: The minimum valid minor allele frequency (MAF).  Large differences between the variances of two variables in the same model can cause optimization failures that invalidate the model.  Further, very small minor allele frequencies are more affected by outliers or influential observations.  Accordingly, users can specify the minimum allowable MAF. The default value is MAF > .01.  Users may also wish to filter out small MAF alleles from their genotype files in other software programs, such as PLINK.

**modelType**: GW-SEM models can be specified using either 'RAM' or 'LISREL' algebras.  The use of these two interrelated algebraic formulations of SEM specifications provides additional structure to the model specification, reduces unintentional specification errors, and standardizes the model for the GWAS.

### Running the GWAS
The **GWAS** function takes the model that was created by  **buildOneFac** (or the other prebuilt GW-SEM functions) and conducts a GWAS.  To run the GWAS, use the **GWAS** function. The syntax of the **GWAS** model is presented below:

GWAS(model, snpData, SNP=NULL, out="out.log")

**model**: an OpenMx model, specified using RAM or LISREL notation.  The model argument is designed to take the output from e.g. **buildOneFac** (or the other prebuilt GW-SEM functions), but advanced users can specify their own arbitrary OpenMx Model.

**snpData**: a pathway to a file containing GWAS data.  The data can be in a variety of forms, such as standard PLINK format (bed/bim/fam), PLINK2 format (pgen/pvar/psam), Oxford format (bgen/sample), or CSV format (csv format in much slower due to the lack of compression for non-binary files).

**SNP** : a numerical range that specifies the number of SNPs to be evaluated from the **snpData** file. This argument can be used to evaluate a subset of snps for model testing. e.g. 1:10 will run the first 10 snps to make sure that the model is functioning the way the users intends, that the files exist pathways are correct. This option is also very useful to specify a range of snps to be evaluated that is smaller than the complete file.  For example, users may wish to run several discrete batches of analyses for chromosome 1, by running 1:10000, 100001:200000, etc.  This prevents users from constructing numerous snap files for each chromosome. The default value of the **SNP** argument is NULL, which will run all snps in the file.

**out** : a file name or pathway where the output from the analysis will be saved. The default pathway is "out.log", which will save the file in the working directory. Users should take caution when specifying the output file name so that the output from different analyses/chromosomes do not overwrite existing files.

