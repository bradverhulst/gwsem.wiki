# The Two Factor Model

***

WARNING: THE INFORMATION ON THIS PAGE IS UNDER REVISION, AND WE HOPE THAT IT WILL BE FINISHED VERY SOON.  NOT ALL THE INFORMATION HERE WILL BE COMPLETELY ACCURATE.

![A schematic depiction of the Two-Factor GWAS Model](https://github.com/bradverhulst/gwsem/blob/master/exampleFigs/twoFactor.jpg)

The Two Factor model is an extension of the [One Factor Model](https://github.com/bradverhulst/gwsem/wiki/One-Factor-Model). The obvious difference between the one and two factor models are the additional regression coefficient and the correlations between the two latent variables (and the additional factor of course).


The third SEM included in the GW-SEM package is the two factor SEM. The Figure on the right presents a schematic representation of the two factor model. In this model, both latent factors (F<sub>1</sub> & F<sub>2</sub>) are regressed on every SNP (&beta;<sub>F1</sub> & &beta;<sub>F2</sub>) and the latent factors are allowed to correlate (&psi;). In order for the two factor SEM to be identified, both latent factors must have at least three indicators (just as the one factor SEM had to have three indicators for the latent factor). While it is possible to include cross-loadings (items that load on both factors), it is necessary to have at least one unique item per factor. The syntax to fit the two factor model is:

buildTwoFac(phenoData, F1itemNames, F2itemNames, covariates=NULL, ..., fitfun = c("WLS","ML"), minMAF=0.01, modelType=c('RAM','LISREL'))

**phenoData:** the file pathway for the phenotypic data (e.g. "myData.txt" or "phenotype/myData.txt"). This data file can include more variables than those included in the analysis, but GW-SEM will only utilize the items/covariates that are specified. (The dangers of very large dataset is that they can take a long time to load and can take up space in the R environment. This should not affect processing speed for the GWAS analysis, but can create headaches for pre-processing).

**F1itemNames:** a character list of the names of the items that load onto the first latent variable. These names must match variable names in the phenoData file.

**F2itemNames:** a character list of the names of the items that load onto the second latent variable. These names must match variable names in the phenoData file. Note that there can be some overlap between the items that load onto the first and second factor, but to identify the model there must be unique items for each factor.

**covariates:** a character list of covariates that the latent variable will be regressed upon. The default vaule is NULL, but this is really a silly value as typically analysts will include e.g. age, sex, and ancestry principle components in the analysis.

**fitfun:** The fitfun argument specifies which fit function should be used in evaluating the GWAS model. Users may choose between the relatively rapid "WLS", or the slower but asymptotically optimal "ML". In many cases the the differences between the fit functions is trivial and the faster "WLS" option should be used, but in some situations the differences can be quite meaningful (such as when data are Missing at Random - MAR).

**minMAF:** The minimum valid minor allele frequency (MAF). Large differences between the variances of two variables in the same model can cause optimization failures that invalidate the model. Further, very small minor allele frequencies are more affected by outliers or influential observations. Accordingly, users can specify the minimum allowable MAF. The default value is MAF > .01. Users may also wish to filter out small MAF alleles from their genotype files in other software programs, such as PLINK.

**modelType:** GW-SEM models can be specified using either 'RAM' or 'LISREL' algebras. The use of these two interrelated algebraic formulations of SEM specifications provides additional structure to the model specification, reduces unintentional specification errors, and standardizes the model for the GWAS.

##Running the GWAS

The GWAS function takes the model that was created by buildOneFac (or the other prebuilt GW-SEM functions) and conducts a GWAS. To run the GWAS, use the GWAS function. The syntax of the GWAS model is presented below:

GWAS(model, snpData, SNP=NULL, out="out.log")

**model:** an OpenMx model, specified using RAM or LISREL notation. The model argument is designed to take the output from e.g. buildOneFac (or the other prebuilt GW-SEM functions), but advanced users can specify their own arbitrary OpenMx Model.

**snpData:** a pathway to a file containing GWAS data. The data can be in a variety of forms, such as standard PLINK format (bed/bim/fam), PLINK2 format (pgen/pvar/psam), Oxford format (bgen/sample), or CSV format (csv format in much slower due to the lack of compression for non-binary files).

**SNP:** a numerical range that specifies the number of SNPs to be evaluated from the snpData file. This argument can be used to evaluate a subset of snps for model testing. e.g. 1:10 will run the first 10 snps to make sure that the model is functioning the way the users intends, that the files exist pathways are correct. This option is also very useful to specify a range of snps to be evaluated that is smaller than the complete file. For example, users may wish to run several discrete batches of analyses for chromosome 1, by running 1:10000, 100001:200000, etc. This prevents users from constructing numerous snap files for each chromosome. The default value of the SNP argument is NULL, which will run all snps in the file.

**out:** a file name or pathway where the output from the analysis will be saved. The default pathway is "out.log", which will save the file in the working directory. Users should take caution when specifying the output file name so that the output from different analyses/chromosomes do not overwrite existing files.

***


## Fitting the Two Factor Model

As an example, we will fit the two factor model by running the two lines of code presented below.

snpCovs( FacModelData = "Ord1fac.txt", vars = c("y1","y2","y3","y4","x1","x2","x3","x4"), controls = c("c1","c2","c3"), SNPdata = "SNP.txt", output = "Ord2fac") zeroOne = FALSE)
twofacDWLS( itemData = "Ord2fac.txt", snpCov = "Ord2faccov.txt", snpWei = "Ord2facwei.txt", f1Names = c("y1","y2","y3","y4"), f2Names = c("x1","x2","x3","x4"), Controls = c("c1","c2","c3"), output = "Ord2FacOut.txt")


As can be seen, the two factor GW-SEM results present a regression coefficient, standard error, t-statistic and p-value associated with each factor. As with the one factor GW-SEM, it is useful to construct manhattan plots for the p-values for each item. The Manhattan plot for the two factor GW-SEM can be constructed in an analogous way as the residuals GW-SEM above. The code for the two factor GW-SEM Manhattan plot is presented below.

Looking at the Manhattan plots, it appears that there are two hits for each factor. To dig deeper into these associations, we can examine the top set of SNPs for both Factors, as shown below. For simplicity, we will only look at the regression coefficients, the standard errors and the p-values for each factor.

The first set of results sorts the p-values with respect to Factor 1. As we saw on the Manhattan plots there are two genome-wide significant associations for Factor 1. The top hit for Factor 1 is rs2178 and the second hit is rs6001. Looking at the p-values, it is clear that that rs2178 is only associated with Factor 1, as the p-value for the association with Factor 2 is p = .67. The second set of results sorts the p-values with respect to Factor 2. Again there are two significant hits: rs2014 and rs6001. Similar to the Factor 1 case, rs2014 is only associated with Factor 2 (the p-value for its association with Factor 1 is .99). Importantly, rs6001 is associated with both factors. Accordingly, for this example there are SNPs with significant associations: rs2178 is only associated with Factor 1, rs2014 is only associated with Factor 2, and rs6001 is associated with both Factor 1 and Factor 2.

As with the previous models, it is now time to look at the other parameters in the model. For the two factor model, the parameters are stored in "twoFacEstimates.txt". Rather than looking at the first several estimates, this time we will look at the estimates for rs2178, rs2014, and rs6001 (the significant SNPs in the two factor model). These estimates are presented below.

The estimates of the corresponding parameters are very similar for each of the three significant SNPs. As would be expected, the largest difference between these models is that for the rs6001 model, the factor correlation is notably (but subtly) smaller than for the other two models (as shown in the cov12 column of the output), suggesting that the pleiotropic genetic effects are responsible for a part of the association between these latent factors.

Finally, will construct a QQ plot for each factor. The code to conduct these plots is presented below.

For the current example, there is no serious inflation of the test statistics relative to what would be expected under the null hypothesis. Note the two points that are substantially above the line in the top right corners of both QQ plots. These denote the significant SNPs for both factors.

A script to run all of the analyses for the residuals model can be found here. 

***


