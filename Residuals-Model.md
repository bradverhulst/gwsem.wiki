# The Residuals Model

NOTE: THIS PAGE IS UNDER HEAVY REVISION AND THE INFORMATION MAY BE SEVERELY OUT OF DATE.

![A schematic depiction of the Residuals Model](https://github.com/bradverhulst/gwsem/blob/master/exampleFigs/resid.jpg)

The Residuals Model is an extension of the [One Factor Model](https://github.com/bradverhulst/gwsem/wiki/One-Factor-Model) where the SNP directly predicts one or more of the item-specific residuals, after accounting for the latent variable.  The Figure above presents a schematic representation of the Residuals Model. Importantly, the same identification requirements are the same as the one factor GW-SEM model above. The notable difference is that the individual items are regressed on each SNP (&gamma;<sub>k</sub>). The residuals model allows researchers to regress a SNP on the residuals of the items that contribute to a latent factor. It is also possible to fit the residuals model so that the latent factor and a subset of the items are regressed on the SNPs. If you do this, in order to identify the SEM it is only possible to regress a subset of the items and the latent factor on the SNP or the model will not be identified. The model is still identified if all of the item residuals are regressed on the SNPs, but the latent factor is not. The syntax to fit the residuals model is:

buildOneFacRes(phenoData, itemNames, factor = F, res = itemNames, covariates=NULL, ..., fitfun = c("WLS","ML"), minMAF=0.01, modelType=c('RAM','LISREL'))

**phenoData:** the file pathway for the phenotypic data (e.g. "myData.txt" or "phenotype/myData.txt"). This data file can include more variables than those included in the analysis, but GW-SEM will only utilize the items/covariates that are specified. (The dangers of very large dataset is that they can take a long time to load and can take up space in the R environment. This should not affect processing speed for the GWAS analysis, but can create headaches for pre-processing).

**itemNames:** a character list of the names of the items that load onto the latent variable. These names must match variable names in the phenoData file.

**factor:** is a logical statement indicating whether or not the SEM will include a regression of the latent factor on the snp. The default is to not regress the latent variable on the snp.

**res:** is a character list of the names of the items where the residual will be regress onto the snp. The default is to regress all of the items onto the snp, but in doing so it is not possible to regress the latent factor onto the snp.

**covariates:** a character list of covariates that the latent variable will be regressed upon. The default vaule is NULL, but this is really a silly value as typically analysts will include e.g. age, sex, and ancestry principle components in the analysis.

**fitfun:** The fitfun argument specifies which fit function should be used in evaluating the GWAS model. Users may choose between the relatively rapid "WLS", or the slower but asymptotically optimal "ML". In many cases the the differences between the fit functions is trivial and the faster "WLS" option should be used, but in some situations the differences can be quite meaningful (such as when data are Missing at Random - MAR).

**minMAF:** The minimum valid minor allele frequency (MAF). Large differences between the variances of two variables in the same model can cause optimization failures that invalidate the model. Further, very small minor allele frequencies are more affected by outliers or influential observations. Accordingly, users can specify the minimum allowable MAF. The default value is MAF > .01. Users may also wish to filter out small MAF alleles from their genotype files in other software programs, such as PLINK.

**modelType:** GW-SEM models can be specified using either 'RAM' or 'LISREL' algebras. The use of these two interrelated algebraic formulations of SEM specifications provides additional structure to the model specification, reduces unintentional specification errors, and standardizes the model for the GWAS.

## Running the GWAS

The GWAS function takes the model that was created by **buildOneFacRes** (or the other prebuilt GW-SEM functions) and conducts a GWAS. To run the GWAS, use the GWAS function. The syntax of the GWAS model is presented below:

GWAS(model, snpData, SNP=NULL, out="out.log")

**model:** an OpenMx model, specified using RAM or LISREL notation. The model argument is designed to take the output from e.g. buildOneFac (or the other prebuilt GW-SEM functions), but advanced users can specify their own arbitrary OpenMx Model.

**snpData:** a pathway to a file containing GWAS data. The data can be in a variety of forms, such as standard PLINK format (bed/bim/fam), PLINK2 format (pgen/pvar/psam), Oxford format (bgen/sample), or CSV format (csv format in much slower due to the lack of compression for non-binary files).

**SNP:** a numerical range that specifies the number of SNPs to be evaluated from the snpData file. This argument can be used to evaluate a subset of snps for model testing. e.g. 1:10 will run the first 10 snps to make sure that the model is functioning the way the users intends, that the files exist pathways are correct. This option is also very useful to specify a range of snps to be evaluated that is smaller than the complete file. For example, users may wish to run several discrete batches of analyses for chromosome 1, by running 1:10000, 100001:200000, etc. This prevents users from constructing numerous snap files for each chromosome. The default value of the SNP argument is NULL, which will run all snps in the file.

**out:** a file name or pathway where the output from the analysis will be saved. The default pathway is "out.log", which will save the file in the working directory. Users should take caution when specifying the output file name so that the output from different analyses/chromosomes do not overwrite existing files.



*** 
## Fitting the Residuals Model

We will now walk through an example of using the residuals model. For the example presented here we will compare the results from a one factor GW-SEM model to the residuals GW-SEM model. This means that in addition to estimating the residuals model we will also estimate the one factor model. If you do not wish to estimate the one factor model, gwasDWLS() command can be removed. The code for the example analysis that we conducted is presented below.

snpCovs( FacModelData = "Ord1fac.txt", vars = c("i1","i2","i3","i4","i5"), controls = c("c1","c2","c3"), SNPdata = "SNP.txt", output = "Ord1fac") zeroOne = FALSE)
gwasDWLS( itemData = "Ord1fac.txt", snpCov = "Ord1faccov.txt", snpWei = "Ord1facwei.txt", VarNames = c("i1","i2","i3","i4","i5"), Controls = c("c1","c2","c3"), output = "Ord1Facout.txt")
resDWLS( itemData = "Ord1fac.txt", snpCov = "Ord1faccov.txt", snpWei = "Ord1facwei.txt", VarNames = c("i1","i2","i3","i4","i5"), Controls = c("c1","c2","c3"), resids = c("i1","i2","i3","i4","i5"), output = "OrdResOut.txt")
The output from gwasDWLS() is saved in "Ord1Facout.txt" and the output from resDWLS() is saved in "OrdResOut.txt


As can be seen, the output from the residuals model is a little more more complicated, with a regression coefficient, standard error, t statistic and p-value associated with each of the items. As with the one factor GW-SEM, to summarize the output it is useful to construct Manhattan plots of the p values for each item. To have a point of comparison, we will first construct a Manhattan plot for the one factor model.

The Manhattan plot for the one factor GW-SEM can be constructed in the same way as was done above (in fact, because we have used the same labels for the items and the covariates even though the actual data differ, it is possible to use exactly the same code). The one factor GW-SEM Manhattan plot for the current example is presented below.

Now let's put together the Manhattan plot for the 5 items. The code to do this is presented below. To stack the plots on top of each other the mfrow argument of the par() function is used, and to adjust the spacing around the plots the mar option is used.

As can be see in the Manhattan plot of the one factor GW-SEM analysis, there is a genome-wide significant association somewhere in the middle of the set of SNPs. Interestingly, there are absolutely no significant, or even suggestive, associations for the for any of the residuals.

Now, let's compare the top hit from the one factor GW-SEM to the residuals GW-SEM by searching for the genome-wide significant SNP from the one factor GW-SEM and selecting only that SNP from the residuals model. The code to do this is presented below.

As can be seen, the most significant association is between the latent factor and rs5218. Looking specifically at rs5218 in the residuals output shows that there is a consistent relationship between the SNP and all of the items. Specifically, the β’s ≈ .10 for all of the items, while the β = .18 for the latent factor. Further, the p-values for the items range from ≈ .01 to .001, falling well below even the suggestive threshold for genome wide significance. Accordingly, if we were to run a GWAS on each item separately we would conclude that there is no association between any of the items and any of the SNPs, but with the one Factor GW-SEM a genome-wide significant association can be detected. This is the pattern of results that we would expect if the SNP was associated with the latent factor rather than one of the specific items. By contrast, if the SNP was associated with one of the items but not the latent fator, then we would observe a single peak for that item, and a very reduced, likely non-significant peak for the latent factor (partly as a function of the magnitude of the significant item's factor loading).

As with the one factor GW-SEM, it is important to look at the other parameters in the model. For the residuals model, the parameters are stored in "resEstimates.txt" and for the one factor model they are stored in "estimates.txt". Rather than looking at the first several estimates, this time we will look at the estimates for rs5218 (the significant SNP in the one factor model) in both the residuals model and the one factor model. These estimates are presented below.

In the above figure, the estimates of the corresponding parameters are very similar. In fact, if the estimates were rounded to two decimal places (as is common in most publications), they would appear equivalent.

Finally, it is possible to construct a QQ plot of the test statistics. Because five items are regressed on the SNP in the residuals model, it is advisable to construct 5 QQ plots in addition to the QQ plot for the one factor model. The code to conduct these plots is presented below.

For the current example, there is no serious inflation of the test statistics relative to what would be expected under the null hypothesis.



A script to run all of the analyses for the residuals model can be found here.



***

