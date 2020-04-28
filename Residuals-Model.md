# The Residuals Model

NOTE: THIS PAGE IS UNDER HEAVY REVISION AND THE INFORMATION MAY BE SEVERELY OUT OF DATE.

The Residuals GWAS Model is a variant of the [One Factor GWAS Model](https://github.com/bradverhulst/gwsem/wiki/One-Factor-Model) where the SNP directly predicts one or more of the item-specific residuals, after accounting for the latent variable.  The Figure above presents a schematic representation of the Residuals Model. Importantly, the same identification requirements are the same as the one factor GW-SEM model above. The notable difference is that the individual items are regressed on each SNP (&gamma;<sub>k</sub>). The residuals model allows researchers to regress a SNP on the residuals of the items that contribute to a latent factor. It is also possible to fit the residuals model so that the latent factor and a subset of the items are regressed on the SNPs. If you do this, in order to identify the SEM it is only possible to regress a subset of the items and the latent factor on the SNP or the model will not be identified. 

In the Figure below , the latent factor (F1) is the latent factor, and the observed items (xk) are indicators of the latent factor. The association between the latent factor and the observed indicators are estimated by the factor loadings (λk). The residual variances (δk) indicate the remaining variance in (xk) that is not shared with the latent factor. The regression of the observed items on the SNP (for all SNPs in the analysis) is depicted by (γk). 

![A schematic depiction of the Residuals Model](https://github.com/bradverhulst/gwsem/blob/master/exampleFigs/resid.jpg)

## Example

To demonstrate how to use the Residuals model function, we use the same simulated data that we used for the one factor GWAS model example. Specifically, we simulated data for 25,000 individuals with of 10,000 SNPs, three correlated items and 6 covariates (that are a proxy for age, sex, ancestry principle components or other confounds). The simulated data are loosely based upon the data used in the demonstration of Pritikin et al (under review). In the paper, we examined the association a latent substance use frequency variable that used tobacco, cannabis, and alcohol as indicators. The latent variable was regressed on each SNP with a minor allele frequency larger than 1%. All of the data and scripts that we used in this demonstration can be found here (https://github.com/bradverhulst/gwsem/tree/master/gwsemOneFacExample).


## Running the One-Factor Residuals GWAS

**Note: Many of these steps are similar to those that you would take to run the One Factor GWAS.**

The first step is opening R and loading the GW-SEM package into the R computing environment (which will also load all of the dependencies, such as OpenMx), which can be achieved by using the command below:

```ruby
require(gwsem)
```

The next step is to load the phenotypic data. This will include any items that define the latent variable or necessary covariates that you will include in the analysis, such as age, sex, or ancestry principle components. Once the phenotypic data has been loaded, it is advisable to make sure the data has been loaded properly. This can be done in a number of ways. For example, you can use the head command to inspect the first few lines of data, look at the means and variances, construct tables of ordinal variables, etc.  If your data didn't load properly, it will likely cause problems for the analysis and for the interpretation of the results.

```ruby
phenoData <- read.table("phenoData.txt", header=TRUE)
head(phenoData)
```

Once the data is loaded into R, you can recode the data, transform it, and tell R if we have ordinal or binary indicators using mxFactor(). The data for this example are simulated and continuous, and therefore, we will not be doing anything now, but if you would like to chop the indicators up into binary or ordinal variables, this would be when you would do it.


After you are satisfied the data is in the appropriate shape we can build a one factor GWAS model with the following command: 

```ruby
                                                                                       # You must tell GW-SEM:
addFacRes <- buildOneFacRes(phenoData,                                                 # what the data object is (which you read in above)
                     itemNames = c("tobacco", "cannabis", "alcohol"),                  # what the items of the latent factor are
                     res = c("tobacco", "cannabis", "alcohol"),                        # the items you want to regress onto the SNP (the default is all of the items)
                     factor = F,                                                       # factor is set to F by default
                     covariates=c('pc1','pc2','pc3','pc4','pc5'),                      # what covariates that you want to include in the analysis
                     fitfun = "WLS")                                                   # and the fit function that you would like to use (WLS is much faster than ML)

```

**Note about regressing the latent factor and SOME of the items on the SNPs:** The model is not identified if both the latent variable and all of the items are simultaneously regressed on the SNP. In some cases, however, it may be important to understand the effect of the SNP on both the latent factor and the items. In such cases, you must remove at least path from the SNP to the item residuals, and then it is possible to toggle the _factor_ argument from FALSE to TRUE.

You can take this object (addFacRes) which is technically an OpenMx model, and simply fit it using mxRun() 

```ruby
addFacResFit <- mxRun(addFacRes)
summary(addFacFit)
```
This is strongly advised, as it is a great time to test whether the model is being specified the way you want it to be and that you are not getting unrealistic estimates.

Provided that the model looks reasonable, you can plug the model that you have built into the GWAS function using the command below:

```ruby
GWAS(model = addFacRes,                                                                 # what model object you would like to fit
	snpData = 'example.pgen',                                                        # that path to the snpData file.
	out="FacRes.log",                                                                # the file that you would like to save the full results into
	SNP=1:200)                                                                       # the index of the snps (how many) you would like to fit
```

While GWAS function will take a while and frequently be done on a computing cluster, it is very useful to run a few SNPs (say 10 or 50) in an interactive mode to make sure that: all of your relative file paths to the genotypes are correct, the model is taking a reasonable amount of time (i.e. 1-2 seconds/snp), the SNPs are giving sensible estimates, etc., as the results from a few SNPs can often tell you if there is a problem and that you are running a nonsensical model. 

While most computing clusters have unique queue submission systems (and I would strongly advise you to run GWAS on a computing cluster), the R script that you provide will typically be similar to the one below:

```ruby
require(gwsem)

phenoData <- read.table("phenoData.txt", header=TRUE)
head(phenoData)

addFacRes <- buildOneFacRes(phenoData,                                                 # what the data object is (which you read in above)
                     c("tobacco", "cannabis", "alcohol"),                              # what the items of the latent factor are
                     covariates=c('pc1','pc2','pc3','pc4','pc5'),                      # what covariates that you want to include in the analysis
                     fitfun = "WLS")                                                   # and the fit function that you would like to use (WLS is much faster than ML)

GWAS(model = addFacRes,                                                                 # what model object you would like to fit
	snpData = 'example.pgen',                                                        # that path to the snpData file.
	out="latFac.log",                                                                # the file that you would like to save the full results into
	SNP=1:200)                                                                       # the index of the snps (how many) you would like to fit
```

The next step is to read the results into R. The output from the GWAS function contains all of the estimates and standard errors for all parameters in the model (for each SNP), as well as other general model fitting information.  While you are unlikely to want to read all of this output into R, it is useful to do this on a small test GWAS analysis to ensure that you are getting reasonable results and to familiarize yourself with what is information is available after the analyses, in case you need to explore a specific parameter or model in more detail. This can be done using the command below:  

```ruby
FullResult <- read.delim("latFac.log")
```

More likely, you are going to want to read the results into R for SNP regression coefficients. This function takes takes two arguments: the path to the data and the column in the results file for the parameter that you want to examine.

Now that we have run the residual's model, we have multiple parameters that we want to load into R (Three in this case). The function to do this is the same as for one parameter, but you need to do it three times (once for each parameter of interest). This gives several R objects.

```ruby
succinctTob <- loadResults(path = "facRes.log", focus =  "snp_to_tobacco")
succinctCan <- loadResults(path = "facRes.log", focus =  "snp_to_cannabis")
succinctAlc <- loadResults(path = "facRes.log", focus =  "snp_to_alcohol")
```

# Now we can plot all the residual manhattan plots

We can then construct a Manhattan plot using the GW-SEM plot() function. 

```ruby
plot(succinctTob)
plot(succinctCan)
plot(succinctAlc)
```

The loadResults() function formats the summary statistics from the analyses so that the data object can be seamlessly used by qqman, LDhub, and other post GWAS processing software.


# Additional considerations regarding the syntax: 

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

