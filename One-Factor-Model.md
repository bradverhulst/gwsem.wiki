# The One Factor Model

The One Factor model is the natural extension of most standard genome-wide association study (GWAS) techniques. 

In standard GWAS analyses, a phenotype is iteratively regressed on each single nucleotide polymorphism (SNP) in the users genomic data file (as well as a fixed set of covariate).  The One Factor Model in GW-SEM  allows users to regress a latent factor on each SNP (as well as a fixed set of covariate). This allows users to explicitly construct a measurement model (i.e. factor analysis) within the GWAS context. This framework allows users to go beyond thinking of phenotypes as directly measured variables or case-control status, opening up a whole array of innovative applications.  A general schematic depiction of the one factor model is presented in the figure below, but users should keep in mind that the number of items in the analysis and the specific parameterization of the model can be adjusted to suit the a specific research question. 

In the Figure below , the latent factor (F<sub>1</sub>) is the underlying (unmeasured) cause the observed items (x<sub>k</sub>). The association between the latent factor and the observed indicators are estimated by the factor loadings (&lambda;<sub>k</sub>). The residual variances (&delta;<sub>k</sub>) indicate the remaining variance in (x<sub>k</sub>) that is not shared with the latent factor. The regression of the latent factor on the SNP (for all SNPs in the analysis) is depicted by (&beta;<sub>k</sub>). It is important to mention that in order for a one factor model to be identified, you will need at least three items, but more items will improve the measurement components of the latent variable. While there are statistical tricks to that can be used to identify latent variables with two indicators, GW-SEM does not incorporate utilize these tricks. 

***

![Schematic Depiction of the One-Factor GWAS Model](https://github.com/bradverhulst/gwsem/blob/master/exampleFigs/singleFactor.jpg)


***
## Example
To demonstrate how to use these function, we use simulated data for a one factor GWAS model with 25,000 individuals consisting of 10,000 SNPs, three correlated items and 6 covariates (that are a proxy for age, sex, ancestry principle components or other confounds). The simulated data are loosely based upon the data used in the demonstration of Pritikin et al (under review). In the paper, we examined the association a latent substance use frequency variable that used tobacco, cannabis, and alcohol as indicators.  The latent variable was regressed on each SNP with a minor allele frequency larger than 1%.  As we are not allowed to post the data online, we simulated similar data that we use in this demonstration. All of the data and scripts that we used in this demonstration can be found here (https://github.com/bradverhulst/gwsem/tree/master/gwsemOneFacExample).

## Running the One-Factor GWAS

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
addFac <- buildOneFac(phenoData = phenoData,                                         # what the data object is (which you read in above)
                     itemNames = c("tobacco", "cannabis", "alcohol"),                # what the items of the latent factor are
                     covariates=c('pc1','pc2','pc3','pc4','pc5'),                    # what covariates that you want to include in the analysis
                     fitfun = "WLS")                                                 # and the fit function that you would like to use (WLS is much faster than ML)

```

# You can take this object (addFac) which is technically an OpenMx model, and simply fit it using mxRun() 
addFacFit <- mxRun(addFac)
summary(addFacFit)

# This is strongly advised, as it is a great time to learn if your model is being specified in a way that you didn't expect or that 
# the model is not giving you the answers that you are expecting

# Now, provided that the model looks reasonable, you can plug the model that you have built into the GWAS function
                                                                                     # To fit this function, you must tell GW-SEM :
GWAS(model = addFac,                                                                 # what model object you would like to fit
	snpData = 'example.pgen',                                                        # that path to the snpData file.
	out="latFac.log",                                                                # the file that you would like to save the full results into
	SNP=1:200)                                                                       # the index of the snps (how many) you would like to fit

# Note about snpData: The path to your snpData will likely include switching to a different directory (as you will likely do your analysis in a different
# folder than your SNP data). All you need to do is point to the data using relative paths. Further, it is able to take plink bed/bim/fam or pgen/psam/pvar 
# data or bgen data (oxford format)

# Note about SNP: This can be used to run a limited number of SNP (i.e. not the whole snp file). This is particularly useful if you would like to run chop up a 
# chr into several parts without cutting you actual genotype data into seperate files.

# This will take a while and frequently be done on a cluster.  If you chop up this script and remove the comments and insert you data, you can use it on your cluster


# The next step is to read the data in. While you are unlikely to want to read all of the output into R, it is useful to do this on a small test GWAS analysis
# to ensure that you are getting reasonable results.

FullResult <- read.delim("latFac.log")                            # This is didactically useful, but it contains much more information than most people want


# Then, we can read the results into R for a specific parameter. This function takes takes two arguments: the path to the data and the column in the results 
# file for the parameter that you want to examine.

succint <- loadResults(path = "latFac.log", focus =  "snp_to_F")

# I will give you a way to read several files into a single R object 

# Lastly, you can plot the results
plot(succint)


### The Residuals Model

# The process is very similar for the Latent factor model except that we are regressing the individual items on the SNP

# Again, the first thing that we would want to do is build a general model. 
# The function tells GW-SEM that you want to run the residuals model. This model takes a series of arguments: 
                                                                                       # You must tell GW-SEM:
addFacRes <- buildOneFacRes(phenoData,                                                 # what the data object is (which you read in above)
                     c("tobacco", "cannabis", "alcohol"),                              # what the items of the latent factor are
                     covariates=c('pc1','pc2','pc3','pc4','pc5'),                      # what covariates that you want to include in the analysis
                     fitfun = "WLS")                                                   # and the fit function that you would like to use (WLS is much faster than ML)


# Again, You can take this object (addFac) which is technically an OpenMx model, and simply fit it using mxRun() 
addFacResFit <- mxRun(addFacRes)
summary(addFacResFit)


# Then you will use the same function that we used for the latent variable model, with a different model object

GWAS(model = addFacRes, snpData = 'example.pgen', out="facRes.log", SNP=1:200)                 

# It is instructive to look at the results again, but this might be easier to do in linux rather than R
# This is how you load it into R
ResResult <- read.delim("facRes.log")                            


# Now that we have run the residual's model, we have multiple parameters that we want to load into R (Three in this case)
# The function to do this is the same as for one parameter, but you need to do it several times (once for each paramter). This gives several R objects.

succintTob <- loadResults(path = "facRes.log", focus =  "snp_to_tobacco")
succintCan <- loadResults(path = "facRes.log", focus =  "snp_to_cannabis")
succintAlc <- loadResults(path = "facRes.log", focus =  "snp_to_alcohol")

# Now we can plot all the residual manhattan plots

plot(succintTob)
plot(succintCan)
plot(succintAlc)


# Additional considerations: 

# Because we are working with numerous chromosomes, which we have chopped up into different chunks, we have several log files for each chromosome. For example, 
# we may have a set of log files such as: fac1a.log, fac1b.log, fac1c.log, fac1d.log, fac1e.log, fac1f.log, fac1g.log, fac1h.log.
# To simplify things, we can construct a list of file names for each chr with the following code.

c1  <- paste0(paste0("fac1",  letters)[1:8], ".log")
c2  <- paste0(paste0("fac2",  letters)[1:9], ".log")
c3  <- paste0(paste0("fac3",  letters)[1:7], ".log")
c4  <- paste0(paste0("fac4",  letters)[1:8], ".log")
c5  <- paste0(paste0("fac5",  letters)[1:7], ".log")
c6  <- paste0(paste0("fac6",  letters)[1:7], ".log")
c7  <- paste0(paste0("fac7",  letters)[1:6], ".log")
c8  <- paste0(paste0("fac8",  letters)[1:6], ".log")
c9  <- paste0(paste0("fac9",  letters)[1:5], ".log")
c10 <- paste0(paste0("fac10", letters)[1:5], ".log") 
c11 <- paste0(paste0("fac11", letters)[1:5], ".log")
c12 <- paste0(paste0("fac12", letters)[1:5], ".log")
c13 <- paste0(paste0("fac13", letters)[1:4], ".log")
c14 <- paste0(paste0("fac14", letters)[1:4], ".log")
c15 <- paste0(paste0("fac15", letters)[1:3], ".log")
c16 <- paste0(paste0("fac16", letters)[1:3], ".log")
c17 <- paste0(paste0("fac17", letters)[1:3], ".log")
c18 <- paste0(paste0("fac18", letters)[1:3], ".log")
c19 <- paste0(paste0("fac19", letters)[1:3], ".log")
c20 <- paste0(paste0("fac20", letters)[1:2], ".log")
c21 <- paste0(paste0("fac21", letters)[1:2], ".log")
c22 <- paste0(paste0("fac22", letters)[1:2], ".log")

# Then we can plug these files into the loadResults function so that all the data is loaded into a single object.

res <- loadResults(c(c1, c2, c3, c4, c5, c6, c7, c8, c9, c10,
	                 c11, c12, c13, c14, c15, c16, c17, c18, c19, c20,
					 c21, c22), "snp_to_F")
















***

## Suggestions for Conducting the Analysis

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

