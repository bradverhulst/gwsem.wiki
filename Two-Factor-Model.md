# The Two Factor Model

***

WARNING: THE INFORMATION ON THIS PAGE IS UNDER REVISION, AND WE HOPE THAT IT WILL BE FINISHED VERY SOON.  NOT ALL THE INFORMATION HERE WILL BE COMPLETELY ACCURATE.

The third SEM included in the GW-SEM package is the two factor SEM. The Figure on the right presents a schematic representation of the two factor model. In this model, both latent factors (F1 & F2) are regressed on every SNP (βF1 & βF2) and the latent factors are allowed to correlate (ψ). It is important to note that in order for the two factor SEM to be identified, both latent factors must have at least three indicators (just as the one factor SEM had to have three indicators for the latent factor). While it is possible to include cross-loadings (items that load on both factors), it is necessary to have at least one unique item per factor. The syntax to fit the two factor model is:

snpCovs( FacModelData, vars, controls, SNPdata, output, zeroOne, runs, inc, start ) 
twofacDWLS( itemData, snpCov, snpWei, f1Names, f2Names, Controls, runs, output, inc)

Again, the snpCovs() function is the same function as was used for the one factor GW-SEM, but for the two factor model, a list of all of the items for both factors are included in the vars option. The twofacDWLS() is very similar, with two arguments that differ from the single factor model: f1Names which is a list of the items that are indicators of Factor 1, and f2Names which is a list of the items that are indicators of Factor 2. The other arguments operate in exactly the same way as with gwasDWLS().

Just as was done for the previous examples, the SNP data and the Phenotype data for the demonstration of the two factor model should be saved into a file folder along with the the GW-SEM script.


Fitting the Two Factor Model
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

![A schematic depiction of the Two-Factor GWAS Model](https://github.com/bradverhulst/gwsem/blob/master/exampleFigs/twoFactor.jpg)
