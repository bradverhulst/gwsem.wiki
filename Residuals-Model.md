#The Residuals Model

NOTE: THIS PAGE IS UNDER HEAVY REVISION AND THE INFORMATION MAY BE SEVERELY OUT OF DATE.

The next SEM included in the GW-SEM package is the residuals model. The Figure on the right presents a schematic representation of the residuals model, which has very similar parameters to the one factor model presented above. Importantly, the same identification requirements are the same as the one factor GW-SEM model above. The notable difference is that the individual items are regressed on each SNP (γk). The residuals model allows researchers to regress a SNP on the residuals of the items that contribute to a latent factor. It is also possible to fit the residuals model so that the latent factor and a subset of the items are regressed on the SNPs. If you do this, in order to identify the SEM it is only possible to regress a subset of the items and the latent factor on the SNP or the model will not be identified. The model is still identified if all of the item residuals are regressed on the SNPs, but the latent factor is not. The syntax to fit the residuals model is:

snpCovs( FacModelData, vars, controls, SNPdata, output, zeroOne, runs, inc, start )
resDWLS( itemData, snpCov, snpWei, VarNames, Controls, resids, factor, runs, output, inc)
The snpCovs() function is exactly the same function as was used for the one factor GW-SEM and the resDWLS() is very similar. The only two arguments that differ from the single factor model are resids which is a list of the items to be regressed on the SNPs, and factor which is a logical value asking whether the latent factor is to be regressed on the SNPs. The other arguments operate in exactly the same way as with gwasDWLS(). This similarity makes it easy to conduct follow-up analyses for the one factor model with minimal additional steps.

SNP data and Phenotype data for the demonstration of the residuals model should be saved into a file folder along with the the GW-SEM script.

Fitting the Residuals Model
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
![A schematic depiction of the Residuals Model](https://github.com/bradverhulst/gwsem/blob/master/exampleFigs/resid.jpg)

