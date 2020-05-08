# Post-GWAS processing functions

GWAS analyses produce an enormous amount of results, and it can be daunting to wade through them.  
Many post-processing functions that GWAS analysts frequently use after conducting a standard GWAS are excellent.  Rather than re-invent the wheel, GW-SEM will format its output to make it trivially easy to integrate into several common Post-GWAS processing functions. To help simplify the post-analytical processing of the analyses, on this page we will present several useful tips for collating the results into objects that can be used by other common Post GWAS processing applications.

*** 
## Reading Summary Statistics into R

Because we are working with several chromosomes, which we typically analyze independently, and we can further chop into sub-sections of the chromosomes, we have several log files for each chromosome. My preference is to index the results across chromosomes using numbers, and along chromosomes using letters. Specifically, by using the _**snp**_ argument in the _**GWAS**_ function, it is possible to run a subset of SNP from a chromosome.  For example, if there were 275,321 SNPs on Chromosome 1,  294,693 SNPs on Chromosome 2, and 212,164 SNPs on Chromosome 3, you might want to run the analyses in batches of 100,000 SNPs plus a remainder. For chromosome 1, this would mean the results for SNPs 1 to 100000 would be in fac1a.log, SNPs 100001 to 200000 would be in fac1b.log, and SNPs 200001 to 275,321 would be in fac1b.log (with similar results for the other chromosomes).

To simplify things, we can construct a list of file names for each chr with the following code, and then read them all into R in one step, as shown below:

```ruby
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
```

We can then use these object in the loadResults function so that all the data for each chromosome is loaded into a single object.

```ruby
res <- loadResults(c(c1, c2, c3, c4, c5, c6, c7, c8, c9, c10,
	                 c11, c12, c13, c14, c15, c16, c17, c18, c19, c20,
					 c21, c22), "snp_to_F")
```

At this point we can combine the data from each chromosome into a single object, plot the data, write it to an external file, or use it as input for other post analytical GWAS analyses.

*** 
## Constructing a Manhattan Plot

Manhattan plots are one of the most common methods for presenting GWAS results.  While we have built a natural plotting function into GW-SEM the piggy-backs off of _**qqman**_, it is quite simple to construct a Manhattan plot in _**qqman**_ directly using the code below. Rather than plot the results into an graphics device, the code below constructs the plot in an external PDF document (which I find easier to work with when constructing figures for manuscripts).

```ruby
# Plot the manhattan plot
png("FacManhattan.pdf", width=1500, height=750)
par(cex.lab = 2, mai = c(1, 1, .1, .1) + 0.1, bg="transparent")
manhattan(conFac, p = "P", ylim = c(0,20))
dev.off()
```

*** 
## LDhub

A common post-analytical step in many GWAS is to estimate the SNP heritability from the summary statistics.  GW-SEM simplifies this process, such that when summary statistics are read into R with the _**loadResults**_ function, they are in the form that is required by [LD Hub](http://ldsc.broadinstitute.org), or a [local LD score regression analysis](https://github.com/bulik/ldsc).  All that users need to do is to write the results object to an external file.

***
## LocusZoom 

Once a region of interest has been identified, it is often useful to plot the relevant SNPs in the region, along with the information about the extent of linkage disequilibrium (LD) between the lead SNP and other SNPs in the region, recombination rates in the region, and known genes that are proximate to the lead SNP. [LocusZoom](http://locuszoom.org) provides an outstanding resource to efficiently construct and annotate these plots.

*** 

If you have suggestions or requests for software integration, please contact us and we will see what we can do (But be aware that the software is still under development and we may not be able to get to the request immediately).

