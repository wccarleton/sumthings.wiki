The code below replicates two of the analyses described in "[Sum things are not what they seem: potential problems with the point-wise interpretation and anlaysis of radiocarbon-date proxies]()."

1: Simulate Data
================

In this section, we create a simulated radiocarbon-date database.

R Requirements
--------------

First, we need to load required R libraries.

*Libraries*

``` r
library(clam)
library(ggplot2)
library(ggpubr)
```

Simulate Event Dates
--------------------

Next, we establish a simple function representing a hypothetical radiocarbon sample producing process. We will use a simple monotonic (exponential) increasing process. That process will then be passed to R's `sample()` function as the 'prob' argument. The function serves to weight the probability that a given date (year BP) will be randomly drawn from all of the possible dates in a given range. These dates will then constitute the sample used in the rest of the analyses.

Some parameters need to be chosen, but other options could be explored, obviously. The first parameter is the rate of increase for the monotonic function. This rate parameter will be denoted *β* in text and simply "B" in the code below. It will be set at 0.004. The next parameter is the length of the span of time for the response data, which we will set at 1000 years. Then, we can choose a start date at random from within the range of radiocarbon-date calibration allotting healthy buffers at the oldest and most recent ends to keep the final calibrated span of the data within the span of the IntCal15 calibration curve---i.e., between 45000 and 5000 BP. The last parameter is the number of dates to sample, which we will set at 500.

### *Parameters*

``` r
B <- 0.004
span = 1000
Ndates = 500
end = floor(runif(n=1,min=5000,max=45000))
start = end + span
```

With the necessary parameters set, we can evaluate the monotonic process and pass it to the `sample()` function in order to generate a random sample of dates (years BP). These dates are simulated event times, which we can then count per unit of time (years, in this case) in order to create count-based time-series.

### *Simulate calendar dates*

``` r
prob_fun <- exp(0:(span-1) * B)
simdates <- sample(x=start:(end+1),size=Ndates,replace=T,prob=prob_fun)
event_counts <- as.data.frame(table(simdates))
names(event_counts) <- c("YBP","Count")
event_counts$YBP <- as.numeric(levels(event_counts$YBP))
event_counts$Count <- as.numeric(event_counts$Count)
```

Before going on, we can plot the event-count series and make sure it's increasing with time as expected:

``` r
ggplot(data=event_counts) +
    geom_col(mapping=aes(y=Count,x=YBP),
            position="identity",
            alpha=0.8,
            colour=NA) +
    labs(y="Count",
        x="Year BP") +
    xlim(c(start,end)) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![](replication_files/figure-markdown_github/EventCountPlot-1.png)

### *Simulate radiocarbon dates and calibrate*

Next, we take the calendar dates stored as `simdates` and calibrate them using the [Clam](http://www.chrono.qub.ac.uk/blaauw/clam.html) package.

    simc14 <- t(sapply(simdates,calBP.14C))
    c14post <- lapply(1:Ndates,
                        function(x){
                            calibrate(simc14[x,1],
                                        simc14[x,2],
                                        graph=F)$calib
                        })

The result of this code is a list called `c14post`. Each element in the list is a dataframe with two variables. The first column contains the calibrated date (year BP) and the second contains the corresponding density:

``` r
head(c14post[[1]])
```

    ##       [,1]         [,2]
    ## [1,] 29685 1.023294e-06
    ## [2,] 29686 1.055535e-06
    ## [3,] 29687 1.087777e-06
    ## [4,] 29688 1.120018e-06
    ## [5,] 29689 1.152260e-06
    ## [6,] 29690 1.184501e-06

### *Calculate SPDF*

These densities can now be summed to create an SPDF. First, we place the densities onto a common temporal grid and arrange them into a matrix. A simple function can generalize the process such that any set of densities could be arrange onto a common temporal grid even if the calibrated densities were not originally estimated at integer years---in this case, the densities are estimated at integer years and so they do not need to be interpolated, only extended beyond the tails returned by `clam` so that they can be easily aligned. These extended regions will have densities very close to or equal to zero anyway. Nevertheless, a general function for aligning the date densities could look like this:

``` r
calSampleApprox <- function(x,t1,t2,r){
    n <- length(x)
    funs <- lapply(x,approxfun)
    y_list <- lapply(1:n,function(j)funs[[j]](seq(t1,t2,r)))
    y_mat <- do.call(cbind,y_list)
    y_mat[which(is.na(y_mat))] <- 0
    return(y_mat)
}
```

To arrange the densities onto a common grid we need to know (or choose) the common span of time we want the final SPDF to cover. In this example, we will simple use the smallest span that includes all of the year-wise density estimates returned by `clam::calibrate`---i.e., the span that includes all the densities out to the tips of the tails. To find the minimum and maximum dates for this enclosing span, we can use R's `range()` function and `lapply()` to grab the ranges for each individual density and then the range of all those ranges combined:

``` r
sample_date_range <- range(unlist(lapply(c14post,function(x)range(x[,1]))))
sample_date_range
```

    ## [1] 29651 32620

Now we can pass the `c14post` list to this function in order to create a matrix of calibrated date densities wherein the columns are each a single event date density and the rows refer to the density of the relevant calibrated date for a given year:

``` r
c14_matrix <- calSampleApprox(c14post,
                            sample_date_range[1],
                            sample_date_range[2],
                            r=1)
c14_matrix[1:10,1:10]
```

    ##       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9]        [,10]
    ##  [1,]    0    0    0    0    0    0    0    0    0 0.000000e+00
    ##  [2,]    0    0    0    0    0    0    0    0    0 0.000000e+00
    ##  [3,]    0    0    0    0    0    0    0    0    0 0.000000e+00
    ##  [4,]    0    0    0    0    0    0    0    0    0 0.000000e+00
    ##  [5,]    0    0    0    0    0    0    0    0    0 0.000000e+00
    ##  [6,]    0    0    0    0    0    0    0    0    0 1.006987e-06
    ##  [7,]    0    0    0    0    0    0    0    0    0 1.024254e-06
    ##  [8,]    0    0    0    0    0    0    0    0    0 1.041520e-06
    ##  [9,]    0    0    0    0    0    0    0    0    0 1.058787e-06
    ## [10,]    0    0    0    0    0    0    0    0    0 1.076054e-06

Next, we use the core R function `rowSums()` to produce a simple SPDF of the densities:

``` r
spdf <- data.frame(YBP=seq(sample_date_range[1],sample_date_range[2]),
                    Density=rowSums(c14_matrix))
head(spdf)
```

    ##     YBP      Density
    ## 1 29651 5.068626e-06
    ## 2 29652 9.186839e-06
    ## 3 29653 1.238599e-05
    ## 4 29654 1.865433e-05
    ## 5 29655 1.999744e-05
    ## 6 29656 2.538111e-05
