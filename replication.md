The code below supplements the paper, "[Sum things are not what they seem: potential problems with the point-wise interpretation and analysis of radiocarbon-date proxies]()."

1: Simulate Data
================

In this section, we create a simulated radiocarbon-date database. We will then save that data in a format readable by OxCal, create an SPDF based on the data, and import a corresponding KDE model from OxCal output. Lastly, we will compare a couple of simple statistical models using these data (the raw counts, SPDF, and KDE models) as response variables.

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

Some parameters need to be chosen, but other options could be explored, obviously. The first parameter is the rate of increase for the monotonic function. This rate parameter will be stored in the variable "B" in the code below and set at 0.004. The next parameter is the length of the span of time for the response data, which we will set rather arbitrarily at 1000 years. Then, we can choose a start date at random from within the range of radiocarbon-date calibration allotting healthy buffers at the oldest and most recent ends to keep the final calibrated span of the data within the span of the IntCal15 calibration curve---i.e., between 45000 and 5000 BP. The last parameter is the number of dates to sample, which we will set at 500, which some authors have argued is the minimum number of radiocarbon samples required for SPDFs to be meaningful.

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

Next, we need to expand the `event_count` dataframe to include all of the years in which the count should be zero. These zeros are simply a function of random sampling, but they need to be included so that the simulated time grid is consistent. They were only excluded above because of the way we collated the data using existing R functions. In addition, we should create a `Time` variable that represents the passage of time instead of calendar years Before Present. The reasoning here being that years BP increase going backwards in time, which can easily lead to confusion. The following lines of code can be used to make these adjustments:

``` r
event_counts <- merge(data.frame(YBP=start:(end+1)),event_counts,by=1,all=T)
event_counts[which(is.na(event_counts[,2])),2] <- 0
event_counts$Time <- rev(1:span)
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

![Plot showing the raw simulated count time-series.](replication_files/figure-markdown_github/unnamed-chunk-5-1.png)

### *Simulate radiocarbon dates and calibrate*

Next, we take the calendar dates stored as `simdates` and calibrate them using the [Clam](http://www.chrono.qub.ac.uk/blaauw/clam.html) package.

``` r
simc14 <- t(sapply(simdates,calBP.14C))
c14post <- lapply(1:Ndates,
                    function(x){
                        capture.output(d <- calibrate(simc14[x,1],
                                                    simc14[x,2],
                                                    graph=F)$calib)
                        return(d)
                    })
```

The result of this code is a list called `c14post`. Each element in the list is a dataframe with two variables. The first column contains the calibrated date (year BP) and the second contains the corresponding density:

``` r
head(c14post[[1]])
```

    ##      [,1]         [,2]
    ## [1,] 8592 1.529442e-06
    ## [2,] 8593 2.259099e-06
    ## [3,] 8594 2.988756e-06
    ## [4,] 8595 3.718414e-06
    ## [5,] 8596 2.257273e-05
    ## [6,] 8597 4.142704e-05

### *OxCal*

For the KDE model we will need to use OxCal's `KDE_Model()` grouping function and then extract the model from the OxCal output. First, we need to export the simulated radiocarbon dates (uncalibrated) to a convenient OxCal-readable format. OxCal will take a .csv file as input and/or dates with there corresponding errors can be copy-and-pasted into OxCal's interface. So, the simplest way to get the data from R into OxCal is to save the `simc14` matrix as a .csv file using R's sequential default row.names as the sample ids (required by OxCal):

``` r
write.table(data.frame(Date=simc14[,1],
                    Error=simc14[,2]),
            col.names=F,
            quote=F,
            file="./OxCal_dates.csv")
```

Next, we run the KDE model in OxCal and then save the output (estimated likelihood-weighted KDE model) as another .csv file that can subsequently be imported into R. Beware that the KDE model takes a very long time to finish for models involving more than a few hundred dates (potentially weeks for 1000 events, in our experience).

Once it's finished, there are at least two different ways to get the data out of OxCal. One involves parsing a javascript file (.js) that OxCal outputs into the relevant project folder. The other, faster way is to just copy-and-paste the data. Select the `Raw data` option from the drop down menu at the top of the browser window displaying the OxCal app and navigate to the KDE model (or, from the `Table` view in OxCal, click on the icon highlighted in the image below).

![OxCal Icon linked to raw data](/media/data/wcarleton/Wikis/sumthings.wiki/Assets/oxcal_selection.png)

### *Calculate SPDF*

The calibrated date densities (contained in `c14post`) can now be summed to create an SPDF. First, we place the densities onto a common temporal grid and arrange them into a matrix. A simple function can generalize the process such that any set of densities could be arranged onto a common temporal grid even if the calibrated densities were not originally estimated at integer years---in this case, the densities are estimated at integer years and so they do not need to be interpolated, only extended beyond their tails so that they can be aligned. These extended regions will have densities very close to or equal to zero anyway if the corresponding estimates were formally computed and, thus, can be treated as zeros. Nevertheless, a general function for aligning the date densities that includes the possibility of interpolation could look like this:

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

To arrange the densities onto a common grid we need to know (or choose) the common span of time we want the final SPDF to cover. In this example, we will use the smallest span that includes all of the year-wise density estimates returned by `clam::calibrate`---i.e., the span that includes all the densities out to the tips of all density tails. To find the minimum and maximum dates for this enclosing span, we can use R's `range()` function and `lapply()` to grab the ranges for each individual density and then the range of all those individual ranges combined:

``` r
sample_date_range <- range(unlist(lapply(c14post,function(x)range(x[,1]))))
sample_date_range
```

    ## [1] 8382 9534

Now we can pass the `c14post` list to the general interpolation/alignment function in order to create a matrix. This matrix contains all of the calibrated date densities. Its columns are each a single event date density and the rows correspond to individual years:

``` r
c14_matrix <- calSampleApprox(c14post,
                            sample_date_range[1],
                            sample_date_range[2],
                            r=1)
c14_matrix[1:10,1:10]
```

    ##       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
    ##  [1,]    0    0    0    0    0    0    0    0    0     0
    ##  [2,]    0    0    0    0    0    0    0    0    0     0
    ##  [3,]    0    0    0    0    0    0    0    0    0     0
    ##  [4,]    0    0    0    0    0    0    0    0    0     0
    ##  [5,]    0    0    0    0    0    0    0    0    0     0
    ##  [6,]    0    0    0    0    0    0    0    0    0     0
    ##  [7,]    0    0    0    0    0    0    0    0    0     0
    ##  [8,]    0    0    0    0    0    0    0    0    0     0
    ##  [9,]    0    0    0    0    0    0    0    0    0     0
    ## [10,]    0    0    0    0    0    0    0    0    0     0

Next, we use the core R function `rowSums()` to produce a simple SPDF of the densities:

``` r
spdf <- data.frame(YBP=seq(sample_date_range[1],sample_date_range[2]),
                    SumDensity=rowSums(c14_matrix),
                    Time=rev(1:(diff(sample_date_range) + 1)))
head(spdf)
```

    ##    YBP   SumDensity Time
    ## 1 8382 3.813310e-06 1153
    ## 2 8383 7.354528e-06 1152
    ## 3 8384 1.332166e-05 1151
    ## 4 8385 1.813058e-05 1150
    ## 5 8386 4.867128e-05 1149
    ## 6 8387 7.856788e-05 1148

The original data and the SPDF can be plotted together so we can examine the correspondence (or lack thereof) between the two series:

``` r
p1 <- ggplot(data=event_counts) +
        geom_col(mapping=aes(y=Count,x=YBP),
                position="identity",
                alpha=0.8,
                colour=NA) +
        labs(y="Count") +
        xlim(c(sample_date_range[2],sample_date_range[1])) +
        theme_minimal() +
        theme(text = element_text(family="Times", size=12),
                axis.title.x=element_blank(),
                axis.text.x=element_blank(),
                axis.ticks.x=element_blank())
p2 <- ggplot(data=spdf) +
        geom_path(mapping=aes(y=SumDensity,x=YBP),
                alpha=0.8) +
        labs(y="Summed Density",
            x="Year BP") +
        xlim(c(sample_date_range[2],sample_date_range[1])) +
        theme_minimal() +
        theme(text = element_text(family="Times", size=12))
fig <- ggarrange(p1,p2,
                ncol=1,
                nrow=2,
                align="v")
fig
```

![Plots showing the raw simulated count time-series (top panel) and a corresponding SPDF (bottom panel).](replication_files/figure-markdown_github/unnamed-chunk-13-1.png)

2: Analyze the Data
===================

In this section we will use standard methods to analyze the simulated data.

Raw counts and no chronological uncertainty
-------------------------------------------

First, we can verify that the sampling (n=500) would normally be sufficient to estimate the target regression parameters and produce a reasonable confidence interval around that estimate. The model should also be able to predict at least most of the observed data---i.e., the observed points should fall within the 95% prediction envelope for the model.

Recalling that the original sample of simulated event dates were compiled into a dataframe called `event_counts`, we can use R's `glm()` function to estimate a simple Poisson regression model. In the model, the counts are the response variable and either the passage of time or calendar dates corresponding to the event counts can be used as the predictor (sole covariate). Though, it should be noted that using the calendar date in this example will lead to the opposite sign for the regression coefficient because years Before Present increase backwards in time, as we noted earlier. So, to reduce confusion we will use the passage of time for these analyses. The code for the Poisson model is as follows:

``` r
glm_poisson <- glm(Count~Time,
                    data=event_counts,
                    family=poisson)
coefs_glm_poisson <- summary(glm_poisson)$coefficients
summary(glm_poisson)
```

    ## 
    ## Call:
    ## glm(formula = Count ~ Time, family = poisson, data = event_counts)
    ## 
    ## Deviance Residuals: 
    ##      Min        1Q    Median        3Q       Max  
    ## -2.04302  -0.71593  -0.40935   0.07185   2.64291  
    ## 
    ## Coefficients:
    ##               Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept) -3.3784588  0.1743583  -19.38   <2e-16 ***
    ## Time         0.0041142  0.0002177   18.90   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## (Dispersion parameter for poisson family taken to be 1)
    ## 
    ##     Null deviance: 1265.53  on 999  degrees of freedom
    ## Residual deviance:  766.28  on 998  degrees of freedom
    ## AIC: 1506.9
    ## 
    ## Number of Fisher Scoring iterations: 6

As the R output above indicates, the model's estimate of the target regression coefficient (the `B` variable set at the top of this demonstration) is very close to the true value of 0.004. Importantly, the uncertainty (standard error) for that estimate includes the true parameter well within the standard 95% confidence interval (see the figure below). Thus, the sample size (500 dates) is clearly sufficient for finding the correct value in the absence of chronological uncertainty.

``` r
coef_samples <- data.frame(x=rnorm(n=100000,
                                    mean=coefs_glm_poisson[2,1],
                                    sd=coefs_glm_poisson[2,2]))
ggplot(data=coef_samples) +
    geom_vline(xintercept=B,colour="darkgrey",linetype=2) +
    geom_density(aes(x=x),fill="blue",alpha=0.6) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![Poisson GLM Regression Estimate](replication_files/figure-markdown_github/unnamed-chunk-15-1.png)

We can also check that the model looks like if fits the data properly. It should, if it's specified correctly and the sample is sufficient. A proper fit would mean that the 95% predictive interval includes the vast majority of the observations (ideally, all of them) and the mean prediction should look like the known monotonic exponentially increasing process we used to simulate the data. To visualize this quickly, we can plot the count series and overlay the model's predictions with a line for the mean prediction and an envelope for the confidence intervals.

``` r
predictions <- predict(glm_poisson,se.fit=T)
fit_glm_poisson <- data.frame(YBP=event_counts$YBP,
                                Mean=exp(predictions$fit),
                                Lower=exp(predictions$fit - (predictions$se.fit * 2)),
                                Upper=exp(predictions$fit + (predictions$se.fit * 2)))
prediction95_glm_poisson <- data.frame(YBP=event_counts$YBP,
                                        Lower=qpois(p=0.025,
                                            lambda=fit_glm_poisson$Mean),
                                        Upper=qpois(p=0.975,
                                            lambda=fit_glm_poisson$Mean))
```

``` r
ggplot(data=event_counts) +
    geom_col(mapping=aes(y=Count,x=YBP),
            position="identity") +
    geom_ribbon(data=prediction95_glm_poisson,
            mapping=aes(x=YBP,ymin=Lower,ymax=Upper),
            alpha=0.5,
            fill="steelblue") +
    geom_ribbon(data=fit_glm_poisson,
            mapping=aes(x=YBP,ymin=Lower,ymax=Upper),
            alpha=0.5,
            fill="blue") +
    geom_path(data=fit_glm_poisson,
            mapping=aes(y=Mean,x=YBP),
            alpha=0.8) +
    labs(y="Count",x="Years BP") +
    xlim(c(sample_date_range[2],sample_date_range[1])) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![Plot of Poisson regression fit including ~95% confidence interval for the mean estimate. The count data are represented by dark grey columns, the model's mean estimate is represented by the black line, the confidence interval for that mean is represented by the dark blue area, and the corresponding predictive interval based on the mean is represented by the lighter blue area.](replication_files/figure-markdown_github/unnamed-chunk-17-1.png)

As the figure shows, the model fits the data well. The mean prediction (black line in the figure) is a monotonic exponential function of time, as expected. The model's 95% predictive interval (based on that mean) includes the majority of the observations and conforms to our expectations given the known process---e.g., it increases along with the mean prediction as a function of time and remains positive everywhere. Importantly, there is no obvious pattern in the deviations of the observed sample from the mean prediction. Visually, therefore, this is a good model for the simulated count data.

SPDF Model
----------

Now we can see what happens when we attempt to use an SPDF as the response variable in a standard regression model. The SPDF is, in a way, an attempt to account for chronological uncertainty in radiocarbon dates---at least that was the basis for its original development. Performing the same set of operations as for the count data above, we can investigate how well it does (or doesn't) work as intended.

``` r
glm_gamma <- glm(SumDensity~Time,
                    data=spdf,
                    family=Gamma(link="log"))
coefs_glm_gamma <- summary(glm_gamma)$coefficients
summary(glm_gamma)
```

    ## 
    ## Call:
    ## glm(formula = SumDensity ~ Time, family = Gamma(link = "log"), 
    ##     data = spdf)
    ## 
    ## Deviance Residuals: 
    ##     Min       1Q   Median       3Q      Max  
    ## -4.9472  -0.1641   0.0617   0.2170   0.8354  
    ## 
    ## Coefficients:
    ##               Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept) -3.5018211  0.0250441 -139.83   <2e-16 ***
    ## Time         0.0036966  0.0000376   98.32   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## (Dispersion parameter for Gamma family taken to be 0.1805574)
    ## 
    ##     Null deviance: 2208.82  on 1152  degrees of freedom
    ## Residual deviance:  978.87  on 1151  degrees of freedom
    ## AIC: -886.42
    ## 
    ## Number of Fisher Scoring iterations: 7

``` r
coef_samples <- data.frame(x=rnorm(n=100000,
                                    mean=coefs_glm_gamma[2,1],
                                    sd=coefs_glm_gamma[2,2]))
ggplot(data=coef_samples) +
    geom_vline(xintercept=B,colour="darkgrey",linetype=2) +
    geom_density(aes(x=x),fill="blue",alpha=0.6) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![Gamma GLM Regression Estimate](replication_files/figure-markdown_github/unnamed-chunk-19-1.png)

``` r
predictions <- predict(glm_gamma,se.fit=T)
fit_glm_gamma <- data.frame(Time=spdf$Time,
                                Mean=exp(predictions$fit),
                                Lower=exp(predictions$fit - (predictions$se.fit * 2)),
                                Upper=exp(predictions$fit + (predictions$se.fit * 2)))
prediction95_glm_gamma <- data.frame(Time=spdf$Time,
                                        Lower=qgamma(p=0.025,
                                            shape=1,
                                            rate=1/fit_glm_gamma$Mean),
                                        Upper=qgamma(p=0.975,
                                            shape=1,
                                            rate=1/fit_glm_gamma$Mean))
```

``` r
ggplot(data=spdf) +
    geom_col(mapping=aes(y=SumDensity,x=Time),
            position="identity") +
    geom_ribbon(data=prediction95_glm_gamma,
            mapping=aes(x=Time,ymin=Lower,ymax=Upper),
            alpha=0.5,
            fill="steelblue") +
    geom_ribbon(data=fit_glm_gamma,
            mapping=aes(x=Time,ymin=Lower,ymax=Upper),
            alpha=0.5,
            fill="blue") +
    geom_path(data=fit_glm_gamma,
            mapping=aes(y=Mean,x=Time),
            alpha=0.8) +
    labs(y="SumDensity",x="Time") +
    xlim(c(1,nrow(spdf))) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![Plot of Gamma regression fit including ~95% confidence interval for the mean estimate. The count data have not been included in this plot because of scale differences between the counts and SPDFs. The regression model's estimate of the conditional mean is represented by the black line, the confidence interval for that estimate is represented by the dark blue area, and the corresponding predictive interval for the conditional mean is represented by the lighter blue area.](replication_files/figure-markdown_github/unnamed-chunk-21-1.png)

As the figures show, unlike the Poisson model, the Gamma model involving the SPDF is not performing well. The Gamma-SPDF model parameter estimate (for `B`) is far from the true value and excludes it at meaningful levels of certainty. Equally importantly, the model's predicted conditional mean (and 95% confidence interval for that prediction) are saying something about the observed data that simply isn't true: the model is suggesting that the observations should continue to grow exponentially. While this happens to be true of the simulated process by design, something is clearly missing from the model because it can only infer the target process from the observed data and *should* produce both an adequate estimate of the process *and* reasonable predictions for the observations. Clearly, the observed data---the SPDF---rises and then declines gradually; it does not grow exponentially in the way the model's predictions suggest.

Along similar lines, the observed data (the SPDF) differ systematically from the model's predictions. The SPDF snakes across the model's estimate of the process's conditional mean (black line) with observations consistently above or below the prediction depending on where their neighbours fall. However, the model is saying that the observations should be randomly distributed (according to a Gamma distribution with a mean that changes through time) throughout the light blue area (the 95% predictive region). Essentially, there is systematic patterning in the difference between the data and the model, which is usually a good indication that information is missing or misplaced. This model would fail standard diagnostics, raising concerns about any inferences drawn from it---we suspect most analysts would reject the model entirely. As we explain in the paper associated with this supplement, we strongly suspect that the model is mis-specified because the SPDF conflates chronological uncertainty with process variation. Information about chronological uncertainty is not being accounted for by the model and, instead, it is being treated simply like information about process variation. Consequently, the model we know should be correct---an exponential increasing function---does not fit the observed data and gives us misleading information about the true process.

KDE Model
---------

Turning to the OxCal KDE model, we can repeat the analysis we just ran to see whether the overall pattern changes. If our arguments laid out in the associated paper hold, we should see a similar bias in the focal parameter estimate and deviations between the regression model (both in terms of logic and numbers) and the KDE model (i.e., the observations).

Given the length of time it takes to produce a KDE model in OxCal, we will simply load a model prepared earlier. Consequently, this portion of the document is assessing a model not based on the exact date sample produced whenever the code above is run. The parameters are all the same and so the target value and principles explored are the same, but the specific sample is different. An SPDF of the same sample could be produced, however, for interested readers and, of course, the following code code easily be adjusted to use whatever KDE model is desired by simply changing the path to the file. The relevant sample, OxCal code, and OxCal results can be found in the `Assets` folder of [this GitHub repo](https://github.com/wccarleton/sumthings/wiki).

First we load a csv containing the KDE model, which has been copy-n-pasted from a running OxCal instance:

``` r
oxcal_kde <- read.csv(file="./Assets/oxcal_kde_post.csv",as.is=T)
oxcal_kde <- oxcal_kde[-which(oxcal_kde$KDE == 0),]
oxcal_kde$Time <- 1:nrow(oxcal_kde)
sample_date_range <- range(oxcal_kde$YBP)

ggplot(data=oxcal_kde) +
    geom_path(mapping=aes(y=KDE,x=YBP),
            alpha=0.8) +
    labs(y="Summed Density",
        x="Year BP") +
    xlim(c(sample_date_range[2],sample_date_range[1])) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![](replication_files/figure-markdown_github/unnamed-chunk-22-1.png)

Next, we run the same regression analysis and plot the results:

``` r
glm_gamma <- glm(KDE~Time,
                    data=oxcal_kde,
                    family=Gamma(link="log"))
coefs_glm_gamma <- summary(glm_gamma)$coefficients
summary(glm_gamma)
```

    ## 
    ## Call:
    ## glm(formula = KDE ~ Time, family = Gamma(link = "log"), data = oxcal_kde)
    ## 
    ## Deviance Residuals: 
    ##     Min       1Q   Median       3Q      Max  
    ## -5.0590  -2.0907  -0.0270   0.5905   1.2862  
    ## 
    ## Coefficients:
    ##               Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept) -3.362e+00  5.008e-02  -67.12   <2e-16 ***
    ## Time         3.677e-03  7.359e-05   49.97   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## (Dispersion parameter for Gamma family taken to be 0.737693)
    ## 
    ##     Null deviance: 5163.0  on 1177  degrees of freedom
    ## Residual deviance: 4369.3  on 1176  degrees of freedom
    ## AIC: -1683.5
    ## 
    ## Number of Fisher Scoring iterations: 22

``` r
coef_samples <- data.frame(x=rnorm(n=100000,
                                    mean=coefs_glm_gamma[2,1],
                                    sd=coefs_glm_gamma[2,2]))
ggplot(data=coef_samples) +
    geom_vline(xintercept=B,colour="darkgrey",linetype=2) +
    geom_density(aes(x=x),fill="blue",alpha=0.6) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![Gamma GLM Regression Estimate](replication_files/figure-markdown_github/unnamed-chunk-24-1.png)

``` r
predictions <- predict(glm_gamma,se.fit=T)
fit_glm_gamma <- data.frame(Time=oxcal_kde$Time,
                                Mean=exp(predictions$fit),
                                Lower=exp(predictions$fit - (predictions$se.fit * 2)),
                                Upper=exp(predictions$fit + (predictions$se.fit * 2)))
prediction95_glm_gamma <- data.frame(Time=oxcal_kde$Time,
                                        Lower=qgamma(p=0.025,
                                            shape=1,
                                            rate=1/fit_glm_gamma$Mean),
                                        Upper=qgamma(p=0.975,
                                            shape=1,
                                            rate=1/fit_glm_gamma$Mean))
```

``` r
ggplot(data=oxcal_kde) +
    geom_col(mapping=aes(y=KDE,x=Time),
            position="identity") +
    geom_ribbon(data=prediction95_glm_gamma,
            mapping=aes(x=Time,ymin=Lower,ymax=Upper),
            alpha=0.5,
            fill="steelblue") +
    geom_ribbon(data=fit_glm_gamma,
            mapping=aes(x=Time,ymin=Lower,ymax=Upper),
            alpha=0.5,
            fill="blue") +
    geom_path(data=fit_glm_gamma,
            mapping=aes(y=Mean,x=Time),
            alpha=0.8) +
    labs(y="KDE",x="Time") +
    xlim(c(1,nrow(oxcal_kde))) +
    theme_minimal() +
    theme(text = element_text(family="Times", size=12))
```

![Plot of Gamma regression fit including ~95% confidence interval for the mean estimate. The count data have not been included in this plot because of scale differences between the counts and KDEs. The regression model's estimate of the conditional mean is represented by the black line, the confidence interval for that estimate is represented by the dark blue area, and the corresponding predictive interval for the conditional mean is represented by the lighter blue area.](replication_files/figure-markdown_github/unnamed-chunk-26-1.png)

3: Notes
========

It should be emphasized that rerunning this demonstration will produce different results. Each time the script is run, the magnitude of the bias is likely to vary, but it will always be present on average. Also, as we stated at the beginning, other parameter settings could and should be tried. We ran this script many times and always saw the same overall pattern. There does seem to be an interesting relationship between calibration curve location and the degree of the bias. Older portions of the curve tend to lead to a larger bias than younger portions of the curve, which makes intuitive sense and would be well worth exploring systematically in future research.
