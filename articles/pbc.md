# PBC analysis using clustGLMM

In this vignette we analyze the PBC data using package **clustGLMM**
assuming that the number of clusters is known. This dataset has been
analyzed in Komárek and Komárková (2014) and Vávra et al. (2024) using
mixtures of GLMMs and both indicated the presence of two clusters. We
thus fit two groups specifying the mixture model fitted also in Vávra et
al. (2024).

The list of packages required for this analysis is:

``` r

library("survival")
library("mixAK")
library("clustGLMM")
```

### PBC910

The sequential PBC data can be found as `pbcseq` in package
**survival**. We restrict the analysis to patients who survived the
first 910 days (2.5 years). This subset was also considered in Komárek
and Komárková (2014) and is contained in the dataset `PBC910` in package
**mixAK**. Because we need more columns than `PBC910` provides we create
our data from object `pbcseq` but retain only the patients included in
`PBC910`.

``` r

data("PBC910", package = "mixAK")
data("pbc", package = "survival")
data <- merge(PBC910, pbcseq, by = c("id", "day", "platelet", "spiders"))
```

We thus have the following number of observations and variables as well
as subjects:

``` r

dim(data)
#> [1] 918  24
(n <- length(unique(data$id)))      
#> [1] 260
```

We prepare the outcomes for analysis by transforming some of the
variables:

``` r

data$ord_edema <- factor(data$edema, ordered = TRUE)
data$lalbumin <- log(data$albumin)
data$time <- data$day / 365.24
data$age <- data$age / 10
```

The analysis in Vávra et al. (2024) used the following outcome
variables:

- numeric serum bilirubin and albumin (both on log-scales),

- binary indicators of blood vessel malformations in the skin
  (`spiders`) and presence of hepatomegaly or enlarged liver (`hepato`),

- ordinal `edema` (0 = no edema, 0.5 = untreated or succesfully treated,
  1 = edema despite diuretic therapy).

We create the `family` argument to declare the type of the considered
outcomes for analysis with `clustGLMM`:

``` r

family <- c(lbili = "num", lalbumin = "num", 
            spiders = "bin", hepato = "bin",
            ord_edema = "ord")
```

We specify the same formulas for analysis for all outcomes. The fixed
effects part is an additive model with linear effect of `time` and `age`
adjusted for different `sex`. All these effects are assumed to be
group-specific. Finally, outcomes are joined via random intercepts.

``` r

formula <- list()
for (y in names(family)) {
  formula[[y]] <- list(fixed = ~ 1,
                       group = ~ time + age + sex,
                       random = ~ 1)
}
```

Below we show the summary of the variables considered within this
analysis:

``` r

summary(data[, c("time", "age", "sex", names(family))])
#>       time            age       sex         lbili           lalbumin        spiders     
#>  Min.   :0.000   Min.   :2.63   m: 97   Min.   :-2.303   Min.   :0.482   Min.   :0.000  
#>  1st Qu.:0.000   1st Qu.:4.14   f:821   1st Qu.:-0.357   1st Qu.:1.191   1st Qu.:0.000  
#>  Median :0.587   Median :4.88           Median : 0.182   Median :1.270   Median :0.000  
#>  Mean   :0.842   Mean   :4.90           Mean   : 0.387   Mean   :1.257   Mean   :0.269  
#>  3rd Qu.:1.161   3rd Qu.:5.61           3rd Qu.: 0.993   3rd Qu.:1.343   3rd Qu.:1.000  
#>  Max.   :2.481   Max.   :7.84           Max.   : 3.466   Max.   :2.081   Max.   :1.000  
#>                                                                          NAs    :5      
#>      hepato      ord_edema
#>  Min.   :0.000   0  :749  
#>  1st Qu.:0.000   0.5:146  
#>  Median :0.000   1  : 23  
#>  Mean   :0.454            
#>  3rd Qu.:1.000            
#>  Max.   :1.000            
#>  NAs    :6
```

We see that some of the outcome values are missing. However, for
`clustGLMM` there is no need to omit these rows from the analysis as
long as the missing values are only among the modelled outcomes.

Before analysis, we examine how the outcomes evolve in time:

``` r

layout(matrix(c(1, 1, 1, 2, 2, 2, 
                3, 3, 4, 4, 5, 5), nrow = 2, byrow = TRUE))
par(mar = c(4, 4, 1, 0.5))
plot_num_vs_x_grouped(data, y = "lbili", x = "time", id = "id")
plot_num_vs_x_grouped(data, y = "lalbumin", x = "time", id = "id")
plot_cat_vs_x_grouped(data, y = "spiders", x = "time", main = "spiders")
plot_cat_vs_x_grouped(data, y = "hepato", x = "time", main = "hepato")
plot_cat_vs_x_grouped(data, y = "ord_edema", x = "time", main = "ord_edema")
```

![](figure-pbc/plot-pbc-vs-time-1.png)

### Sampling MCMC using `clustGLMM`

Some of the key inputs for `clustGLMM` are already prepared (`family`,
`formula`), but there are still some key settings to be specified. Other
parameters than the regression coefficient parameters of the model may
also be set to be group-specific. The default setting is provided by

``` r

(varying <- default_varying())
#> prec_num    c_ord InvSigma     InvQ      naY 
#>     TRUE     TRUE    FALSE    FALSE    FALSE
```

Only the precision of the errors of numeric outcomes and ordered
intercepts are considered group-specific parameters by default. We set
the precision matrix (`InvSigma`) of the vector of random intercepts to
be group-specific as well, but keep its Wishart prior scale matrix
`InvQ` common to all groups. Missing outcome values will be always
predicted for the current cluster the individual is assigned to.

``` r

varying["InvSigma"] <- TRUE
```

Next, we specify which parameters are returned. We make just one change
compared to the default setting and that is to save the predicted
missing values.

``` r

save <- default_save()
save["naY"] <- TRUE
```

For `tuning` we will use the default settings using `experience = TRUE`
and for `param` the default setting when the number of clusters is
assumed known and thus no sparsity inducing priors are required for the
weights. We only change the rate parameter of the precision for the
noise term in the linear regression:

``` r

tuning <- default_tuning(experience = TRUE)
param <- default_param(sparse = FALSE)
param[["prec_num_rte"]] <- 1
```

We specify the extraction of two clusters. We also apply standardization
of covariates and outcomes to ensure that priors are non-informative. We
run three randomly initialized chains for initial 1000 iterations.

``` r

G <- 2
nchains <- 3
set.seed(12345678)
mcmc_burnin <- clustGLMM(formula = formula, id = "id", family = family,
                         data = data, G = G, nchains = nchains, iter = 1000, 
                         varying = varying, save = save, tuning = tuning,
                         param = param, standardize = TRUE)
#> 
#> Chain: 1, (1 %)Chain: 1, (2 %)Chain: 1, (3 %)Chain: 1, (4 %)Chain: 1, (5 %)Chain: 1, (6 %)Chain: 1, (7 %)Chain: 1, (8 %)Chain: 1, (9 %)Chain: 1, (10 %)Chain: 1, (11 %)Chain: 1, (12 %)Chain: 1, (13 %)Chain: 1, (14 %)Chain: 1, (15 %)Chain: 1, (16 %)Chain: 1, (17 %)Chain: 1, (18 %)Chain: 1, (19 %)Chain: 1, (20 %)Chain: 1, (21 %)Chain: 1, (22 %)Chain: 1, (23 %)Chain: 1, (24 %)Chain: 1, (25 %)Chain: 1, (26 %)Chain: 1, (27 %)Chain: 1, (28 %)Chain: 1, (29 %)Chain: 1, (30 %)Chain: 1, (31 %)Chain: 1, (32 %)Chain: 1, (33 %)Chain: 1, (34 %)Chain: 1, (35 %)Chain: 1, (36 %)Chain: 1, (37 %)Chain: 1, (38 %)Chain: 1, (39 %)Chain: 1, (40 %)Chain: 1, (41 %)Chain: 1, (42 %)Chain: 1, (43 %)Chain: 1, (44 %)Chain: 1, (45 %)Chain: 1, (46 %)Chain: 1, (47 %)Chain: 1, (48 %)Chain: 1, (49 %)Chain: 1, (50 %)Chain: 1, (51 %)Chain: 1, (52 %)Chain: 1, (53 %)Chain: 1, (54 %)Chain: 1, (55 %)Chain: 1, (56 %)Chain: 1, (57 %)Chain: 1, (58 %)Chain: 1, (59 %)Chain: 1, (60 %)Chain: 1, (61 %)Chain: 1, (62 %)Chain: 1, (63 %)Chain: 1, (64 %)Chain: 1, (65 %)Chain: 1, (66 %)Chain: 1, (67 %)Chain: 1, (68 %)Chain: 1, (69 %)Chain: 1, (70 %)Chain: 1, (71 %)Chain: 1, (72 %)Chain: 1, (73 %)Chain: 1, (74 %)Chain: 1, (75 %)Chain: 1, (76 %)Chain: 1, (77 %)Chain: 1, (78 %)Chain: 1, (79 %)Chain: 1, (80 %)Chain: 1, (81 %)Chain: 1, (82 %)Chain: 1, (83 %)Chain: 1, (84 %)Chain: 1, (85 %)Chain: 1, (86 %)Chain: 1, (87 %)Chain: 1, (88 %)Chain: 1, (89 %)Chain: 1, (90 %)Chain: 1, (91 %)Chain: 1, (92 %)Chain: 1, (93 %)Chain: 1, (94 %)Chain: 1, (95 %)Chain: 1, (96 %)Chain: 1, (97 %)Chain: 1, (98 %)Chain: 1, (99 %)Chain: 1, (100 %)
#> 
#> Chain: 2, (1 %)Chain: 2, (2 %)Chain: 2, (3 %)Chain: 2, (4 %)Chain: 2, (5 %)Chain: 2, (6 %)Chain: 2, (7 %)Chain: 2, (8 %)Chain: 2, (9 %)Chain: 2, (10 %)Chain: 2, (11 %)Chain: 2, (12 %)Chain: 2, (13 %)Chain: 2, (14 %)Chain: 2, (15 %)Chain: 2, (16 %)Chain: 2, (17 %)Chain: 2, (18 %)Chain: 2, (19 %)Chain: 2, (20 %)Chain: 2, (21 %)Chain: 2, (22 %)Chain: 2, (23 %)Chain: 2, (24 %)Chain: 2, (25 %)Chain: 2, (26 %)Chain: 2, (27 %)Chain: 2, (28 %)Chain: 2, (29 %)Chain: 2, (30 %)Chain: 2, (31 %)Chain: 2, (32 %)Chain: 2, (33 %)Chain: 2, (34 %)Chain: 2, (35 %)Chain: 2, (36 %)Chain: 2, (37 %)Chain: 2, (38 %)Chain: 2, (39 %)Chain: 2, (40 %)Chain: 2, (41 %)Chain: 2, (42 %)Chain: 2, (43 %)Chain: 2, (44 %)Chain: 2, (45 %)Chain: 2, (46 %)Chain: 2, (47 %)Chain: 2, (48 %)Chain: 2, (49 %)Chain: 2, (50 %)Chain: 2, (51 %)Chain: 2, (52 %)Chain: 2, (53 %)Chain: 2, (54 %)Chain: 2, (55 %)Chain: 2, (56 %)Chain: 2, (57 %)Chain: 2, (58 %)Chain: 2, (59 %)Chain: 2, (60 %)Chain: 2, (61 %)Chain: 2, (62 %)Chain: 2, (63 %)Chain: 2, (64 %)Chain: 2, (65 %)Chain: 2, (66 %)Chain: 2, (67 %)Chain: 2, (68 %)Chain: 2, (69 %)Chain: 2, (70 %)Chain: 2, (71 %)Chain: 2, (72 %)Chain: 2, (73 %)Chain: 2, (74 %)Chain: 2, (75 %)Chain: 2, (76 %)Chain: 2, (77 %)Chain: 2, (78 %)Chain: 2, (79 %)Chain: 2, (80 %)Chain: 2, (81 %)Chain: 2, (82 %)Chain: 2, (83 %)Chain: 2, (84 %)Chain: 2, (85 %)Chain: 2, (86 %)Chain: 2, (87 %)Chain: 2, (88 %)Chain: 2, (89 %)Chain: 2, (90 %)Chain: 2, (91 %)Chain: 2, (92 %)Chain: 2, (93 %)Chain: 2, (94 %)Chain: 2, (95 %)Chain: 2, (96 %)Chain: 2, (97 %)Chain: 2, (98 %)Chain: 2, (99 %)Chain: 2, (100 %)
#> 
#> Chain: 3, (1 %)Chain: 3, (2 %)Chain: 3, (3 %)Chain: 3, (4 %)Chain: 3, (5 %)Chain: 3, (6 %)Chain: 3, (7 %)Chain: 3, (8 %)Chain: 3, (9 %)Chain: 3, (10 %)Chain: 3, (11 %)Chain: 3, (12 %)Chain: 3, (13 %)Chain: 3, (14 %)Chain: 3, (15 %)Chain: 3, (16 %)Chain: 3, (17 %)Chain: 3, (18 %)Chain: 3, (19 %)Chain: 3, (20 %)Chain: 3, (21 %)Chain: 3, (22 %)Chain: 3, (23 %)Chain: 3, (24 %)Chain: 3, (25 %)Chain: 3, (26 %)Chain: 3, (27 %)Chain: 3, (28 %)Chain: 3, (29 %)Chain: 3, (30 %)Chain: 3, (31 %)Chain: 3, (32 %)Chain: 3, (33 %)Chain: 3, (34 %)Chain: 3, (35 %)Chain: 3, (36 %)Chain: 3, (37 %)Chain: 3, (38 %)Chain: 3, (39 %)Chain: 3, (40 %)Chain: 3, (41 %)Chain: 3, (42 %)Chain: 3, (43 %)Chain: 3, (44 %)Chain: 3, (45 %)Chain: 3, (46 %)Chain: 3, (47 %)Chain: 3, (48 %)Chain: 3, (49 %)Chain: 3, (50 %)Chain: 3, (51 %)Chain: 3, (52 %)Chain: 3, (53 %)Chain: 3, (54 %)Chain: 3, (55 %)Chain: 3, (56 %)Chain: 3, (57 %)Chain: 3, (58 %)Chain: 3, (59 %)Chain: 3, (60 %)Chain: 3, (61 %)Chain: 3, (62 %)Chain: 3, (63 %)Chain: 3, (64 %)Chain: 3, (65 %)Chain: 3, (66 %)Chain: 3, (67 %)Chain: 3, (68 %)Chain: 3, (69 %)Chain: 3, (70 %)Chain: 3, (71 %)Chain: 3, (72 %)Chain: 3, (73 %)Chain: 3, (74 %)Chain: 3, (75 %)Chain: 3, (76 %)Chain: 3, (77 %)Chain: 3, (78 %)Chain: 3, (79 %)Chain: 3, (80 %)Chain: 3, (81 %)Chain: 3, (82 %)Chain: 3, (83 %)Chain: 3, (84 %)Chain: 3, (85 %)Chain: 3, (86 %)Chain: 3, (87 %)Chain: 3, (88 %)Chain: 3, (89 %)Chain: 3, (90 %)Chain: 3, (91 %)Chain: 3, (92 %)Chain: 3, (93 %)Chain: 3, (94 %)Chain: 3, (95 %)Chain: 3, (96 %)Chain: 3, (97 %)Chain: 3, (98 %)Chain: 3, (99 %)Chain: 3, (100 %)
```

The default `plot` output informs us about the evolution of number of
patients within each cluster separately for the three chains:

``` r

plot(mcmc_burnin)
```

![](figure-pbc/plot-mcmc-burnin-1.png)

We also explore the log-likelihood values:

``` r

plot(mcmc_burnin, "loglik")
```

![](figure-pbc/plot-mcmc-burnin-loglik-1.png)

Next, we explore the acceptance rates:

``` r

print(summary(mcmc_burnin), which = "accept")
#> -----------------------------------------------------------------------
#> Chain 1
#> -----------------------------------------------------------------------
#> 
#> Proposal acceptance rates grouped and summarized by parameters
#> -----------------------------------------------------------------------
#>                    Min % Mean % Max %
#> e0                 70.51  70.51 70.51
#> beta_bin_spiders   37.44  37.64 37.83
#> beta_bin_hepato    37.47  37.84 38.21
#> beta_ord_ord_edema 68.65  69.38 70.11
#> a_ord_ord_edema    75.96  76.34 76.72
#> b                  57.96  59.76 62.82
```

We decide to adjust the proposal distributions:

``` r

tuning <- default_tuning(const_proposal_e0 = 4, 
                         const_proposal_beta_bin = 1.2, 
                         const_proposal_beta_ord = 1.5, 
                         const_proposal_a_ord = 2.5,
                         const_proposal_b = 1.2, 
                         df_proposal_b = 20)
```

We continue to sample from the initial values set to `mcmc_burnin$last`
and sample $`2\,000`$ iterations using the new tuning setting.

``` r

set.seed(12345678)
mcmc_burnin2 <- clustGLMM(formula = formula, id = "id", family = family,
                          data = data, G = G, nchains = nchains, iter = 2000, 
                          inits = mcmc_burnin$last, varying = varying,
                          save = save, tuning = tuning, param = param,
                          standardize = TRUE)
#> 
#> Chain: 1, (1 %)Chain: 1, (2 %)Chain: 1, (3 %)Chain: 1, (4 %)Chain: 1, (5 %)Chain: 1, (6 %)Chain: 1, (7 %)Chain: 1, (8 %)Chain: 1, (9 %)Chain: 1, (10 %)Chain: 1, (11 %)Chain: 1, (12 %)Chain: 1, (13 %)Chain: 1, (14 %)Chain: 1, (15 %)Chain: 1, (16 %)Chain: 1, (17 %)Chain: 1, (18 %)Chain: 1, (19 %)Chain: 1, (20 %)Chain: 1, (21 %)Chain: 1, (22 %)Chain: 1, (23 %)Chain: 1, (24 %)Chain: 1, (25 %)Chain: 1, (26 %)Chain: 1, (27 %)Chain: 1, (28 %)Chain: 1, (29 %)Chain: 1, (30 %)Chain: 1, (31 %)Chain: 1, (32 %)Chain: 1, (33 %)Chain: 1, (34 %)Chain: 1, (35 %)Chain: 1, (36 %)Chain: 1, (37 %)Chain: 1, (38 %)Chain: 1, (39 %)Chain: 1, (40 %)Chain: 1, (41 %)Chain: 1, (42 %)Chain: 1, (43 %)Chain: 1, (44 %)Chain: 1, (45 %)Chain: 1, (46 %)Chain: 1, (47 %)Chain: 1, (48 %)Chain: 1, (49 %)Chain: 1, (50 %)Chain: 1, (51 %)Chain: 1, (52 %)Chain: 1, (53 %)Chain: 1, (54 %)Chain: 1, (55 %)Chain: 1, (56 %)Chain: 1, (57 %)Chain: 1, (58 %)Chain: 1, (59 %)Chain: 1, (60 %)Chain: 1, (61 %)Chain: 1, (62 %)Chain: 1, (63 %)Chain: 1, (64 %)Chain: 1, (65 %)Chain: 1, (66 %)Chain: 1, (67 %)Chain: 1, (68 %)Chain: 1, (69 %)Chain: 1, (70 %)Chain: 1, (71 %)Chain: 1, (72 %)Chain: 1, (73 %)Chain: 1, (74 %)Chain: 1, (75 %)Chain: 1, (76 %)Chain: 1, (77 %)Chain: 1, (78 %)Chain: 1, (79 %)Chain: 1, (80 %)Chain: 1, (81 %)Chain: 1, (82 %)Chain: 1, (83 %)Chain: 1, (84 %)Chain: 1, (85 %)Chain: 1, (86 %)Chain: 1, (87 %)Chain: 1, (88 %)Chain: 1, (89 %)Chain: 1, (90 %)Chain: 1, (91 %)Chain: 1, (92 %)Chain: 1, (93 %)Chain: 1, (94 %)Chain: 1, (95 %)Chain: 1, (96 %)Chain: 1, (97 %)Chain: 1, (98 %)Chain: 1, (99 %)Chain: 1, (100 %)
#> 
#> Chain: 2, (1 %)Chain: 2, (2 %)Chain: 2, (3 %)Chain: 2, (4 %)Chain: 2, (5 %)Chain: 2, (6 %)Chain: 2, (7 %)Chain: 2, (8 %)Chain: 2, (9 %)Chain: 2, (10 %)Chain: 2, (11 %)Chain: 2, (12 %)Chain: 2, (13 %)Chain: 2, (14 %)Chain: 2, (15 %)Chain: 2, (16 %)Chain: 2, (17 %)Chain: 2, (18 %)Chain: 2, (19 %)Chain: 2, (20 %)Chain: 2, (21 %)Chain: 2, (22 %)Chain: 2, (23 %)Chain: 2, (24 %)Chain: 2, (25 %)Chain: 2, (26 %)Chain: 2, (27 %)Chain: 2, (28 %)Chain: 2, (29 %)Chain: 2, (30 %)Chain: 2, (31 %)Chain: 2, (32 %)Chain: 2, (33 %)Chain: 2, (34 %)Chain: 2, (35 %)Chain: 2, (36 %)Chain: 2, (37 %)Chain: 2, (38 %)Chain: 2, (39 %)Chain: 2, (40 %)Chain: 2, (41 %)Chain: 2, (42 %)Chain: 2, (43 %)Chain: 2, (44 %)Chain: 2, (45 %)Chain: 2, (46 %)Chain: 2, (47 %)Chain: 2, (48 %)Chain: 2, (49 %)Chain: 2, (50 %)Chain: 2, (51 %)Chain: 2, (52 %)Chain: 2, (53 %)Chain: 2, (54 %)Chain: 2, (55 %)Chain: 2, (56 %)Chain: 2, (57 %)Chain: 2, (58 %)Chain: 2, (59 %)Chain: 2, (60 %)Chain: 2, (61 %)Chain: 2, (62 %)Chain: 2, (63 %)Chain: 2, (64 %)Chain: 2, (65 %)Chain: 2, (66 %)Chain: 2, (67 %)Chain: 2, (68 %)Chain: 2, (69 %)Chain: 2, (70 %)Chain: 2, (71 %)Chain: 2, (72 %)Chain: 2, (73 %)Chain: 2, (74 %)Chain: 2, (75 %)Chain: 2, (76 %)Chain: 2, (77 %)Chain: 2, (78 %)Chain: 2, (79 %)Chain: 2, (80 %)Chain: 2, (81 %)Chain: 2, (82 %)Chain: 2, (83 %)Chain: 2, (84 %)Chain: 2, (85 %)Chain: 2, (86 %)Chain: 2, (87 %)Chain: 2, (88 %)Chain: 2, (89 %)Chain: 2, (90 %)Chain: 2, (91 %)Chain: 2, (92 %)Chain: 2, (93 %)Chain: 2, (94 %)Chain: 2, (95 %)Chain: 2, (96 %)Chain: 2, (97 %)Chain: 2, (98 %)Chain: 2, (99 %)Chain: 2, (100 %)
#> 
#> Chain: 3, (1 %)Chain: 3, (2 %)Chain: 3, (3 %)Chain: 3, (4 %)Chain: 3, (5 %)Chain: 3, (6 %)Chain: 3, (7 %)Chain: 3, (8 %)Chain: 3, (9 %)Chain: 3, (10 %)Chain: 3, (11 %)Chain: 3, (12 %)Chain: 3, (13 %)Chain: 3, (14 %)Chain: 3, (15 %)Chain: 3, (16 %)Chain: 3, (17 %)Chain: 3, (18 %)Chain: 3, (19 %)Chain: 3, (20 %)Chain: 3, (21 %)Chain: 3, (22 %)Chain: 3, (23 %)Chain: 3, (24 %)Chain: 3, (25 %)Chain: 3, (26 %)Chain: 3, (27 %)Chain: 3, (28 %)Chain: 3, (29 %)Chain: 3, (30 %)Chain: 3, (31 %)Chain: 3, (32 %)Chain: 3, (33 %)Chain: 3, (34 %)Chain: 3, (35 %)Chain: 3, (36 %)Chain: 3, (37 %)Chain: 3, (38 %)Chain: 3, (39 %)Chain: 3, (40 %)Chain: 3, (41 %)Chain: 3, (42 %)Chain: 3, (43 %)Chain: 3, (44 %)Chain: 3, (45 %)Chain: 3, (46 %)Chain: 3, (47 %)Chain: 3, (48 %)Chain: 3, (49 %)Chain: 3, (50 %)Chain: 3, (51 %)Chain: 3, (52 %)Chain: 3, (53 %)Chain: 3, (54 %)Chain: 3, (55 %)Chain: 3, (56 %)Chain: 3, (57 %)Chain: 3, (58 %)Chain: 3, (59 %)Chain: 3, (60 %)Chain: 3, (61 %)Chain: 3, (62 %)Chain: 3, (63 %)Chain: 3, (64 %)Chain: 3, (65 %)Chain: 3, (66 %)Chain: 3, (67 %)Chain: 3, (68 %)Chain: 3, (69 %)Chain: 3, (70 %)Chain: 3, (71 %)Chain: 3, (72 %)Chain: 3, (73 %)Chain: 3, (74 %)Chain: 3, (75 %)Chain: 3, (76 %)Chain: 3, (77 %)Chain: 3, (78 %)Chain: 3, (79 %)Chain: 3, (80 %)Chain: 3, (81 %)Chain: 3, (82 %)Chain: 3, (83 %)Chain: 3, (84 %)Chain: 3, (85 %)Chain: 3, (86 %)Chain: 3, (87 %)Chain: 3, (88 %)Chain: 3, (89 %)Chain: 3, (90 %)Chain: 3, (91 %)Chain: 3, (92 %)Chain: 3, (93 %)Chain: 3, (94 %)Chain: 3, (95 %)Chain: 3, (96 %)Chain: 3, (97 %)Chain: 3, (98 %)Chain: 3, (99 %)Chain: 3, (100 %)
```

We explore again the acceptance rates obtained after chaing the tuning
parameters:

``` r

print(summary(mcmc_burnin2), which = "accept")
#> -----------------------------------------------------------------------
#> Chain 1
#> -----------------------------------------------------------------------
#> 
#> Proposal acceptance rates grouped and summarized by parameters
#> -----------------------------------------------------------------------
#>                    Min % Mean % Max %
#> e0                 30.80  30.80  30.8
#> beta_bin_spiders   29.25  29.98  30.7
#> beta_bin_hepato    28.80  29.85  30.9
#> beta_ord_ord_edema 27.85  27.98  28.1
#> a_ord_ord_edema    21.45  21.68  21.9
#> b                  20.40  23.29  27.5
```

Then we inspect some trace plots to assess convergence:

``` r

plot(mcmc_burnin2)
```

![](figure-pbc/plot-mcmc-burnin2-1.png)

We continue to sample further $`10\,000`$ iterations starting from the
last draw.

``` r

set.seed(12345678)
mcmc <- clustGLMM(formula = formula, id = "id", family = family,
                  data = data, G = G, nchains = nchains, iter = 10000, 
                  inits = mcmc_burnin2$last, varying = varying,
                  save = save, tuning = tuning, param = param, 
                  standardize = TRUE)
#> 
#> Chain: 1, (1 %)Chain: 1, (2 %)Chain: 1, (3 %)Chain: 1, (4 %)Chain: 1, (5 %)Chain: 1, (6 %)Chain: 1, (7 %)Chain: 1, (8 %)Chain: 1, (9 %)Chain: 1, (10 %)Chain: 1, (11 %)Chain: 1, (12 %)Chain: 1, (13 %)Chain: 1, (14 %)Chain: 1, (15 %)Chain: 1, (16 %)Chain: 1, (17 %)Chain: 1, (18 %)Chain: 1, (19 %)Chain: 1, (20 %)Chain: 1, (21 %)Chain: 1, (22 %)Chain: 1, (23 %)Chain: 1, (24 %)Chain: 1, (25 %)Chain: 1, (26 %)Chain: 1, (27 %)Chain: 1, (28 %)Chain: 1, (29 %)Chain: 1, (30 %)Chain: 1, (31 %)Chain: 1, (32 %)Chain: 1, (33 %)Chain: 1, (34 %)Chain: 1, (35 %)Chain: 1, (36 %)Chain: 1, (37 %)Chain: 1, (38 %)Chain: 1, (39 %)Chain: 1, (40 %)Chain: 1, (41 %)Chain: 1, (42 %)Chain: 1, (43 %)Chain: 1, (44 %)Chain: 1, (45 %)Chain: 1, (46 %)Chain: 1, (47 %)Chain: 1, (48 %)Chain: 1, (49 %)Chain: 1, (50 %)Chain: 1, (51 %)Chain: 1, (52 %)Chain: 1, (53 %)Chain: 1, (54 %)Chain: 1, (55 %)Chain: 1, (56 %)Chain: 1, (57 %)Chain: 1, (58 %)Chain: 1, (59 %)Chain: 1, (60 %)Chain: 1, (61 %)Chain: 1, (62 %)Chain: 1, (63 %)Chain: 1, (64 %)Chain: 1, (65 %)Chain: 1, (66 %)Chain: 1, (67 %)Chain: 1, (68 %)Chain: 1, (69 %)Chain: 1, (70 %)Chain: 1, (71 %)Chain: 1, (72 %)Chain: 1, (73 %)Chain: 1, (74 %)Chain: 1, (75 %)Chain: 1, (76 %)Chain: 1, (77 %)Chain: 1, (78 %)Chain: 1, (79 %)Chain: 1, (80 %)Chain: 1, (81 %)Chain: 1, (82 %)Chain: 1, (83 %)Chain: 1, (84 %)Chain: 1, (85 %)Chain: 1, (86 %)Chain: 1, (87 %)Chain: 1, (88 %)Chain: 1, (89 %)Chain: 1, (90 %)Chain: 1, (91 %)Chain: 1, (92 %)Chain: 1, (93 %)Chain: 1, (94 %)Chain: 1, (95 %)Chain: 1, (96 %)Chain: 1, (97 %)Chain: 1, (98 %)Chain: 1, (99 %)Chain: 1, (100 %)
#> 
#> Chain: 2, (1 %)Chain: 2, (2 %)Chain: 2, (3 %)Chain: 2, (4 %)Chain: 2, (5 %)Chain: 2, (6 %)Chain: 2, (7 %)Chain: 2, (8 %)Chain: 2, (9 %)Chain: 2, (10 %)Chain: 2, (11 %)Chain: 2, (12 %)Chain: 2, (13 %)Chain: 2, (14 %)Chain: 2, (15 %)Chain: 2, (16 %)Chain: 2, (17 %)Chain: 2, (18 %)Chain: 2, (19 %)Chain: 2, (20 %)Chain: 2, (21 %)Chain: 2, (22 %)Chain: 2, (23 %)Chain: 2, (24 %)Chain: 2, (25 %)Chain: 2, (26 %)Chain: 2, (27 %)Chain: 2, (28 %)Chain: 2, (29 %)Chain: 2, (30 %)Chain: 2, (31 %)Chain: 2, (32 %)Chain: 2, (33 %)Chain: 2, (34 %)Chain: 2, (35 %)Chain: 2, (36 %)Chain: 2, (37 %)Chain: 2, (38 %)Chain: 2, (39 %)Chain: 2, (40 %)Chain: 2, (41 %)Chain: 2, (42 %)Chain: 2, (43 %)Chain: 2, (44 %)Chain: 2, (45 %)Chain: 2, (46 %)Chain: 2, (47 %)Chain: 2, (48 %)Chain: 2, (49 %)Chain: 2, (50 %)Chain: 2, (51 %)Chain: 2, (52 %)Chain: 2, (53 %)Chain: 2, (54 %)Chain: 2, (55 %)Chain: 2, (56 %)Chain: 2, (57 %)Chain: 2, (58 %)Chain: 2, (59 %)Chain: 2, (60 %)Chain: 2, (61 %)Chain: 2, (62 %)Chain: 2, (63 %)Chain: 2, (64 %)Chain: 2, (65 %)Chain: 2, (66 %)Chain: 2, (67 %)Chain: 2, (68 %)Chain: 2, (69 %)Chain: 2, (70 %)Chain: 2, (71 %)Chain: 2, (72 %)Chain: 2, (73 %)Chain: 2, (74 %)Chain: 2, (75 %)Chain: 2, (76 %)Chain: 2, (77 %)Chain: 2, (78 %)Chain: 2, (79 %)Chain: 2, (80 %)Chain: 2, (81 %)Chain: 2, (82 %)Chain: 2, (83 %)Chain: 2, (84 %)Chain: 2, (85 %)Chain: 2, (86 %)Chain: 2, (87 %)Chain: 2, (88 %)Chain: 2, (89 %)Chain: 2, (90 %)Chain: 2, (91 %)Chain: 2, (92 %)Chain: 2, (93 %)Chain: 2, (94 %)Chain: 2, (95 %)Chain: 2, (96 %)Chain: 2, (97 %)Chain: 2, (98 %)Chain: 2, (99 %)Chain: 2, (100 %)
#> 
#> Chain: 3, (1 %)Chain: 3, (2 %)Chain: 3, (3 %)Chain: 3, (4 %)Chain: 3, (5 %)Chain: 3, (6 %)Chain: 3, (7 %)Chain: 3, (8 %)Chain: 3, (9 %)Chain: 3, (10 %)Chain: 3, (11 %)Chain: 3, (12 %)Chain: 3, (13 %)Chain: 3, (14 %)Chain: 3, (15 %)Chain: 3, (16 %)Chain: 3, (17 %)Chain: 3, (18 %)Chain: 3, (19 %)Chain: 3, (20 %)Chain: 3, (21 %)Chain: 3, (22 %)Chain: 3, (23 %)Chain: 3, (24 %)Chain: 3, (25 %)Chain: 3, (26 %)Chain: 3, (27 %)Chain: 3, (28 %)Chain: 3, (29 %)Chain: 3, (30 %)Chain: 3, (31 %)Chain: 3, (32 %)Chain: 3, (33 %)Chain: 3, (34 %)Chain: 3, (35 %)Chain: 3, (36 %)Chain: 3, (37 %)Chain: 3, (38 %)Chain: 3, (39 %)Chain: 3, (40 %)Chain: 3, (41 %)Chain: 3, (42 %)Chain: 3, (43 %)Chain: 3, (44 %)Chain: 3, (45 %)Chain: 3, (46 %)Chain: 3, (47 %)Chain: 3, (48 %)Chain: 3, (49 %)Chain: 3, (50 %)Chain: 3, (51 %)Chain: 3, (52 %)Chain: 3, (53 %)Chain: 3, (54 %)Chain: 3, (55 %)Chain: 3, (56 %)Chain: 3, (57 %)Chain: 3, (58 %)Chain: 3, (59 %)Chain: 3, (60 %)Chain: 3, (61 %)Chain: 3, (62 %)Chain: 3, (63 %)Chain: 3, (64 %)Chain: 3, (65 %)Chain: 3, (66 %)Chain: 3, (67 %)Chain: 3, (68 %)Chain: 3, (69 %)Chain: 3, (70 %)Chain: 3, (71 %)Chain: 3, (72 %)Chain: 3, (73 %)Chain: 3, (74 %)Chain: 3, (75 %)Chain: 3, (76 %)Chain: 3, (77 %)Chain: 3, (78 %)Chain: 3, (79 %)Chain: 3, (80 %)Chain: 3, (81 %)Chain: 3, (82 %)Chain: 3, (83 %)Chain: 3, (84 %)Chain: 3, (85 %)Chain: 3, (86 %)Chain: 3, (87 %)Chain: 3, (88 %)Chain: 3, (89 %)Chain: 3, (90 %)Chain: 3, (91 %)Chain: 3, (92 %)Chain: 3, (93 %)Chain: 3, (94 %)Chain: 3, (95 %)Chain: 3, (96 %)Chain: 3, (97 %)Chain: 3, (98 %)Chain: 3, (99 %)Chain: 3, (100 %)
```

We inspect again trace plots. First we inspect the log-likelihood which
is a label-invariant quantity:

``` r

plot(mcmc, "loglik")
```

![](figure-pbc/plot-mcmc-loglik-1.png)

Then we inspect the trace plot of the number of patients within each
cluster where each plot shows results for one chain:

``` r

plot(mcmc, ng_trace_chain_split = FALSE)
```

![](figure-pbc/plot-mcmc-ng-1.png)

This plot clearly indicates that the labels are switched between the
three chains. We post-process the chains to resolve this issue:

``` r

mcmc_pp <- post_processing(mcmc)
mcmc_pp
#> ###------------------------------------------###
#> ### Post-processed MCMC samples of clustGLMM ###
#> ###------------------------------------------###
#> -----------------------------------------------------------------------
#> Chain 1
#> -----------------------------------------------------------------------
#> The new number of components for this chain: $G[1] = 2.
#> We now have components: 1, 2.
#> Number of iterations with 2 components: 10000 (100.00 %)
#> Out of them, 0 (0.00 %) did not lead to a permutation when using k-means, these g-specific parameters
#> are replaced with NA.
#> Therefore, 10000 (100.00 %) iterations have been permuted and aligned. These are now eligible for the
#> analysis.
#> 
#> -----------------------------------------------------------------------
#> Chain 2
#> -----------------------------------------------------------------------
#> The new number of components for this chain: $G[2] = 2.
#> We now have components: 1, 2.
#> Number of iterations with 2 components: 10000 (100.00 %)
#> Out of them, 0 (0.00 %) did not lead to a permutation when using k-means, these g-specific parameters
#> are replaced with NA.
#> Therefore, 10000 (100.00 %) iterations have been permuted and aligned. These are now eligible for the
#> analysis.
#> 
#> -----------------------------------------------------------------------
#> Chain 3
#> -----------------------------------------------------------------------
#> The new number of components for this chain: $G[3] = 2.
#> We now have components: 1, 2.
#> Number of iterations with 2 components: 10000 (100.00 %)
#> Out of them, 0 (0.00 %) did not lead to a permutation when using k-means, these g-specific parameters
#> are replaced with NA.
#> Therefore, 10000 (100.00 %) iterations have been permuted and aligned. These are now eligible for the
#> analysis.
```

The output indicates that label switching could be successfully
resolved. However, we still need to align the meaning across chains
using the automatically determined permutations:

``` r

mcmc_pp <- permute_cluster_labels(mcmc_pp) 
```

Now we can apply some diagnostic tools for convergence provided by the
**coda** package for cluster-specific parameters:

``` r

codamcmc <- as_coda(mcmc_pp)
codamcmc_beta <- codamcmc[, grep("^beta", colnames(codamcmc[[1]])),
                          drop = FALSE]
(gel <- coda::gelman.diag(codamcmc_beta))
#> Potential scale reduction factors:
#> 
#>                          Point est. Upper C.I.
#> beta_num_lbili(1)[1]           1.04       1.14
#> beta_num_lbili(1)[2]           1.01       1.04
#> beta_num_lbili(1)[3]           1.07       1.21
#> beta_num_lbili(1)[4]           1.04       1.13
#> beta_num_lalbumin(1)[1]        1.01       1.05
#> beta_num_lalbumin(1)[2]        1.02       1.06
#> beta_num_lalbumin(1)[3]        1.02       1.05
#> beta_num_lalbumin(1)[4]        1.01       1.02
#> beta_num_lbili(2)[1]           1.10       1.31
#> beta_num_lbili(2)[2]           1.03       1.12
#> beta_num_lbili(2)[3]           1.09       1.28
#> beta_num_lbili(2)[4]           1.04       1.11
#> beta_num_lalbumin(2)[1]        1.01       1.02
#> beta_num_lalbumin(2)[2]        1.04       1.13
#> beta_num_lalbumin(2)[3]        1.01       1.02
#> beta_num_lalbumin(2)[4]        1.01       1.02
#> beta_bin_spiders(1)[1]         1.01       1.04
#> beta_bin_spiders(1)[2]         1.07       1.23
#> beta_bin_spiders(1)[3]         1.04       1.13
#> beta_bin_spiders(1)[4]         1.02       1.07
#> beta_bin_hepato(1)[1]          1.14       1.43
#> beta_bin_hepato(1)[2]          1.01       1.05
#> beta_bin_hepato(1)[3]          1.12       1.37
#> beta_bin_hepato(1)[4]          1.08       1.26
#> beta_bin_spiders(2)[1]         1.02       1.06
#> beta_bin_spiders(2)[2]         1.05       1.17
#> beta_bin_spiders(2)[3]         1.05       1.15
#> beta_bin_spiders(2)[4]         1.11       1.35
#> beta_bin_hepato(2)[1]          1.02       1.06
#> beta_bin_hepato(2)[2]          1.01       1.03
#> beta_bin_hepato(2)[3]          1.00       1.01
#> beta_bin_hepato(2)[4]          1.08       1.27
#> beta_ord_ord_edema(1)[1]       1.02       1.07
#> beta_ord_ord_edema(1)[2]       1.01       1.05
#> beta_ord_ord_edema(1)[3]       1.02       1.06
#> beta_ord_ord_edema(2)[1]       1.00       1.01
#> beta_ord_ord_edema(2)[2]       1.02       1.03
#> beta_ord_ord_edema(2)[3]       1.01       1.03
#> 
#> Multivariate psrf
#> 
#> 1.64
(gew <- coda::geweke.diag(codamcmc_beta))
#> [[1]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] 
#>                 0.163530                -0.245648                -0.482283                 1.540112 
#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] 
#>                -1.132033                 0.873291                 0.062052                 1.183076 
#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] 
#>                 0.542137                 3.986245                -0.402745                -0.119827 
#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] 
#>                 1.224402                -4.252143                -0.540508                -2.196133 
#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] 
#>                 1.025224                -2.240651                 0.736986                -1.288193 
#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] 
#>                 1.219742                 1.034909                -2.450880                 1.480080 
#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] 
#>                 0.359623                 2.169518                -0.255215                -0.586026 
#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] 
#>                 0.004332                -1.334554                 1.466664                -2.020949 
#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] 
#>                 3.068553                -1.636300                 0.204479                 4.177875 
#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] 
#>                 0.364603                 0.034468 
#> 
#> 
#> [[2]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] 
#>                 -1.34334                  5.47596                  1.07175                  0.61566 
#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] 
#>                 -0.34753                  2.83901                  1.33023                 -1.37991 
#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] 
#>                  2.31598                 -2.10785                 -3.27874                 -0.30794 
#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] 
#>                  0.53239                 -4.20706                  0.15458                 -1.16735 
#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] 
#>                 -1.22174                 -1.11884                  0.29692                  0.60607 
#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] 
#>                  0.79987                 -0.96997                 -1.22938                  0.02016 
#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] 
#>                  1.15504                  1.77195                 -0.34459                 -2.60898 
#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] 
#>                  0.77279                 -0.32086                 -1.76920                  1.27104 
#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] 
#>                  4.10665                 -1.45740                  0.80237                 -4.04463 
#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] 
#>                 -0.02372                  0.40684 
#> 
#> 
#> [[3]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] 
#>                  0.03228                 12.94265                 -0.41023                 -0.04893 
#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] 
#>                  2.57288                 -5.58431                  3.63071                 -9.95000 
#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] 
#>                  1.24688                -13.34446                 -5.01367                  7.43799 
#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] 
#>                 -3.42835                  2.16391                  1.29573                  2.99370 
#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] 
#>                 -3.88964                  7.76147                  1.43474                  1.03151 
#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] 
#>                 -1.22336                  2.80980                 -0.22340                  1.37139 
#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] 
#>                  4.02174                 -7.00703                 -5.48857                  6.14888 
#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] 
#>                  3.11113                 -2.12459                 -4.45068                  2.06046 
#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] 
#>                  4.71109                  0.84152                  7.94646                 -4.52820 
#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] 
#>                  0.51579                 -5.03529
codamcmc_ord <- codamcmc[, grep("^c_ord", colnames(codamcmc[[1]])),
                         drop = FALSE]
(gel <- coda::gelman.diag(codamcmc_ord))
#> Potential scale reduction factors:
#> 
#>                       Point est. Upper C.I.
#> c_ord_ord_edema(1)[1]       1.02       1.06
#> c_ord_ord_edema(1)[2]       1.02       1.06
#> c_ord_ord_edema(2)[1]       1.03       1.10
#> c_ord_ord_edema(2)[2]       1.03       1.11
#> 
#> Multivariate psrf
#> 
#> 1.04
(gew <- coda::geweke.diag(codamcmc_ord))
#> [[1]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>               -1.1274               -0.8579                1.6869                1.7574 
#> 
#> 
#> [[2]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>               -0.7786               -0.7309                0.6946                1.7347 
#> 
#> 
#> [[3]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>                 5.250                 4.807                -2.369                -2.134
codamcmc_sdSigma <- codamcmc[, grep("^sdSigma", colnames(codamcmc[[1]])),
                             drop = FALSE]
(gel <- coda::gelman.diag(codamcmc_ord))
#> Potential scale reduction factors:
#> 
#>                       Point est. Upper C.I.
#> c_ord_ord_edema(1)[1]       1.02       1.06
#> c_ord_ord_edema(1)[2]       1.02       1.06
#> c_ord_ord_edema(2)[1]       1.03       1.10
#> c_ord_ord_edema(2)[2]       1.03       1.11
#> 
#> Multivariate psrf
#> 
#> 1.04
(gew <- coda::geweke.diag(codamcmc_ord))
#> [[1]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>               -1.1274               -0.8579                1.6869                1.7574 
#> 
#> 
#> [[2]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>               -0.7786               -0.7309                0.6946                1.7347 
#> 
#> 
#> [[3]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>                 5.250                 4.807                -2.369                -2.134
codamcmc_corSigma <- codamcmc[, grep("^corSigma", colnames(codamcmc[[1]])),
                              drop = FALSE]
(gel <- coda::gelman.diag(codamcmc_ord))
#> Potential scale reduction factors:
#> 
#>                       Point est. Upper C.I.
#> c_ord_ord_edema(1)[1]       1.02       1.06
#> c_ord_ord_edema(1)[2]       1.02       1.06
#> c_ord_ord_edema(2)[1]       1.03       1.10
#> c_ord_ord_edema(2)[2]       1.03       1.11
#> 
#> Multivariate psrf
#> 
#> 1.04
(gew <- coda::geweke.diag(codamcmc_ord))
#> [[1]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>               -1.1274               -0.8579                1.6869                1.7574 
#> 
#> 
#> [[2]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>               -0.7786               -0.7309                0.6946                1.7347 
#> 
#> 
#> [[3]]
#> 
#> Fraction in 1st window = 0.1
#> Fraction in 2nd window = 0.5 
#> 
#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] 
#>                 5.250                 4.807                -2.369                -2.134
```

We also inspect some trace plots:

``` r

plot(mcmc_pp, ng_trace_chain_split = FALSE)
```

![](figure-pbc/plot-mcmc_pp-traceplots-1.png)

``` r

plot(mcmc_pp, "prec_num")
```

![](figure-pbc/plot-mcmc_pp-traceplots-2.png)

``` r

plot(mcmc_pp, "beta_ord")
```

![](figure-pbc/plot-mcmc_pp-traceplots-3.png)

``` r

plot(mcmc_pp, "c_ord")
```

![](figure-pbc/plot-mcmc_pp-traceplots-4.png)

``` r

plot(mcmc_pp, "w")
```

![](figure-pbc/plot-mcmc_pp-traceplots-5.png)

Further possible diagnostic checks could also inspect the
auto-correlation in the MCMC draws of a parameter:

``` r

plot(mcmc_pp, "beta_ord", which = "ACF", thin = 1)
```

![](figure-pbc/plot-mcmc_pp-ACF-1.png)

``` r

plot(mcmc_pp, "beta_ord", which = "ACF", thin = 10)
```

![](figure-pbc/plot-mcmc_pp-ACF-2.png)

We also summarize the cluster-specific distribution of a parameter in a
chain-specific kernel density plot:

``` r

ch <- 1
plot(mcmc_pp, "beta_bin", "clusters_kerneldensity", chain = ch)
```

![](figure-pbc/plot-mcmc_pp-clusters-kde-1.png)![](figure-pbc/plot-mcmc_pp-clusters-kde-2.png)

In addition to using the visual tools, we can also inspect the fitted
model through its `summary` method which in particular provides a
summary of the MCMC draws:

``` r

mcmc_pp_summary <- summary(mcmc_pp, thin = 5)
print(mcmc_pp_summary, which = "latent_param", pattern = "^naY")
#> -----------------------------------------------------------------------
#> Chain 1
#> -----------------------------------------------------------------------
#> 
#> Summary of the parameter estimates
#> -----------------------------------------------------------------------
#> Latent variables:
#>                Observation 2.5% 25% 50%   Mean 75% 97.5%
#> naY_spiders[1]  52, id=113    0   1   1 0.9235   1     1
#> naY_spiders[2] 188, id=152    0   0   0 0.1745   0     1
#> naY_spiders[3] 399, id=215    0   0   1 0.5685   1     1
#> naY_spiders[4] 683, id=311    0   0   0 0.0855   0     1
#> naY_spiders[5]  771, id=53    0   0   1 0.5810   1     1
#> naY_hepato[1]   52, id=113    0   1   1 0.8895   1     1
#> naY_hepato[2]  188, id=152    0   1   1 0.8715   1     1
#> naY_hepato[3]  399, id=215    0   1   1 0.8685   1     1
#> naY_hepato[4]  641, id=298    0   1   1 0.8405   1     1
#> naY_hepato[5]  683, id=311    0   0   0 0.1950   0     1
#> naY_hepato[6]   771, id=53    0   1   1 0.9685   1     1
print(mcmc_pp_summary, which = "clust_param", chain = 1:nchains)
#> -----------------------------------------------------------------------
#> Chain 1
#> -----------------------------------------------------------------------
#> 
#> Summary of the parameter estimates
#> -----------------------------------------------------------------------
#> Clustering-related parameters:
#>         2.5%    25%    50%   Mean    75%  97.5%
#> Gplus 2.0000 2.0000 2.0000 2.0000 2.0000 2.0000
#> e0    1.2969 2.7635 3.8002 4.1641 5.2791 8.5209
#> w(1)  0.2727 0.3232 0.3537 0.3582 0.3877 0.4602
#> w(2)  0.5398 0.6123 0.6463 0.6418 0.6768 0.7273
#> 
#> -----------------------------------------------------------------------
#> Chain 2
#> -----------------------------------------------------------------------
#> 
#> Summary of the parameter estimates
#> -----------------------------------------------------------------------
#> Clustering-related parameters:
#>         2.5%    25%    50%   Mean    75%  97.5%
#> Gplus 2.0000 2.0000 2.0000 2.0000 2.0000 2.0000
#> e0    1.3441 2.7473 3.9887 4.2791 5.4284 9.4138
#> w(1)  0.2913 0.3413 0.3691 0.3676 0.3945 0.4416
#> w(2)  0.5584 0.6055 0.6309 0.6324 0.6587 0.7087
#> 
#> -----------------------------------------------------------------------
#> Chain 3
#> -----------------------------------------------------------------------
#> 
#> Summary of the parameter estimates
#> -----------------------------------------------------------------------
#> Clustering-related parameters:
#>         2.5%    25%    50%   Mean    75%  97.5%
#> Gplus 2.0000 2.0000 2.0000 2.0000 2.0000 2.0000
#> e0    1.4303 2.8632 3.9988 4.3453 5.4676 9.1744
#> w(1)  0.3357 0.3783 0.4009 0.4012 0.4245 0.4672
#> w(2)  0.5328 0.5755 0.5991 0.5988 0.6217 0.6643
print(mcmc_pp_summary, which = "group_param",
      pattern = "beta_num_.*2]$", chains = 1:nchains)
#> -----------------------------------------------------------------------
#> Chain 1
#> -----------------------------------------------------------------------
#> 
#> Summary of the parameter estimates
#> -----------------------------------------------------------------------
#> Parameters specific for cluster g=1:
#>                         Effect     2.5%      25%      50%    Mean     75%     97.5%
#> beta_num_lbili(1)[2]      time  0.11107  0.16576  0.19400  0.1944  0.2231  0.277195
#> beta_num_lalbumin(1)[2]   time -0.04655 -0.03369 -0.02682 -0.0268 -0.0198 -0.006357
#> 
#> Parameters specific for cluster g=2:
#>                         Effect      2.5%      25%      50%     Mean      75%     97.5%
#> beta_num_lbili(2)[2]      time  0.006823  0.03086  0.04310  0.04291  0.05487  0.077270
#> beta_num_lalbumin(2)[2]   time -0.024782 -0.01962 -0.01681 -0.01671 -0.01389 -0.008134
#> 
#> -----------------------------------------------------------------------
#> Chain 2
#> -----------------------------------------------------------------------
#> 
#> Summary of the parameter estimates
#> -----------------------------------------------------------------------
#> Parameters specific for cluster g=1:
#>                         Effect     2.5%      25%      50%     Mean      75%    97.5%
#> beta_num_lbili(1)[2]      time  0.11579  0.16479  0.19247  0.19297  0.21940  0.27144
#> beta_num_lalbumin(1)[2]   time -0.04819 -0.03606 -0.02946 -0.02943 -0.02309 -0.01005
#> 
#> Parameters specific for cluster g=2:
#>                         Effect     2.5%      25%      50%     Mean      75%     97.5%
#> beta_num_lbili(2)[2]      time  0.01264  0.03160  0.04237  0.04207  0.05238  0.070659
#> beta_num_lalbumin(2)[2]   time -0.02362 -0.01789 -0.01481 -0.01485 -0.01177 -0.006601
#> 
#> -----------------------------------------------------------------------
#> Chain 3
#> -----------------------------------------------------------------------
#> 
#> Summary of the parameter estimates
#> -----------------------------------------------------------------------
#> Parameters specific for cluster g=1:
#>                         Effect     2.5%      25%      50%     Mean     75%     97.5%
#> beta_num_lbili(1)[2]      time  0.12111  0.17106  0.19785  0.19813  0.2253  0.278712
#> beta_num_lalbumin(1)[2]   time -0.04528 -0.03339 -0.02656 -0.02695 -0.0204 -0.009198
#> 
#> Parameters specific for cluster g=2:
#>                         Effect      2.5%      25%      50%     Mean      75%    97.5%
#> beta_num_lbili(2)[2]      time -0.003911  0.01778  0.02973  0.02893  0.04022  0.05953
#> beta_num_lalbumin(2)[2]   time -0.024347 -0.01891 -0.01606 -0.01598 -0.01302 -0.00703
```

We classify subjects based on chain `ch =` 1 of the fitted model:

``` r

data[, "Uclustering"] <- mcmc_pp$clustering[as.character(data$id), ch]
```

We visualize the data and include the classification information:

``` r

layout(matrix(c(1, 1, 1, 2, 2, 2, 
                3, 3, 4, 4, 5, 5), nrow = 2, byrow = TRUE))
par(mar = c(4, 4, 1, 0.5))
plot_num_vs_x_grouped(data, y = "lbili", x = "time",
                      group = "Uclustering", id = "id")
plot_num_vs_x_grouped(data, y = "lalbumin", x = "time",
                      group = "Uclustering", id = "id")
plot_cat_vs_x_grouped(data, y = "spiders", x = "time",
                      group = "Uclustering", main = "spiders")
plot_cat_vs_x_grouped(data, y = "hepato", x = "time",
                      group = "Uclustering", main = "hepato")
plot_cat_vs_x_grouped(data, y = "ord_edema", x = "time",
                      group = "Uclustering", main = "ord_edema")
```

![](figure-pbc/plot-pbc-vs-time-clustered-1.png)

Finally, we evaluate how the survival curves (beyond 910 days) differ
between the two groups based on the subject classifications:

``` r

clustering <- data[!duplicated(data$id),]
clustering_counts <- table(clustering$Uclustering)
clustering_counts
#> 
#>   1   2 
#>  87 173
prop.table(clustering_counts)
#> 
#>      1      2 
#> 0.3346 0.6654

fit <- survfit(Surv((fu.days - 910) / 365.24, status == 2) ~ Uclustering,
               data = clustering)
plot(fit, col = rainbow_hcl(2, c = 80, l = 70, alpha = 0.7),
     xlab = "Follow-up period after day 910 [years]",
     ylab = "Survival probability")
```

![](figure-pbc/sruvival-beyond-910-1.png)

## References

Komárek, Arnošt, and Lenka Komárková. 2014. “Capabilities of R Package
mixAK for Clustering Based on Multivariate Continuous and Discrete
Longitudinal Data.” *Journal of Statistical Software* 59 (12): 1–38.
<https://doi.org/10.18637/jss.v059.i12>.

Vávra, Jan, Arnošt Komárek, Bettina Grün, and Gertraud Malsiner-Walli.
2024. “Clusterwise Multivariate Regression of Mixed-Type Panel Data.”
*Statistics and Computing* 34 (46): 1–20.
<https://doi.org/10.1007/s11222-023-10304-5>.
