# PBC analysis using clustGLMM

In this vignette we analyze the PBC data using package **clustGLMM**
assuming that the number of clusters is known. This dataset has been
analyzed in Komárek and Komárková (2014) and Vávra et al. (2024) using
mixtures of GLMMs and both indicated the presence of two clusters. We
thus fit two groups specifying the mixture model fitted also in Vávra et
al. (2024).

The list of packages required for this analysis is:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`"survival"`](https://github.com/therneau/survival)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`"mixAK"`](https://msekce.karlin.mff.cuni.cz/~komarek/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`"clustGLMM"`](https://vavrajan.github.io/clustGLMM/)`)`

### PBC910

The sequential PBC data can be found as `pbcseq` in package
**survival**. We restrict the analysis to patients who survived the
first 910 days (2.5 years). This subset was also considered in Komárek
and Komárková (2014) and is contained in the dataset `PBC910` in package
**mixAK**. Because we need more columns than `PBC910` provides we create
our data from object `pbcseq` but retain only the patients included in
`PBC910`.

\
[`data`](https://rdrr.io/r/utils/data.html)`(``"PBC910"``, package ``=`` ``"mixAK"``)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"pbc"``, package ``=`` ``"survival"``)`\
`data`` ``<-`` `[`merge`](https://rdrr.io/r/base/merge.html)`(``PBC910``, ``pbcseq``, by ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"id"``, ``"day"``, ``"platelet"``, ``"spiders"``)``)`

We thus have the following number of observations and variables as well
as subjects:

\
[`dim`](https://rdrr.io/r/base/dim.html)`(``data``)`\
`#> [1] 918  24`\
`(``n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(`[`unique`](https://rdrr.io/r/base/unique.html)`(``data``$``id``)``)``)``      `\
`#> [1] 260`

We prepare the outcomes for analysis by transforming some of the
variables:

\
`data``$``ord_edema`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``data``$``edema``, ordered ``=`` ``TRUE``)`\
`data``$``lalbumin`` ``<-`` `[`log`](https://rdrr.io/r/base/Log.html)`(``data``$``albumin``)`\
`data``$``time`` ``<-`` ``data``$``day`` ``/`` ``365.24`\
`data``$``age`` ``<-`` ``data``$``age`` ``/`` ``10`

The analysis in Vávra et al. (2024) used the following outcome
variables:

- numeric serum bilirubin and albumin (both on log-scales),

- binary indicators of blood vessel malformations in the skin
  (`spiders`) and presence of hepatomegaly or enlarged liver (`hepato`),

- ordinal `edema` (0 = no edema, 0.5 = untreated or succesfully treated,
  1 = edema despite diuretic therapy).

We create the `family` argument to declare the type of the considered
outcomes for analysis with `clustGLMM`:

\
`family`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``lbili ``=`` ``"num"``, lalbumin ``=`` ``"num"``, `\
`            spiders ``=`` ``"bin"``, hepato ``=`` ``"bin"``,`\
`            ord_edema ``=`` ``"ord"``)`

We specify the same formulas for analysis for all outcomes. The fixed
effects part is an additive model with linear effect of `time` and `age`
adjusted for different `sex`. All these effects are assumed to be
group-specific. Finally, outcomes are joined via random intercepts.

\
`formula`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``)`\
`for`` ``(``y`` ``in`` `[`names`](https://rdrr.io/r/base/names.html)`(``family``)``)`` ``{`\
`  ``formula``[[``y``]``]`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``fixed ``=`` ``~`` ``1``,`\
`                       group ``=`` ``~`` ``time`` ``+`` ``age`` ``+`` ``sex``,`\
`                       random ``=`` ``~`` ``1``)`\
`}`

Below we show the summary of the variables considered within this
analysis:

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"time"``, ``"age"``, ``"sex"``, `[`names`](https://rdrr.io/r/base/names.html)`(``family``)``)``]``)`\
`#>       time            age       sex         lbili           lalbumin        spiders     `\
`#>  Min.   :0.000   Min.   :2.63   m: 97   Min.   :-2.303   Min.   :0.482   Min.   :0.000  `\
`#>  1st Qu.:0.000   1st Qu.:4.14   f:821   1st Qu.:-0.357   1st Qu.:1.191   1st Qu.:0.000  `\
`#>  Median :0.587   Median :4.88           Median : 0.182   Median :1.270   Median :0.000  `\
`#>  Mean   :0.842   Mean   :4.90           Mean   : 0.387   Mean   :1.257   Mean   :0.269  `\
`#>  3rd Qu.:1.161   3rd Qu.:5.61           3rd Qu.: 0.993   3rd Qu.:1.343   3rd Qu.:1.000  `\
`#>  Max.   :2.481   Max.   :7.84           Max.   : 3.466   Max.   :2.081   Max.   :1.000  `\
`#>                                                                          NAs    :5      `\
`#>      hepato      ord_edema`\
`#>  Min.   :0.000   0  :749  `\
`#>  1st Qu.:0.000   0.5:146  `\
`#>  Median :0.000   1  : 23  `\
`#>  Mean   :0.454            `\
`#>  3rd Qu.:1.000            `\
`#>  Max.   :1.000            `\
`#>  NAs    :6`

We see that some of the outcome values are missing. However, for
`clustGLMM` there is no need to omit these rows from the analysis as
long as the missing values are only among the modelled outcomes.

Before analysis, we examine how the outcomes evolve in time:

\
[`layout`](https://rdrr.io/r/graphics/layout.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``, ``2``, ``2``, ``2``, `\
`                ``3``, ``3``, ``4``, ``4``, ``5``, ``5``)``, nrow ``=`` ``2``, byrow ``=`` ``TRUE``)``)`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``0.5``)``)`\
[`plot_num_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"lbili"``, x ``=`` ``"time"``, id ``=`` ``"id"``)`\
[`plot_num_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"lalbumin"``, x ``=`` ``"time"``, id ``=`` ``"id"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"spiders"``, x ``=`` ``"time"``, main ``=`` ``"spiders"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"hepato"``, x ``=`` ``"time"``, main ``=`` ``"hepato"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"ord_edema"``, x ``=`` ``"time"``, main ``=`` ``"ord_edema"``)`

![](figure-pbc/plot-pbc-vs-time-1.png)

### Sampling MCMC using `clustGLMM`

Some of the key inputs for `clustGLMM` are already prepared (`family`,
`formula`), but there are still some key settings to be specified. Other
parameters than the regression coefficient parameters of the model may
also be set to be group-specific. The default setting is provided by

\
`(``varying`` ``<-`` `[`default_varying`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``)``)`\
`#> prec_num    c_ord InvSigma     InvQ      naY `\
`#>     TRUE     TRUE    FALSE    FALSE    FALSE`

Only the precision of the errors of numeric outcomes and ordered
intercepts are considered group-specific parameters by default. We set
the precision matrix (`InvSigma`) of the vector of random intercepts to
be group-specific as well, but keep its Wishart prior scale matrix
`InvQ` common to all groups. Missing outcome values will be always
predicted for the current cluster the individual is assigned to.

\
`varying``[``"InvSigma"``]`` ``<-`` ``TRUE`

Next, we specify which parameters are returned. We make just one change
compared to the default setting and that is to save the predicted
missing values.

\
`save`` ``<-`` `[`default_save`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``)`\
`save``[``"naY"``]`` ``<-`` ``TRUE`

For `tuning` we will use the default settings using `experience = TRUE`
and for `param` the default setting when the number of clusters is
assumed known and thus no sparsity inducing priors are required for the
weights. We only change the rate parameter of the precision for the
noise term in the linear regression:

\
`tuning`` ``<-`` `[`default_tuning`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``experience ``=`` ``TRUE``)`\
`param`` ``<-`` `[`default_param`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``sparse ``=`` ``FALSE``)`\
`param``[[``"prec_num_rte"``]``]`` ``<-`` ``1`

We specify the extraction of two clusters. We also apply standardization
of covariates and outcomes to ensure that priors are non-informative. We
run three randomly initialized chains for initial 1000 iterations.

\
`G`` ``<-`` ``2`\
`nchains`` ``<-`` ``3`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``12345678``)`\
`mcmc_burnin`` ``<-`` `[`clustGLMM`](https://vavrajan.github.io/clustGLMM/reference/clustGLMM.md)`(``formula ``=`` ``formula``, id ``=`` ``"id"``, family ``=`` ``family``,`\
`                         data ``=`` ``data``, G ``=`` ``G``, nchains ``=`` ``nchains``, iter ``=`` ``1000``, `\
`                         varying ``=`` ``varying``, save ``=`` ``save``, tuning ``=`` ``tuning``,`\
`                         param ``=`` ``param``, standardize ``=`` ``TRUE``)`\
`#> `\
`#> Chain: 1, (1 %)Chain: 1, (2 %)Chain: 1, (3 %)Chain: 1, (4 %)Chain: 1, (5 %)Chain: 1, (6 %)Chain: 1, (7 %)Chain: 1, (8 %)Chain: 1, (9 %)Chain: 1, (10 %)Chain: 1, (11 %)Chain: 1, (12 %)Chain: 1, (13 %)Chain: 1, (14 %)Chain: 1, (15 %)Chain: 1, (16 %)Chain: 1, (17 %)Chain: 1, (18 %)Chain: 1, (19 %)Chain: 1, (20 %)Chain: 1, (21 %)Chain: 1, (22 %)Chain: 1, (23 %)Chain: 1, (24 %)Chain: 1, (25 %)Chain: 1, (26 %)Chain: 1, (27 %)Chain: 1, (28 %)Chain: 1, (29 %)Chain: 1, (30 %)Chain: 1, (31 %)Chain: 1, (32 %)Chain: 1, (33 %)Chain: 1, (34 %)Chain: 1, (35 %)Chain: 1, (36 %)Chain: 1, (37 %)Chain: 1, (38 %)Chain: 1, (39 %)Chain: 1, (40 %)Chain: 1, (41 %)Chain: 1, (42 %)Chain: 1, (43 %)Chain: 1, (44 %)Chain: 1, (45 %)Chain: 1, (46 %)Chain: 1, (47 %)Chain: 1, (48 %)Chain: 1, (49 %)Chain: 1, (50 %)Chain: 1, (51 %)Chain: 1, (52 %)Chain: 1, (53 %)Chain: 1, (54 %)Chain: 1, (55 %)Chain: 1, (56 %)Chain: 1, (57 %)Chain: 1, (58 %)Chain: 1, (59 %)Chain: 1, (60 %)Chain: 1, (61 %)Chain: 1, (62 %)Chain: 1, (63 %)Chain: 1, (64 %)Chain: 1, (65 %)Chain: 1, (66 %)Chain: 1, (67 %)Chain: 1, (68 %)Chain: 1, (69 %)Chain: 1, (70 %)Chain: 1, (71 %)Chain: 1, (72 %)Chain: 1, (73 %)Chain: 1, (74 %)Chain: 1, (75 %)Chain: 1, (76 %)Chain: 1, (77 %)Chain: 1, (78 %)Chain: 1, (79 %)Chain: 1, (80 %)Chain: 1, (81 %)Chain: 1, (82 %)Chain: 1, (83 %)Chain: 1, (84 %)Chain: 1, (85 %)Chain: 1, (86 %)Chain: 1, (87 %)Chain: 1, (88 %)Chain: 1, (89 %)Chain: 1, (90 %)Chain: 1, (91 %)Chain: 1, (92 %)Chain: 1, (93 %)Chain: 1, (94 %)Chain: 1, (95 %)Chain: 1, (96 %)Chain: 1, (97 %)Chain: 1, (98 %)Chain: 1, (99 %)Chain: 1, (100 %)`\
`#> `\
`#> Chain: 2, (1 %)Chain: 2, (2 %)Chain: 2, (3 %)Chain: 2, (4 %)Chain: 2, (5 %)Chain: 2, (6 %)Chain: 2, (7 %)Chain: 2, (8 %)Chain: 2, (9 %)Chain: 2, (10 %)Chain: 2, (11 %)Chain: 2, (12 %)Chain: 2, (13 %)Chain: 2, (14 %)Chain: 2, (15 %)Chain: 2, (16 %)Chain: 2, (17 %)Chain: 2, (18 %)Chain: 2, (19 %)Chain: 2, (20 %)Chain: 2, (21 %)Chain: 2, (22 %)Chain: 2, (23 %)Chain: 2, (24 %)Chain: 2, (25 %)Chain: 2, (26 %)Chain: 2, (27 %)Chain: 2, (28 %)Chain: 2, (29 %)Chain: 2, (30 %)Chain: 2, (31 %)Chain: 2, (32 %)Chain: 2, (33 %)Chain: 2, (34 %)Chain: 2, (35 %)Chain: 2, (36 %)Chain: 2, (37 %)Chain: 2, (38 %)Chain: 2, (39 %)Chain: 2, (40 %)Chain: 2, (41 %)Chain: 2, (42 %)Chain: 2, (43 %)Chain: 2, (44 %)Chain: 2, (45 %)Chain: 2, (46 %)Chain: 2, (47 %)Chain: 2, (48 %)Chain: 2, (49 %)Chain: 2, (50 %)Chain: 2, (51 %)Chain: 2, (52 %)Chain: 2, (53 %)Chain: 2, (54 %)Chain: 2, (55 %)Chain: 2, (56 %)Chain: 2, (57 %)Chain: 2, (58 %)Chain: 2, (59 %)Chain: 2, (60 %)Chain: 2, (61 %)Chain: 2, (62 %)Chain: 2, (63 %)Chain: 2, (64 %)Chain: 2, (65 %)Chain: 2, (66 %)Chain: 2, (67 %)Chain: 2, (68 %)Chain: 2, (69 %)Chain: 2, (70 %)Chain: 2, (71 %)Chain: 2, (72 %)Chain: 2, (73 %)Chain: 2, (74 %)Chain: 2, (75 %)Chain: 2, (76 %)Chain: 2, (77 %)Chain: 2, (78 %)Chain: 2, (79 %)Chain: 2, (80 %)Chain: 2, (81 %)Chain: 2, (82 %)Chain: 2, (83 %)Chain: 2, (84 %)Chain: 2, (85 %)Chain: 2, (86 %)Chain: 2, (87 %)Chain: 2, (88 %)Chain: 2, (89 %)Chain: 2, (90 %)Chain: 2, (91 %)Chain: 2, (92 %)Chain: 2, (93 %)Chain: 2, (94 %)Chain: 2, (95 %)Chain: 2, (96 %)Chain: 2, (97 %)Chain: 2, (98 %)Chain: 2, (99 %)Chain: 2, (100 %)`\
`#> `\
`#> Chain: 3, (1 %)Chain: 3, (2 %)Chain: 3, (3 %)Chain: 3, (4 %)Chain: 3, (5 %)Chain: 3, (6 %)Chain: 3, (7 %)Chain: 3, (8 %)Chain: 3, (9 %)Chain: 3, (10 %)Chain: 3, (11 %)Chain: 3, (12 %)Chain: 3, (13 %)Chain: 3, (14 %)Chain: 3, (15 %)Chain: 3, (16 %)Chain: 3, (17 %)Chain: 3, (18 %)Chain: 3, (19 %)Chain: 3, (20 %)Chain: 3, (21 %)Chain: 3, (22 %)Chain: 3, (23 %)Chain: 3, (24 %)Chain: 3, (25 %)Chain: 3, (26 %)Chain: 3, (27 %)Chain: 3, (28 %)Chain: 3, (29 %)Chain: 3, (30 %)Chain: 3, (31 %)Chain: 3, (32 %)Chain: 3, (33 %)Chain: 3, (34 %)Chain: 3, (35 %)Chain: 3, (36 %)Chain: 3, (37 %)Chain: 3, (38 %)Chain: 3, (39 %)Chain: 3, (40 %)Chain: 3, (41 %)Chain: 3, (42 %)Chain: 3, (43 %)Chain: 3, (44 %)Chain: 3, (45 %)Chain: 3, (46 %)Chain: 3, (47 %)Chain: 3, (48 %)Chain: 3, (49 %)Chain: 3, (50 %)Chain: 3, (51 %)Chain: 3, (52 %)Chain: 3, (53 %)Chain: 3, (54 %)Chain: 3, (55 %)Chain: 3, (56 %)Chain: 3, (57 %)Chain: 3, (58 %)Chain: 3, (59 %)Chain: 3, (60 %)Chain: 3, (61 %)Chain: 3, (62 %)Chain: 3, (63 %)Chain: 3, (64 %)Chain: 3, (65 %)Chain: 3, (66 %)Chain: 3, (67 %)Chain: 3, (68 %)Chain: 3, (69 %)Chain: 3, (70 %)Chain: 3, (71 %)Chain: 3, (72 %)Chain: 3, (73 %)Chain: 3, (74 %)Chain: 3, (75 %)Chain: 3, (76 %)Chain: 3, (77 %)Chain: 3, (78 %)Chain: 3, (79 %)Chain: 3, (80 %)Chain: 3, (81 %)Chain: 3, (82 %)Chain: 3, (83 %)Chain: 3, (84 %)Chain: 3, (85 %)Chain: 3, (86 %)Chain: 3, (87 %)Chain: 3, (88 %)Chain: 3, (89 %)Chain: 3, (90 %)Chain: 3, (91 %)Chain: 3, (92 %)Chain: 3, (93 %)Chain: 3, (94 %)Chain: 3, (95 %)Chain: 3, (96 %)Chain: 3, (97 %)Chain: 3, (98 %)Chain: 3, (99 %)Chain: 3, (100 %)`

The default `plot` output informs us about the evolution of number of
patients within each cluster separately for the three chains:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_burnin``)`

![](figure-pbc/plot-mcmc-burnin-1.png)

We also explore the log-likelihood values:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_burnin``, ``"loglik"``)`

![](figure-pbc/plot-mcmc-burnin-loglik-1.png)

Next, we explore the acceptance rates:

\
[`print`](https://rdrr.io/r/base/print.html)`(`[`summary`](https://rdrr.io/r/base/summary.html)`(``mcmc_burnin``)``, which ``=`` ``"accept"``)`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Proposal acceptance rates grouped and summarized by parameters`\
`#> -----------------------------------------------------------------------`\
`#>                    Min % Mean % Max %`\
`#> e0                 70.51  70.51 70.51`\
`#> beta_bin_spiders   37.44  37.64 37.83`\
`#> beta_bin_hepato    37.47  37.84 38.21`\
`#> beta_ord_ord_edema 68.65  69.38 70.11`\
`#> a_ord_ord_edema    75.96  76.34 76.72`\
`#> b                  57.96  59.76 62.82`

We decide to adjust the proposal distributions:

\
`tuning`` ``<-`` `[`default_tuning`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``const_proposal_e0 ``=`` ``4``, `\
`                         const_proposal_beta_bin ``=`` ``1.2``, `\
`                         const_proposal_beta_ord ``=`` ``1.5``, `\
`                         const_proposal_a_ord ``=`` ``2.5``,`\
`                         const_proposal_b ``=`` ``1.2``, `\
`                         df_proposal_b ``=`` ``20``)`

We continue to sample from the initial values set to `mcmc_burnin$last`
and sample $`2\,000`$ iterations using the new tuning setting.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``12345678``)`\
`mcmc_burnin2`` ``<-`` `[`clustGLMM`](https://vavrajan.github.io/clustGLMM/reference/clustGLMM.md)`(``formula ``=`` ``formula``, id ``=`` ``"id"``, family ``=`` ``family``,`\
`                          data ``=`` ``data``, G ``=`` ``G``, nchains ``=`` ``nchains``, iter ``=`` ``2000``, `\
`                          inits ``=`` ``mcmc_burnin``$``last``, varying ``=`` ``varying``,`\
`                          save ``=`` ``save``, tuning ``=`` ``tuning``, param ``=`` ``param``,`\
`                          standardize ``=`` ``TRUE``)`\
`#> `\
`#> Chain: 1, (1 %)Chain: 1, (2 %)Chain: 1, (3 %)Chain: 1, (4 %)Chain: 1, (5 %)Chain: 1, (6 %)Chain: 1, (7 %)Chain: 1, (8 %)Chain: 1, (9 %)Chain: 1, (10 %)Chain: 1, (11 %)Chain: 1, (12 %)Chain: 1, (13 %)Chain: 1, (14 %)Chain: 1, (15 %)Chain: 1, (16 %)Chain: 1, (17 %)Chain: 1, (18 %)Chain: 1, (19 %)Chain: 1, (20 %)Chain: 1, (21 %)Chain: 1, (22 %)Chain: 1, (23 %)Chain: 1, (24 %)Chain: 1, (25 %)Chain: 1, (26 %)Chain: 1, (27 %)Chain: 1, (28 %)Chain: 1, (29 %)Chain: 1, (30 %)Chain: 1, (31 %)Chain: 1, (32 %)Chain: 1, (33 %)Chain: 1, (34 %)Chain: 1, (35 %)Chain: 1, (36 %)Chain: 1, (37 %)Chain: 1, (38 %)Chain: 1, (39 %)Chain: 1, (40 %)Chain: 1, (41 %)Chain: 1, (42 %)Chain: 1, (43 %)Chain: 1, (44 %)Chain: 1, (45 %)Chain: 1, (46 %)Chain: 1, (47 %)Chain: 1, (48 %)Chain: 1, (49 %)Chain: 1, (50 %)Chain: 1, (51 %)Chain: 1, (52 %)Chain: 1, (53 %)Chain: 1, (54 %)Chain: 1, (55 %)Chain: 1, (56 %)Chain: 1, (57 %)Chain: 1, (58 %)Chain: 1, (59 %)Chain: 1, (60 %)Chain: 1, (61 %)Chain: 1, (62 %)Chain: 1, (63 %)Chain: 1, (64 %)Chain: 1, (65 %)Chain: 1, (66 %)Chain: 1, (67 %)Chain: 1, (68 %)Chain: 1, (69 %)Chain: 1, (70 %)Chain: 1, (71 %)Chain: 1, (72 %)Chain: 1, (73 %)Chain: 1, (74 %)Chain: 1, (75 %)Chain: 1, (76 %)Chain: 1, (77 %)Chain: 1, (78 %)Chain: 1, (79 %)Chain: 1, (80 %)Chain: 1, (81 %)Chain: 1, (82 %)Chain: 1, (83 %)Chain: 1, (84 %)Chain: 1, (85 %)Chain: 1, (86 %)Chain: 1, (87 %)Chain: 1, (88 %)Chain: 1, (89 %)Chain: 1, (90 %)Chain: 1, (91 %)Chain: 1, (92 %)Chain: 1, (93 %)Chain: 1, (94 %)Chain: 1, (95 %)Chain: 1, (96 %)Chain: 1, (97 %)Chain: 1, (98 %)Chain: 1, (99 %)Chain: 1, (100 %)`\
`#> `\
`#> Chain: 2, (1 %)Chain: 2, (2 %)Chain: 2, (3 %)Chain: 2, (4 %)Chain: 2, (5 %)Chain: 2, (6 %)Chain: 2, (7 %)Chain: 2, (8 %)Chain: 2, (9 %)Chain: 2, (10 %)Chain: 2, (11 %)Chain: 2, (12 %)Chain: 2, (13 %)Chain: 2, (14 %)Chain: 2, (15 %)Chain: 2, (16 %)Chain: 2, (17 %)Chain: 2, (18 %)Chain: 2, (19 %)Chain: 2, (20 %)Chain: 2, (21 %)Chain: 2, (22 %)Chain: 2, (23 %)Chain: 2, (24 %)Chain: 2, (25 %)Chain: 2, (26 %)Chain: 2, (27 %)Chain: 2, (28 %)Chain: 2, (29 %)Chain: 2, (30 %)Chain: 2, (31 %)Chain: 2, (32 %)Chain: 2, (33 %)Chain: 2, (34 %)Chain: 2, (35 %)Chain: 2, (36 %)Chain: 2, (37 %)Chain: 2, (38 %)Chain: 2, (39 %)Chain: 2, (40 %)Chain: 2, (41 %)Chain: 2, (42 %)Chain: 2, (43 %)Chain: 2, (44 %)Chain: 2, (45 %)Chain: 2, (46 %)Chain: 2, (47 %)Chain: 2, (48 %)Chain: 2, (49 %)Chain: 2, (50 %)Chain: 2, (51 %)Chain: 2, (52 %)Chain: 2, (53 %)Chain: 2, (54 %)Chain: 2, (55 %)Chain: 2, (56 %)Chain: 2, (57 %)Chain: 2, (58 %)Chain: 2, (59 %)Chain: 2, (60 %)Chain: 2, (61 %)Chain: 2, (62 %)Chain: 2, (63 %)Chain: 2, (64 %)Chain: 2, (65 %)Chain: 2, (66 %)Chain: 2, (67 %)Chain: 2, (68 %)Chain: 2, (69 %)Chain: 2, (70 %)Chain: 2, (71 %)Chain: 2, (72 %)Chain: 2, (73 %)Chain: 2, (74 %)Chain: 2, (75 %)Chain: 2, (76 %)Chain: 2, (77 %)Chain: 2, (78 %)Chain: 2, (79 %)Chain: 2, (80 %)Chain: 2, (81 %)Chain: 2, (82 %)Chain: 2, (83 %)Chain: 2, (84 %)Chain: 2, (85 %)Chain: 2, (86 %)Chain: 2, (87 %)Chain: 2, (88 %)Chain: 2, (89 %)Chain: 2, (90 %)Chain: 2, (91 %)Chain: 2, (92 %)Chain: 2, (93 %)Chain: 2, (94 %)Chain: 2, (95 %)Chain: 2, (96 %)Chain: 2, (97 %)Chain: 2, (98 %)Chain: 2, (99 %)Chain: 2, (100 %)`\
`#> `\
`#> Chain: 3, (1 %)Chain: 3, (2 %)Chain: 3, (3 %)Chain: 3, (4 %)Chain: 3, (5 %)Chain: 3, (6 %)Chain: 3, (7 %)Chain: 3, (8 %)Chain: 3, (9 %)Chain: 3, (10 %)Chain: 3, (11 %)Chain: 3, (12 %)Chain: 3, (13 %)Chain: 3, (14 %)Chain: 3, (15 %)Chain: 3, (16 %)Chain: 3, (17 %)Chain: 3, (18 %)Chain: 3, (19 %)Chain: 3, (20 %)Chain: 3, (21 %)Chain: 3, (22 %)Chain: 3, (23 %)Chain: 3, (24 %)Chain: 3, (25 %)Chain: 3, (26 %)Chain: 3, (27 %)Chain: 3, (28 %)Chain: 3, (29 %)Chain: 3, (30 %)Chain: 3, (31 %)Chain: 3, (32 %)Chain: 3, (33 %)Chain: 3, (34 %)Chain: 3, (35 %)Chain: 3, (36 %)Chain: 3, (37 %)Chain: 3, (38 %)Chain: 3, (39 %)Chain: 3, (40 %)Chain: 3, (41 %)Chain: 3, (42 %)Chain: 3, (43 %)Chain: 3, (44 %)Chain: 3, (45 %)Chain: 3, (46 %)Chain: 3, (47 %)Chain: 3, (48 %)Chain: 3, (49 %)Chain: 3, (50 %)Chain: 3, (51 %)Chain: 3, (52 %)Chain: 3, (53 %)Chain: 3, (54 %)Chain: 3, (55 %)Chain: 3, (56 %)Chain: 3, (57 %)Chain: 3, (58 %)Chain: 3, (59 %)Chain: 3, (60 %)Chain: 3, (61 %)Chain: 3, (62 %)Chain: 3, (63 %)Chain: 3, (64 %)Chain: 3, (65 %)Chain: 3, (66 %)Chain: 3, (67 %)Chain: 3, (68 %)Chain: 3, (69 %)Chain: 3, (70 %)Chain: 3, (71 %)Chain: 3, (72 %)Chain: 3, (73 %)Chain: 3, (74 %)Chain: 3, (75 %)Chain: 3, (76 %)Chain: 3, (77 %)Chain: 3, (78 %)Chain: 3, (79 %)Chain: 3, (80 %)Chain: 3, (81 %)Chain: 3, (82 %)Chain: 3, (83 %)Chain: 3, (84 %)Chain: 3, (85 %)Chain: 3, (86 %)Chain: 3, (87 %)Chain: 3, (88 %)Chain: 3, (89 %)Chain: 3, (90 %)Chain: 3, (91 %)Chain: 3, (92 %)Chain: 3, (93 %)Chain: 3, (94 %)Chain: 3, (95 %)Chain: 3, (96 %)Chain: 3, (97 %)Chain: 3, (98 %)Chain: 3, (99 %)Chain: 3, (100 %)`

We explore again the acceptance rates obtained after chaing the tuning
parameters:

\
[`print`](https://rdrr.io/r/base/print.html)`(`[`summary`](https://rdrr.io/r/base/summary.html)`(``mcmc_burnin2``)``, which ``=`` ``"accept"``)`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Proposal acceptance rates grouped and summarized by parameters`\
`#> -----------------------------------------------------------------------`\
`#>                    Min % Mean % Max %`\
`#> e0                 30.80  30.80  30.8`\
`#> beta_bin_spiders   29.25  29.98  30.7`\
`#> beta_bin_hepato    28.80  29.85  30.9`\
`#> beta_ord_ord_edema 27.85  27.98  28.1`\
`#> a_ord_ord_edema    21.45  21.68  21.9`\
`#> b                  20.40  23.29  27.5`

Then we inspect some trace plots to assess convergence:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_burnin2``)`

![](figure-pbc/plot-mcmc-burnin2-1.png)

We continue to sample further $`10\,000`$ iterations starting from the
last draw.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``12345678``)`\
`mcmc`` ``<-`` `[`clustGLMM`](https://vavrajan.github.io/clustGLMM/reference/clustGLMM.md)`(``formula ``=`` ``formula``, id ``=`` ``"id"``, family ``=`` ``family``,`\
`                  data ``=`` ``data``, G ``=`` ``G``, nchains ``=`` ``nchains``, iter ``=`` ``10000``, `\
`                  inits ``=`` ``mcmc_burnin2``$``last``, varying ``=`` ``varying``,`\
`                  save ``=`` ``save``, tuning ``=`` ``tuning``, param ``=`` ``param``, `\
`                  standardize ``=`` ``TRUE``)`\
`#> `\
`#> Chain: 1, (1 %)Chain: 1, (2 %)Chain: 1, (3 %)Chain: 1, (4 %)Chain: 1, (5 %)Chain: 1, (6 %)Chain: 1, (7 %)Chain: 1, (8 %)Chain: 1, (9 %)Chain: 1, (10 %)Chain: 1, (11 %)Chain: 1, (12 %)Chain: 1, (13 %)Chain: 1, (14 %)Chain: 1, (15 %)Chain: 1, (16 %)Chain: 1, (17 %)Chain: 1, (18 %)Chain: 1, (19 %)Chain: 1, (20 %)Chain: 1, (21 %)Chain: 1, (22 %)Chain: 1, (23 %)Chain: 1, (24 %)Chain: 1, (25 %)Chain: 1, (26 %)Chain: 1, (27 %)Chain: 1, (28 %)Chain: 1, (29 %)Chain: 1, (30 %)Chain: 1, (31 %)Chain: 1, (32 %)Chain: 1, (33 %)Chain: 1, (34 %)Chain: 1, (35 %)Chain: 1, (36 %)Chain: 1, (37 %)Chain: 1, (38 %)Chain: 1, (39 %)Chain: 1, (40 %)Chain: 1, (41 %)Chain: 1, (42 %)Chain: 1, (43 %)Chain: 1, (44 %)Chain: 1, (45 %)Chain: 1, (46 %)Chain: 1, (47 %)Chain: 1, (48 %)Chain: 1, (49 %)Chain: 1, (50 %)Chain: 1, (51 %)Chain: 1, (52 %)Chain: 1, (53 %)Chain: 1, (54 %)Chain: 1, (55 %)Chain: 1, (56 %)Chain: 1, (57 %)Chain: 1, (58 %)Chain: 1, (59 %)Chain: 1, (60 %)Chain: 1, (61 %)Chain: 1, (62 %)Chain: 1, (63 %)Chain: 1, (64 %)Chain: 1, (65 %)Chain: 1, (66 %)Chain: 1, (67 %)Chain: 1, (68 %)Chain: 1, (69 %)Chain: 1, (70 %)Chain: 1, (71 %)Chain: 1, (72 %)Chain: 1, (73 %)Chain: 1, (74 %)Chain: 1, (75 %)Chain: 1, (76 %)Chain: 1, (77 %)Chain: 1, (78 %)Chain: 1, (79 %)Chain: 1, (80 %)Chain: 1, (81 %)Chain: 1, (82 %)Chain: 1, (83 %)Chain: 1, (84 %)Chain: 1, (85 %)Chain: 1, (86 %)Chain: 1, (87 %)Chain: 1, (88 %)Chain: 1, (89 %)Chain: 1, (90 %)Chain: 1, (91 %)Chain: 1, (92 %)Chain: 1, (93 %)Chain: 1, (94 %)Chain: 1, (95 %)Chain: 1, (96 %)Chain: 1, (97 %)Chain: 1, (98 %)Chain: 1, (99 %)Chain: 1, (100 %)`\
`#> `\
`#> Chain: 2, (1 %)Chain: 2, (2 %)Chain: 2, (3 %)Chain: 2, (4 %)Chain: 2, (5 %)Chain: 2, (6 %)Chain: 2, (7 %)Chain: 2, (8 %)Chain: 2, (9 %)Chain: 2, (10 %)Chain: 2, (11 %)Chain: 2, (12 %)Chain: 2, (13 %)Chain: 2, (14 %)Chain: 2, (15 %)Chain: 2, (16 %)Chain: 2, (17 %)Chain: 2, (18 %)Chain: 2, (19 %)Chain: 2, (20 %)Chain: 2, (21 %)Chain: 2, (22 %)Chain: 2, (23 %)Chain: 2, (24 %)Chain: 2, (25 %)Chain: 2, (26 %)Chain: 2, (27 %)Chain: 2, (28 %)Chain: 2, (29 %)Chain: 2, (30 %)Chain: 2, (31 %)Chain: 2, (32 %)Chain: 2, (33 %)Chain: 2, (34 %)Chain: 2, (35 %)Chain: 2, (36 %)Chain: 2, (37 %)Chain: 2, (38 %)Chain: 2, (39 %)Chain: 2, (40 %)Chain: 2, (41 %)Chain: 2, (42 %)Chain: 2, (43 %)Chain: 2, (44 %)Chain: 2, (45 %)Chain: 2, (46 %)Chain: 2, (47 %)Chain: 2, (48 %)Chain: 2, (49 %)Chain: 2, (50 %)Chain: 2, (51 %)Chain: 2, (52 %)Chain: 2, (53 %)Chain: 2, (54 %)Chain: 2, (55 %)Chain: 2, (56 %)Chain: 2, (57 %)Chain: 2, (58 %)Chain: 2, (59 %)Chain: 2, (60 %)Chain: 2, (61 %)Chain: 2, (62 %)Chain: 2, (63 %)Chain: 2, (64 %)Chain: 2, (65 %)Chain: 2, (66 %)Chain: 2, (67 %)Chain: 2, (68 %)Chain: 2, (69 %)Chain: 2, (70 %)Chain: 2, (71 %)Chain: 2, (72 %)Chain: 2, (73 %)Chain: 2, (74 %)Chain: 2, (75 %)Chain: 2, (76 %)Chain: 2, (77 %)Chain: 2, (78 %)Chain: 2, (79 %)Chain: 2, (80 %)Chain: 2, (81 %)Chain: 2, (82 %)Chain: 2, (83 %)Chain: 2, (84 %)Chain: 2, (85 %)Chain: 2, (86 %)Chain: 2, (87 %)Chain: 2, (88 %)Chain: 2, (89 %)Chain: 2, (90 %)Chain: 2, (91 %)Chain: 2, (92 %)Chain: 2, (93 %)Chain: 2, (94 %)Chain: 2, (95 %)Chain: 2, (96 %)Chain: 2, (97 %)Chain: 2, (98 %)Chain: 2, (99 %)Chain: 2, (100 %)`\
`#> `\
`#> Chain: 3, (1 %)Chain: 3, (2 %)Chain: 3, (3 %)Chain: 3, (4 %)Chain: 3, (5 %)Chain: 3, (6 %)Chain: 3, (7 %)Chain: 3, (8 %)Chain: 3, (9 %)Chain: 3, (10 %)Chain: 3, (11 %)Chain: 3, (12 %)Chain: 3, (13 %)Chain: 3, (14 %)Chain: 3, (15 %)Chain: 3, (16 %)Chain: 3, (17 %)Chain: 3, (18 %)Chain: 3, (19 %)Chain: 3, (20 %)Chain: 3, (21 %)Chain: 3, (22 %)Chain: 3, (23 %)Chain: 3, (24 %)Chain: 3, (25 %)Chain: 3, (26 %)Chain: 3, (27 %)Chain: 3, (28 %)Chain: 3, (29 %)Chain: 3, (30 %)Chain: 3, (31 %)Chain: 3, (32 %)Chain: 3, (33 %)Chain: 3, (34 %)Chain: 3, (35 %)Chain: 3, (36 %)Chain: 3, (37 %)Chain: 3, (38 %)Chain: 3, (39 %)Chain: 3, (40 %)Chain: 3, (41 %)Chain: 3, (42 %)Chain: 3, (43 %)Chain: 3, (44 %)Chain: 3, (45 %)Chain: 3, (46 %)Chain: 3, (47 %)Chain: 3, (48 %)Chain: 3, (49 %)Chain: 3, (50 %)Chain: 3, (51 %)Chain: 3, (52 %)Chain: 3, (53 %)Chain: 3, (54 %)Chain: 3, (55 %)Chain: 3, (56 %)Chain: 3, (57 %)Chain: 3, (58 %)Chain: 3, (59 %)Chain: 3, (60 %)Chain: 3, (61 %)Chain: 3, (62 %)Chain: 3, (63 %)Chain: 3, (64 %)Chain: 3, (65 %)Chain: 3, (66 %)Chain: 3, (67 %)Chain: 3, (68 %)Chain: 3, (69 %)Chain: 3, (70 %)Chain: 3, (71 %)Chain: 3, (72 %)Chain: 3, (73 %)Chain: 3, (74 %)Chain: 3, (75 %)Chain: 3, (76 %)Chain: 3, (77 %)Chain: 3, (78 %)Chain: 3, (79 %)Chain: 3, (80 %)Chain: 3, (81 %)Chain: 3, (82 %)Chain: 3, (83 %)Chain: 3, (84 %)Chain: 3, (85 %)Chain: 3, (86 %)Chain: 3, (87 %)Chain: 3, (88 %)Chain: 3, (89 %)Chain: 3, (90 %)Chain: 3, (91 %)Chain: 3, (92 %)Chain: 3, (93 %)Chain: 3, (94 %)Chain: 3, (95 %)Chain: 3, (96 %)Chain: 3, (97 %)Chain: 3, (98 %)Chain: 3, (99 %)Chain: 3, (100 %)`

We inspect again trace plots. First we inspect the log-likelihood which
is a label-invariant quantity:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc``, ``"loglik"``)`

![](figure-pbc/plot-mcmc-loglik-1.png)

Then we inspect the trace plot of the number of patients within each
cluster where each plot shows results for one chain:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc``, ng_trace_chain_split ``=`` ``FALSE``)`

![](figure-pbc/plot-mcmc-ng-1.png)

This plot clearly indicates that the labels are switched between the
three chains. We post-process the chains to resolve this issue:

\
`mcmc_pp`` ``<-`` `[`post_processing`](https://vavrajan.github.io/clustGLMM/reference/post_processing.md)`(``mcmc``)`\
`mcmc_pp`\
`#> ###------------------------------------------###`\
`#> ### Post-processed MCMC samples of clustGLMM ###`\
`#> ###------------------------------------------###`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> The new number of components for this chain: $G[1] = 2.`\
`#> We now have components: 1, 2.`\
`#> Number of iterations with 2 components: 10000 (100.00 %)`\
`#> Out of them, 0 (0.00 %) did not lead to a permutation when using k-means, these g-specific parameters`\
`#> are replaced with NA.`\
`#> Therefore, 10000 (100.00 %) iterations have been permuted and aligned. These are now eligible for the`\
`#> analysis.`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 2`\
`#> -----------------------------------------------------------------------`\
`#> The new number of components for this chain: $G[2] = 2.`\
`#> We now have components: 1, 2.`\
`#> Number of iterations with 2 components: 10000 (100.00 %)`\
`#> Out of them, 0 (0.00 %) did not lead to a permutation when using k-means, these g-specific parameters`\
`#> are replaced with NA.`\
`#> Therefore, 10000 (100.00 %) iterations have been permuted and aligned. These are now eligible for the`\
`#> analysis.`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 3`\
`#> -----------------------------------------------------------------------`\
`#> The new number of components for this chain: $G[3] = 2.`\
`#> We now have components: 1, 2.`\
`#> Number of iterations with 2 components: 10000 (100.00 %)`\
`#> Out of them, 0 (0.00 %) did not lead to a permutation when using k-means, these g-specific parameters`\
`#> are replaced with NA.`\
`#> Therefore, 10000 (100.00 %) iterations have been permuted and aligned. These are now eligible for the`\
`#> analysis.`

The output indicates that label switching could be successfully
resolved. However, we still need to align the meaning across chains
using the automatically determined permutations:

\
`mcmc_pp`` ``<-`` `[`permute_cluster_labels`](https://vavrajan.github.io/clustGLMM/reference/post_processing.md)`(``mcmc_pp``)`` `

Now we can apply some diagnostic tools for convergence provided by the
**coda** package for cluster-specific parameters:

\
`codamcmc`` ``<-`` `[`as_coda`](https://vavrajan.github.io/clustGLMM/reference/as_coda.md)`(``mcmc_pp``)`\
`codamcmc_beta`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^beta"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``,`\
`                          drop ``=`` ``FALSE``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_beta``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                          Point est. Upper C.I.`\
`#> beta_num_lbili(1)[1]           1.06       1.20`\
`#> beta_num_lbili(1)[2]           1.01       1.02`\
`#> beta_num_lbili(1)[3]           1.01       1.04`\
`#> beta_num_lbili(1)[4]           1.08       1.26`\
`#> beta_num_lalbumin(1)[1]        1.02       1.06`\
`#> beta_num_lalbumin(1)[2]        1.00       1.00`\
`#> beta_num_lalbumin(1)[3]        1.02       1.05`\
`#> beta_num_lalbumin(1)[4]        1.04       1.13`\
`#> beta_num_lbili(2)[1]           1.08       1.27`\
`#> beta_num_lbili(2)[2]           1.01       1.04`\
`#> beta_num_lbili(2)[3]           1.06       1.21`\
`#> beta_num_lbili(2)[4]           1.14       1.40`\
`#> beta_num_lalbumin(2)[1]        1.05       1.15`\
`#> beta_num_lalbumin(2)[2]        1.00       1.00`\
`#> beta_num_lalbumin(2)[3]        1.04       1.14`\
`#> beta_num_lalbumin(2)[4]        1.00       1.01`\
`#> beta_bin_spiders(1)[1]         1.06       1.20`\
`#> beta_bin_spiders(1)[2]         1.03       1.10`\
`#> beta_bin_spiders(1)[3]         1.02       1.06`\
`#> beta_bin_spiders(1)[4]         1.11       1.36`\
`#> beta_bin_hepato(1)[1]          1.01       1.03`\
`#> beta_bin_hepato(1)[2]          1.00       1.00`\
`#> beta_bin_hepato(1)[3]          1.03       1.08`\
`#> beta_bin_hepato(1)[4]          1.02       1.06`\
`#> beta_bin_spiders(2)[1]         1.05       1.18`\
`#> beta_bin_spiders(2)[2]         1.02       1.08`\
`#> beta_bin_spiders(2)[3]         1.06       1.20`\
`#> beta_bin_spiders(2)[4]         1.01       1.01`\
`#> beta_bin_hepato(2)[1]          1.05       1.16`\
`#> beta_bin_hepato(2)[2]          1.01       1.01`\
`#> beta_bin_hepato(2)[3]          1.08       1.23`\
`#> beta_bin_hepato(2)[4]          1.02       1.06`\
`#> beta_ord_ord_edema(1)[1]       1.01       1.03`\
`#> beta_ord_ord_edema(1)[2]       1.04       1.12`\
`#> beta_ord_ord_edema(1)[3]       1.01       1.02`\
`#> beta_ord_ord_edema(2)[1]       1.01       1.03`\
`#> beta_ord_ord_edema(2)[2]       1.03       1.09`\
`#> beta_ord_ord_edema(2)[3]       1.05       1.15`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.45`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_beta``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] `\
`#>                  1.54643                  4.22609                 -0.98294                 -1.18804 `\
`#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] `\
`#>                 -2.83865                  1.11916                  1.35885                  2.73983 `\
`#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] `\
`#>                 -0.18206                  1.79629                  0.66035                  0.04074 `\
`#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] `\
`#>                  0.42584                 -4.40514                  0.05716                 -2.41626 `\
`#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] `\
`#>                  2.28373                 -0.58447                  0.10983                 -2.94271 `\
`#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] `\
`#>                  4.34281                  0.51644                 -4.12248                 -1.22752 `\
`#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] `\
`#>                  1.04089                  1.29000                 -1.50495                  1.15887 `\
`#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] `\
`#>                 -0.56869                 -1.71616                  1.52401                 -0.68416 `\
`#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] `\
`#>                  6.09056                 -1.14677                 -0.63666                  2.61722 `\
`#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] `\
`#>                 -0.91393                  1.55277 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] `\
`#>                 -4.68085                 -1.04296                  1.61316                  4.66744 `\
`#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] `\
`#>                  1.54555                  0.40162                 -0.04944                 -3.30786 `\
`#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] `\
`#>                 -2.40838                 -3.28833                  1.90729                  1.15757 `\
`#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] `\
`#>                  3.94756                 -0.24560                 -3.17276                 -1.87398 `\
`#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] `\
`#>                 -3.47351                 -1.71892                  1.45207                  2.28860 `\
`#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] `\
`#>                 -3.57474                 -0.58737                  1.06587                  4.77407 `\
`#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] `\
`#>                 -0.44283                  2.71193                  1.04489                  0.75209 `\
`#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] `\
`#>                 -0.99515                  2.66496                  0.93843                  1.19427 `\
`#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] `\
`#>                  1.79500                  1.10606                  0.50806                 -2.24887 `\
`#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] `\
`#>                  2.56343                  1.65940 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] `\
`#>                  0.06012                 12.00158                  0.91017                 -2.33981 `\
`#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] `\
`#>                  2.18690                 -2.55192                  1.10199                 -5.68566 `\
`#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] `\
`#>                 -1.32810                -10.96840                 -3.42841                  5.30673 `\
`#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] `\
`#>                 -4.78293                  0.43130                  2.83280                  5.14660 `\
`#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] `\
`#>                 -0.55491                  0.74992                  1.11537                  0.82747 `\
`#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] `\
`#>                 -0.59971                 -1.67528                  1.52365                 -1.55546 `\
`#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] `\
`#>                  1.64997                 -0.31031                 -2.15452                 -0.09070 `\
`#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] `\
`#>                  1.23996                 -0.68321                 -1.98961                  1.82908 `\
`#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] `\
`#>                  3.24717                  1.90328                  6.39000                  1.38235 `\
`#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] `\
`#>                 -0.99133                 -3.40276`\
`codamcmc_ord`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^c_ord"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``,`\
`                         drop ``=`` ``FALSE``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_ord``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                       Point est. Upper C.I.`\
`#> c_ord_ord_edema(1)[1]       1.04       1.10`\
`#> c_ord_ord_edema(1)[2]       1.03       1.10`\
`#> c_ord_ord_edema(2)[1]       1.01       1.03`\
`#> c_ord_ord_edema(2)[2]       1.01       1.03`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.02`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_ord``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -0.5954               -0.3629                0.6505                0.8830 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 1.650                 1.819                 3.351                 3.525 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 3.753                 4.167                -1.945                -1.645`\
`codamcmc_sdSigma`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^sdSigma"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``,`\
`                             drop ``=`` ``FALSE``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_ord``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                       Point est. Upper C.I.`\
`#> c_ord_ord_edema(1)[1]       1.04       1.10`\
`#> c_ord_ord_edema(1)[2]       1.03       1.10`\
`#> c_ord_ord_edema(2)[1]       1.01       1.03`\
`#> c_ord_ord_edema(2)[2]       1.01       1.03`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.02`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_ord``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -0.5954               -0.3629                0.6505                0.8830 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 1.650                 1.819                 3.351                 3.525 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 3.753                 4.167                -1.945                -1.645`\
`codamcmc_corSigma`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^corSigma"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``,`\
`                              drop ``=`` ``FALSE``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_ord``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                       Point est. Upper C.I.`\
`#> c_ord_ord_edema(1)[1]       1.04       1.10`\
`#> c_ord_ord_edema(1)[2]       1.03       1.10`\
`#> c_ord_ord_edema(2)[1]       1.01       1.03`\
`#> c_ord_ord_edema(2)[2]       1.01       1.03`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.02`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_ord``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -0.5954               -0.3629                0.6505                0.8830 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 1.650                 1.819                 3.351                 3.525 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 3.753                 4.167                -1.945                -1.645`

We also inspect some trace plots:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ng_trace_chain_split ``=`` ``FALSE``)`

![](figure-pbc/plot-mcmc_pp-traceplots-1.png)

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"prec_num"``)`

![](figure-pbc/plot-mcmc_pp-traceplots-2.png)

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"beta_ord"``)`

![](figure-pbc/plot-mcmc_pp-traceplots-3.png)

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"c_ord"``)`

![](figure-pbc/plot-mcmc_pp-traceplots-4.png)

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"w"``)`

![](figure-pbc/plot-mcmc_pp-traceplots-5.png)

Further possible diagnostic checks could also inspect the
auto-correlation in the MCMC draws of a parameter:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"beta_ord"``, which ``=`` ``"ACF"``, thin ``=`` ``1``)`

![](figure-pbc/plot-mcmc_pp-ACF-1.png)

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"beta_ord"``, which ``=`` ``"ACF"``, thin ``=`` ``10``)`

![](figure-pbc/plot-mcmc_pp-ACF-2.png)

We also summarize the cluster-specific distribution of a parameter in a
chain-specific kernel density plot:

\
`ch`` ``<-`` ``1`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"beta_bin"``, ``"clusters_kerneldensity"``, chain ``=`` ``ch``)`

![](figure-pbc/plot-mcmc_pp-clusters-kde-1.png)![](figure-pbc/plot-mcmc_pp-clusters-kde-2.png)

In addition to using the visual tools, we can also inspect the fitted
model through its `summary` method which in particular provides a
summary of the MCMC draws:

\
`mcmc_pp_summary`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``mcmc_pp``, thin ``=`` ``5``)`\
[`print`](https://rdrr.io/r/base/print.html)`(``mcmc_pp_summary``, which ``=`` ``"latent_param"``, pattern ``=`` ``"^naY"``)`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Latent variables:`\
`#>                Observation 2.5% 25% 50%   Mean 75% 97.5%`\
`#> naY_spiders[1]  52, id=113    0   1   1 0.9390   1     1`\
`#> naY_spiders[2] 188, id=152    0   0   0 0.1640   0     1`\
`#> naY_spiders[3] 399, id=215    0   0   1 0.5430   1     1`\
`#> naY_spiders[4] 683, id=311    0   0   0 0.0870   0     1`\
`#> naY_spiders[5]  771, id=53    0   0   1 0.5470   1     1`\
`#> naY_hepato[1]   52, id=113    0   1   1 0.9010   1     1`\
`#> naY_hepato[2]  188, id=152    0   1   1 0.8775   1     1`\
`#> naY_hepato[3]  399, id=215    0   1   1 0.8630   1     1`\
`#> naY_hepato[4]  641, id=298    0   1   1 0.8580   1     1`\
`#> naY_hepato[5]  683, id=311    0   0   0 0.1915   0     1`\
`#> naY_hepato[6]   771, id=53    0   1   1 0.9515   1     1`\
[`print`](https://rdrr.io/r/base/print.html)`(``mcmc_pp_summary``, which ``=`` ``"clust_param"``, chain ``=`` ``1``:``nchains``)`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Clustering-related parameters:`\
`#>         2.5%    25%    50%   Mean    75%  97.5%`\
`#> Gplus 2.0000 2.0000 2.0000 2.0000 2.0000 2.0000`\
`#> e0    1.2886 2.7310 3.8309 4.1249 5.2292 8.3649`\
`#> w(1)  0.2837 0.3353 0.3619 0.3614 0.3879 0.4372`\
`#> w(2)  0.5628 0.6121 0.6381 0.6386 0.6647 0.7163`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 2`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Clustering-related parameters:`\
`#>         2.5%    25%    50%   Mean    75%  97.5%`\
`#> Gplus 2.0000 2.0000 2.0000 2.0000 2.0000 2.0000`\
`#> e0    1.2787 2.7206 3.7471 4.1250 5.2203 9.0496`\
`#> w(1)  0.2832 0.3285 0.3522 0.3531 0.3773 0.4273`\
`#> w(2)  0.5727 0.6227 0.6478 0.6469 0.6715 0.7168`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 3`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Clustering-related parameters:`\
`#>         2.5%    25%    50%   Mean    75%  97.5%`\
`#> Gplus 2.0000 2.0000 2.0000 2.0000 2.0000 2.0000`\
`#> e0    1.2955 2.8952 4.0415 4.3560 5.4999 9.1259`\
`#> w(1)  0.3184 0.3640 0.3883 0.3881 0.4123 0.4583`\
`#> w(2)  0.5417 0.5877 0.6117 0.6119 0.6360 0.6816`\
[`print`](https://rdrr.io/r/base/print.html)`(``mcmc_pp_summary``, which ``=`` ``"group_param"``,`\
`      pattern ``=`` ``"beta_num_.*2]$"``, chains ``=`` ``1``:``nchains``)`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Parameters specific for cluster g=1:`\
`#>                         Effect     2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(1)[2]      time  0.11370  0.16377  0.19300  0.19219  0.21996  0.270078`\
`#> beta_num_lalbumin(1)[2]   time -0.04724 -0.03457 -0.02807 -0.02802 -0.02149 -0.009062`\
`#> `\
`#> Parameters specific for cluster g=2:`\
`#>                         Effect     2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(2)[2]      time  0.01298  0.03340  0.04426  0.04386  0.05466  0.075195`\
`#> beta_num_lalbumin(2)[2]   time -0.02443 -0.01902 -0.01619 -0.01616 -0.01333 -0.008126`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 2`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Parameters specific for cluster g=1:`\
`#>                         Effect     2.5%      25%      50%     Mean     75%     97.5%`\
`#> beta_num_lbili(1)[2]      time  0.10962  0.16512  0.19532  0.19476  0.2228  0.281049`\
`#> beta_num_lalbumin(1)[2]   time -0.04674 -0.03362 -0.02628 -0.02653 -0.0196 -0.006855`\
`#> `\
`#> Parameters specific for cluster g=2:`\
`#>                         Effect     2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(2)[2]      time  0.01382  0.03344  0.04368  0.04422  0.05459  0.075443`\
`#> beta_num_lalbumin(2)[2]   time -0.02514 -0.01939 -0.01646 -0.01660 -0.01385 -0.008452`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 3`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Parameters specific for cluster g=1:`\
`#>                         Effect    2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(1)[2]      time  0.1208  0.17267  0.19887  0.19794  0.22259  0.271641`\
`#> beta_num_lalbumin(1)[2]   time -0.0466 -0.03409 -0.02782 -0.02774 -0.02145 -0.009462`\
`#> `\
`#> Parameters specific for cluster g=2:`\
`#>                         Effect      2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(2)[2]      time -0.001513  0.02147  0.03280  0.03282  0.04484  0.064703`\
`#> beta_num_lalbumin(2)[2]   time -0.025522 -0.01919 -0.01598 -0.01601 -0.01286 -0.007109`

We classify subjects based on chain `ch =` 1 of the fitted model:

\
`data``[``, ``"Uclustering"``]`` ``<-`` ``mcmc_pp``$``clustering``[`[`as.character`](https://rdrr.io/r/base/character.html)`(``data``$``id``)``, ``ch``]`

We visualize the data and include the classification information:

\
[`layout`](https://rdrr.io/r/graphics/layout.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``, ``2``, ``2``, ``2``, `\
`                ``3``, ``3``, ``4``, ``4``, ``5``, ``5``)``, nrow ``=`` ``2``, byrow ``=`` ``TRUE``)``)`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``0.5``)``)`\
[`plot_num_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"lbili"``, x ``=`` ``"time"``,`\
`                      group ``=`` ``"Uclustering"``, id ``=`` ``"id"``)`\
[`plot_num_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"lalbumin"``, x ``=`` ``"time"``,`\
`                      group ``=`` ``"Uclustering"``, id ``=`` ``"id"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"spiders"``, x ``=`` ``"time"``,`\
`                      group ``=`` ``"Uclustering"``, main ``=`` ``"spiders"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"hepato"``, x ``=`` ``"time"``,`\
`                      group ``=`` ``"Uclustering"``, main ``=`` ``"hepato"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"ord_edema"``, x ``=`` ``"time"``,`\
`                      group ``=`` ``"Uclustering"``, main ``=`` ``"ord_edema"``)`

![](figure-pbc/plot-pbc-vs-time-clustered-1.png)

Finally, we evaluate how the survival curves (beyond 910 days) differ
between the two groups based on the subject classifications:

\
`clustering`` ``<-`` ``data``[``!`[`duplicated`](https://rdrr.io/r/base/duplicated.html)`(``data``$``id``)``,``]`\
`clustering_counts`` ``<-`` `[`table`](https://rdrr.io/r/base/table.html)`(``clustering``$``Uclustering``)`\
`clustering_counts`\
`#> `\
`#>   1   2 `\
`#>  90 170`\
[`prop.table`](https://rdrr.io/r/base/proportions.html)`(``clustering_counts``)`\
`#> `\
`#>      1      2 `\
`#> 0.3462 0.6538`\
\
`fit`` ``<-`` `[`survfit`](https://rdrr.io/pkg/survival/man/survfit.html)`(`[`Surv`](https://rdrr.io/pkg/survival/man/Surv.html)`(``(``fu.days`` ``-`` ``910``)`` ``/`` ``365.24``, ``status`` ``==`` ``2``)`` ``~`` ``Uclustering``,`\
`               data ``=`` ``clustering``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``fit``, col ``=`` `[`rainbow_hcl`](https://zeileis.codeberg.page/colorspace/reference/rainbow_hcl.html)`(``2``, c ``=`` ``80``, l ``=`` ``70``, alpha ``=`` ``0.7``)``,`\
`     xlab ``=`` ``"Follow-up period after day 910 [years]"``,`\
`     ylab ``=`` ``"Survival probability"``)`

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
