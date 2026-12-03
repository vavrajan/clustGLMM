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

The sequential PBC data can be found as `pbcseq` in package `survival`.
We restrict ourselves only to patients who survived the first 910 days
(2.5 years). This subset was also considered in Komárek and Komárková
(2014) and is contained in the dataset `PBC910` in package `mixAK`.
Because we need more columns than `PBC910` provides we create our data
from object `pbcseq` but take only the same rows as `PBC910`.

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

Now we examine how does the outcomes evolve in time:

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
than the regression coefficient parameters of the model may also be set
to be group-specific. The default setting is provided by

\
`(``varying`` ``<-`` `[`default_varying`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``)``)`\
`#> prec_num    c_ord InvSigma     InvQ      naY `\
`#>     TRUE     TRUE    FALSE    FALSE    FALSE`

Only the precision of the errors of numeric outcomes and ordered
intercepts are considered to be group-specific parameters by default. We
set the precision matrix (`InvSigma`) of the vector of random intercepts
to be group-specific as well, but keep its Wishart prior scale matrix
`InvQ` common to all groups. Missing outcome values will be always
predicted for the current cluster the individual is assigned to.

\
`varying``[``"InvSigma"``]`` ``<-`` ``TRUE`

Next, we can choose which parameters are returned. We make just one
change compared to the default setting and that is to save the predicted
missing values.

\
`save`` ``<-`` `[`default_save`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``)`\
`save``[``"naY"``]`` ``<-`` ``TRUE`

For `tuning` we will use the default settings using `experience = TRUE`
and for `param` the default setting when the number of clusters is
assumed known and thus no sparsity inducing priors are required for the
weights, except that we change the rate parameter of the precision for
the noise term in the linear regression:

\
`tuning`` ``<-`` `[`default_tuning`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``experience ``=`` ``TRUE``)`\
`param`` ``<-`` `[`default_param`](https://vavrajan.github.io/clustGLMM/reference/default_varying.md)`(``sparse ``=`` ``FALSE``)`\
`param``[[``"prec_num_rte"``]``]`` ``<-`` ``1`

We assume that we want to extract 2 clusters. We also apply
standardization of covariates and outcomes to ensure that priors are
truly non-informative. We run three randomly initialized chains for
initial 1000 iterations.

\
`G`` ``<-`` ``2`\
`nchains`` ``<-`` ``3`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``12345678``)`\
`mcmc_burnin`` ``<-`` `[`clustGLMM`](https://vavrajan.github.io/clustGLMM/reference/clustGLMM.md)`(``formula ``=`` ``formula``, id ``=`` ``"id"``, family ``=`` ``family``, data ``=`` ``data``,`\
`                         G ``=`` ``G``, nchains ``=`` ``nchains``, iter ``=`` ``1000``, `\
`                         varying ``=`` ``varying``, save ``=`` ``save``, tuning ``=`` ``tuning``, param ``=`` ``param``,`\
`                         standardize ``=`` ``TRUE``)`\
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
`mcmc_burnin2`` ``<-`` `[`clustGLMM`](https://vavrajan.github.io/clustGLMM/reference/clustGLMM.md)`(``formula ``=`` ``formula``, id ``=`` ``"id"``, family ``=`` ``family``, data ``=`` ``data``,`\
`                          G ``=`` ``G``, nchains ``=`` ``nchains``, iter ``=`` ``2000``, `\
`                          inits ``=`` ``mcmc_burnin``$``last``,`\
`                          varying ``=`` ``varying``, save ``=`` ``save``, tuning ``=`` ``tuning``, param ``=`` ``param``,`\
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
`mcmc`` ``<-`` `[`clustGLMM`](https://vavrajan.github.io/clustGLMM/reference/clustGLMM.md)`(``formula ``=`` ``formula``, id ``=`` ``"id"``, family ``=`` ``family``, data ``=`` ``data``,`\
`                  G ``=`` ``G``, nchains ``=`` ``nchains``, iter ``=`` ``10000``, `\
`                  inits ``=`` ``mcmc_burnin2``$``last``,`\
`                  varying ``=`` ``varying``, save ``=`` ``save``, tuning ``=`` ``tuning``, param ``=`` ``param``, `\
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
resolved. However, we still need to align the meaning across chains:

\
`mcmc_pp`` ``<-`` `[`permute_cluster_labels`](https://vavrajan.github.io/clustGLMM/reference/post_processing.md)`(``mcmc_pp``)`` ``# automatically determined permutations`

Now we can check some diagnostic tools for convergence provided by
`coda` package:

\
`codamcmc`` ``<-`` `[`as_coda`](https://vavrajan.github.io/clustGLMM/reference/as_coda.md)`(``mcmc_pp``)`\
`codamcmc_beta`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^beta"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``, drop``=``F``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_beta``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                          Point est. Upper C.I.`\
`#> beta_num_lbili(1)[1]           1.10       1.30`\
`#> beta_num_lbili(1)[2]           1.00       1.00`\
`#> beta_num_lbili(1)[3]           1.03       1.11`\
`#> beta_num_lbili(1)[4]           1.18       1.52`\
`#> beta_num_lalbumin(1)[1]        1.01       1.02`\
`#> beta_num_lalbumin(1)[2]        1.04       1.14`\
`#> beta_num_lalbumin(1)[3]        1.02       1.05`\
`#> beta_num_lalbumin(1)[4]        1.04       1.13`\
`#> beta_num_lbili(2)[1]           1.09       1.29`\
`#> beta_num_lbili(2)[2]           1.10       1.32`\
`#> beta_num_lbili(2)[3]           1.09       1.29`\
`#> beta_num_lbili(2)[4]           1.01       1.04`\
`#> beta_num_lalbumin(2)[1]        1.07       1.24`\
`#> beta_num_lalbumin(2)[2]        1.05       1.15`\
`#> beta_num_lalbumin(2)[3]        1.01       1.02`\
`#> beta_num_lalbumin(2)[4]        1.09       1.26`\
`#> beta_bin_spiders(1)[1]         1.04       1.14`\
`#> beta_bin_spiders(1)[2]         1.00       1.01`\
`#> beta_bin_spiders(1)[3]         1.09       1.29`\
`#> beta_bin_spiders(1)[4]         1.07       1.18`\
`#> beta_bin_hepato(1)[1]          1.03       1.09`\
`#> beta_bin_hepato(1)[2]          1.02       1.07`\
`#> beta_bin_hepato(1)[3]          1.02       1.04`\
`#> beta_bin_hepato(1)[4]          1.09       1.26`\
`#> beta_bin_spiders(2)[1]         1.04       1.12`\
`#> beta_bin_spiders(2)[2]         1.02       1.05`\
`#> beta_bin_spiders(2)[3]         1.04       1.15`\
`#> beta_bin_spiders(2)[4]         1.01       1.03`\
`#> beta_bin_hepato(2)[1]          1.10       1.30`\
`#> beta_bin_hepato(2)[2]          1.02       1.06`\
`#> beta_bin_hepato(2)[3]          1.08       1.24`\
`#> beta_bin_hepato(2)[4]          1.04       1.13`\
`#> beta_ord_ord_edema(1)[1]       1.00       1.01`\
`#> beta_ord_ord_edema(1)[2]       1.02       1.07`\
`#> beta_ord_ord_edema(1)[3]       1.12       1.35`\
`#> beta_ord_ord_edema(2)[1]       1.01       1.02`\
`#> beta_ord_ord_edema(2)[2]       1.06       1.19`\
`#> beta_ord_ord_edema(2)[3]       1.06       1.20`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.65`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_beta``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] `\
`#>                -1.423335                -1.096792                 1.365676                 0.832595 `\
`#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] `\
`#>                -3.536974                 1.693716                -0.540518                 9.588236 `\
`#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] `\
`#>                 3.978702                 0.819678                -3.454032                -3.188135 `\
`#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] `\
`#>                -0.427295                -1.576000                 0.225882                 0.542061 `\
`#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] `\
`#>                 1.227166                -0.989695                -0.085269                -1.914122 `\
`#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] `\
`#>                 0.787905                -2.203146                 0.073336                -1.662088 `\
`#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] `\
`#>                 0.007307                 0.866728                -0.482921                 1.374401 `\
`#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] `\
`#>                 0.719130                -0.391738                -0.032901                -1.443279 `\
`#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] `\
`#>                 3.777760                 0.453422                -4.466317                -4.493546 `\
`#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] `\
`#>                 0.107754                 0.589141 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] `\
`#>                  -0.4866                  -6.7711                   0.3888                   1.7339 `\
`#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] `\
`#>                  -1.3723                  -1.4057                   0.3495                   2.3184 `\
`#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] `\
`#>                   0.9175                   9.8008                   0.3253                  -1.6098 `\
`#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] `\
`#>                  -2.8137                  -0.5303                   0.6828                   2.5642 `\
`#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] `\
`#>                   2.9175                  -0.2921                  -3.7003                  -1.4002 `\
`#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] `\
`#>                   0.9534                   0.2287                  -2.0403                   0.2492 `\
`#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] `\
`#>                   0.4916                   1.7043                  -1.8711                   1.3933 `\
`#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] `\
`#>                   0.9939                   0.3023                  -0.3230                  -0.8089 `\
`#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] `\
`#>                   2.7295                  -1.4452                  -0.8162                  -0.3803 `\
`#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] `\
`#>                  -0.8450                   0.9627 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#>     beta_num_lbili(1)[1]     beta_num_lbili(1)[2]     beta_num_lbili(1)[3]     beta_num_lbili(1)[4] `\
`#>                  0.53911                  2.50185                 -0.40208                 -0.95815 `\
`#>  beta_num_lalbumin(1)[1]  beta_num_lalbumin(1)[2]  beta_num_lalbumin(1)[3]  beta_num_lalbumin(1)[4] `\
`#>                  2.11374                 -5.59391                  1.08114                 -5.61361 `\
`#>     beta_num_lbili(2)[1]     beta_num_lbili(2)[2]     beta_num_lbili(2)[3]     beta_num_lbili(2)[4] `\
`#>                 -1.41809                 -2.18130                  0.36345                  2.09245 `\
`#>  beta_num_lalbumin(2)[1]  beta_num_lalbumin(2)[2]  beta_num_lalbumin(2)[3]  beta_num_lalbumin(2)[4] `\
`#>                 -2.14862                  3.94957                  0.77051                  3.39680 `\
`#>   beta_bin_spiders(1)[1]   beta_bin_spiders(1)[2]   beta_bin_spiders(1)[3]   beta_bin_spiders(1)[4] `\
`#>                 -3.88478                  1.33437                  4.03513                  2.00620 `\
`#>    beta_bin_hepato(1)[1]    beta_bin_hepato(1)[2]    beta_bin_hepato(1)[3]    beta_bin_hepato(1)[4] `\
`#>                 -1.22969                  4.22796                  0.25924                  0.69954 `\
`#>   beta_bin_spiders(2)[1]   beta_bin_spiders(2)[2]   beta_bin_spiders(2)[3]   beta_bin_spiders(2)[4] `\
`#>                  2.39954                 -0.84407                 -2.08190                 -2.15929 `\
`#>    beta_bin_hepato(2)[1]    beta_bin_hepato(2)[2]    beta_bin_hepato(2)[3]    beta_bin_hepato(2)[4] `\
`#>                  3.13146                 -2.13124                 -1.66727                 -3.10458 `\
`#> beta_ord_ord_edema(1)[1] beta_ord_ord_edema(1)[2] beta_ord_ord_edema(1)[3] beta_ord_ord_edema(2)[1] `\
`#>                  0.86878                 -0.18474                  1.94926                 -0.04662 `\
`#> beta_ord_ord_edema(2)[2] beta_ord_ord_edema(2)[3] `\
`#>                 -2.16684                 -3.60072`\
`codamcmc_ord`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^c_ord"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``, drop``=``F``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_ord``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                       Point est. Upper C.I.`\
`#> c_ord_ord_edema(1)[1]       1.09       1.26`\
`#> c_ord_ord_edema(1)[2]       1.08       1.25`\
`#> c_ord_ord_edema(2)[1]       1.09       1.29`\
`#> c_ord_ord_edema(2)[2]       1.09       1.29`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.13`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_ord``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -0.9209               -0.4620                1.0213                0.9492 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -1.6819               -2.1405               -0.4446               -0.4704 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 1.042                 1.370                -3.727                -3.761`\
`codamcmc_sdSigma`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^sdSigma"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``, drop``=``F``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_ord``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                       Point est. Upper C.I.`\
`#> c_ord_ord_edema(1)[1]       1.09       1.26`\
`#> c_ord_ord_edema(1)[2]       1.08       1.25`\
`#> c_ord_ord_edema(2)[1]       1.09       1.29`\
`#> c_ord_ord_edema(2)[2]       1.09       1.29`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.13`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_ord``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -0.9209               -0.4620                1.0213                0.9492 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -1.6819               -2.1405               -0.4446               -0.4704 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 1.042                 1.370                -3.727                -3.761`\
`codamcmc_corSigma`` ``<-`` ``codamcmc``[``, `[`grep`](https://rdrr.io/r/base/grep.html)`(``"^corSigma"``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``codamcmc``[[``1``]``]``)``)``, drop``=``F``]`\
`(``gel`` ``<-`` ``coda``::`[`gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html)`(``codamcmc_ord``)``)`\
`#> Potential scale reduction factors:`\
`#> `\
`#>                       Point est. Upper C.I.`\
`#> c_ord_ord_edema(1)[1]       1.09       1.26`\
`#> c_ord_ord_edema(1)[2]       1.08       1.25`\
`#> c_ord_ord_edema(2)[1]       1.09       1.29`\
`#> c_ord_ord_edema(2)[2]       1.09       1.29`\
`#> `\
`#> Multivariate psrf`\
`#> `\
`#> 1.13`\
`(``gew`` ``<-`` ``coda``::`[`geweke.diag`](https://rdrr.io/pkg/coda/man/geweke.diag.html)`(``codamcmc_ord``)``)`\
`#> [[1]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -0.9209               -0.4620                1.0213                0.9492 `\
`#> `\
`#> `\
`#> [[2]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>               -1.6819               -2.1405               -0.4446               -0.4704 `\
`#> `\
`#> `\
`#> [[3]]`\
`#> `\
`#> Fraction in 1st window = 0.1`\
`#> Fraction in 2nd window = 0.5 `\
`#> `\
`#> c_ord_ord_edema(1)[1] c_ord_ord_edema(1)[2] c_ord_ord_edema(2)[1] c_ord_ord_edema(2)[2] `\
`#>                 1.042                 1.370                -3.727                -3.761`

We then continue to assess convergence and inspect some trace plots:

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

We can also perform further diagnostics and inspect the auto-correlation
in the MCMC draws of a parameter:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"beta_ord"``, which ``=`` ``"ACF"``, thin ``=`` ``1``)`

![](figure-pbc/plot-mcmc_pp-ACF-1.png)

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"beta_ord"``, which ``=`` ``"ACF"``, thin ``=`` ``10``)`

![](figure-pbc/plot-mcmc_pp-ACF-2.png)

Also the cluster-specific distribution of parameters can be summarized
chain-specific using kernel density plot:

\
`ch`` ``<-`` ``1`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``mcmc_pp``, ``"beta_bin"``, ``"clusters_kerneldensity"``, chain ``=`` ``ch``)`

![](figure-pbc/plot-mcmc_pp-clusters-kde-1.png)![](figure-pbc/plot-mcmc_pp-clusters-kde-2.png)

We also inspect the summary of the fitted model based on the MCMC draws:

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
`#> naY_spiders[1]  52, id=113    0   1   1 0.9360   1     1`\
`#> naY_spiders[2] 188, id=152    0   0   0 0.1485   0     1`\
`#> naY_spiders[3] 399, id=215    0   0   1 0.5970   1     1`\
`#> naY_spiders[4] 683, id=311    0   0   0 0.0915   0     1`\
`#> naY_spiders[5]  771, id=53    0   0   1 0.5800   1     1`\
`#> naY_hepato[1]   52, id=113    0   1   1 0.8940   1     1`\
`#> naY_hepato[2]  188, id=152    0   1   1 0.8945   1     1`\
`#> naY_hepato[3]  399, id=215    0   1   1 0.8425   1     1`\
`#> naY_hepato[4]  641, id=298    0   1   1 0.8365   1     1`\
`#> naY_hepato[5]  683, id=311    0   0   0 0.1885   0     1`\
`#> naY_hepato[6]   771, id=53    0   1   1 0.9735   1     1`\
[`print`](https://rdrr.io/r/base/print.html)`(``mcmc_pp_summary``, which ``=`` ``"clust_param"``, chain ``=`` ``1``:``nchains``)`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Clustering-related parameters:`\
`#>         2.5%    25%   50%   Mean    75%  97.5%`\
`#> Gplus 2.0000 2.0000 2.000 2.0000 2.0000 2.0000`\
`#> e0    1.3893 2.8338 4.012 4.3177 5.3620 9.0986`\
`#> w(1)  0.3069 0.3515 0.377 0.3762 0.3999 0.4447`\
`#> w(2)  0.5553 0.6001 0.623 0.6238 0.6485 0.6931`\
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
`#> e0    1.2020 2.7877 3.9920 4.2779 5.3551 8.9828`\
`#> w(1)  0.3474 0.3937 0.4192 0.4186 0.4423 0.4922`\
`#> w(2)  0.5078 0.5577 0.5808 0.5814 0.6063 0.6526`\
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
`#> e0    1.2724 2.9352 4.1910 4.3952 5.5291 8.8245`\
`#> w(1)  0.3341 0.3733 0.3962 0.3969 0.4201 0.4632`\
`#> w(2)  0.5368 0.5799 0.6038 0.6031 0.6267 0.6659`\
[`print`](https://rdrr.io/r/base/print.html)`(``mcmc_pp_summary``, which ``=`` ``"group_param"``,`\
`      pattern ``=`` ``"beta_num_.*2]$"``, chains ``=`` ``1``:``nchains``)`\
`#> -----------------------------------------------------------------------`\
`#> Chain 1`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Parameters specific for cluster g=1:`\
`#>                         Effect     2.5%      25%     50%     Mean     75%    97.5%`\
`#> beta_num_lbili(1)[2]      time  0.11515  0.16803  0.1950  0.19482  0.2210  0.27011`\
`#> beta_num_lalbumin(1)[2]   time -0.04785 -0.03607 -0.0291 -0.02913 -0.0222 -0.01007`\
`#> `\
`#> Parameters specific for cluster g=2:`\
`#>                         Effect      2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(2)[2]      time  0.006981  0.02743  0.03771  0.03771  0.04784  0.068460`\
`#> beta_num_lalbumin(2)[2]   time -0.023497 -0.01800 -0.01502 -0.01495 -0.01216 -0.005759`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 2`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Parameters specific for cluster g=1:`\
`#>                         Effect     2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(1)[2]      time  0.11482  0.16498  0.18978  0.18952  0.21311  0.262306`\
`#> beta_num_lalbumin(1)[2]   time -0.04186 -0.03092 -0.02463 -0.02485 -0.01901 -0.007888`\
`#> `\
`#> Parameters specific for cluster g=2:`\
`#>                         Effect       2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(2)[2]      time  0.0006242  0.01992  0.03094  0.03142  0.04231  0.064916`\
`#> beta_num_lalbumin(2)[2]   time -0.0256294 -0.01998 -0.01700 -0.01695 -0.01404 -0.008089`\
`#> `\
`#> -----------------------------------------------------------------------`\
`#> Chain 3`\
`#> -----------------------------------------------------------------------`\
`#> `\
`#> Summary of the parameter estimates`\
`#> -----------------------------------------------------------------------`\
`#> Parameters specific for cluster g=1:`\
`#>                         Effect     2.5%     25%      50%     Mean      75%    97.5%`\
`#> beta_num_lbili(1)[2]      time  0.11319  0.1671  0.19124  0.19211  0.21721  0.26947`\
`#> beta_num_lalbumin(1)[2]   time -0.04459 -0.0326 -0.02628 -0.02636 -0.02001 -0.00877`\
`#> `\
`#> Parameters specific for cluster g=2:`\
`#>                         Effect      2.5%      25%      50%     Mean      75%     97.5%`\
`#> beta_num_lbili(2)[2]      time  0.004098  0.02417  0.03530  0.03506  0.04578  0.065554`\
`#> beta_num_lalbumin(2)[2]   time -0.025324 -0.01951 -0.01663 -0.01657 -0.01363 -0.007989`

We classify subjects based on chain `ch =` 1 of the fitted model:

\
`data``[``, ``"Uclustering"``]`` ``<-`` ``mcmc_pp``$``clustering``[`[`as.character`](https://rdrr.io/r/base/character.html)`(``data``$``id``)``, ``ch``]`

We visualize the data and include the classification information:

\
[`layout`](https://rdrr.io/r/graphics/layout.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``, ``2``, ``2``, ``2``, `\
`                ``3``, ``3``, ``4``, ``4``, ``5``, ``5``)``, nrow ``=`` ``2``, byrow ``=`` ``TRUE``)``)`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``0.5``)``)`\
[`plot_num_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"lbili"``, x ``=`` ``"time"``, group ``=`` ``"Uclustering"``, id ``=`` ``"id"``)`\
[`plot_num_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"lalbumin"``, x ``=`` ``"time"``, group ``=`` ``"Uclustering"``, id ``=`` ``"id"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"spiders"``, x ``=`` ``"time"``, group ``=`` ``"Uclustering"``, main ``=`` ``"spiders"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"hepato"``, x ``=`` ``"time"``, group ``=`` ``"Uclustering"``, main ``=`` ``"hepato"``)`\
[`plot_cat_vs_x_grouped`](https://vavrajan.github.io/clustGLMM/reference/plot_cat_vs_x_grouped.md)`(``data``, y ``=`` ``"ord_edema"``, x ``=`` ``"time"``, group ``=`` ``"Uclustering"``, main ``=`` ``"ord_edema"``)`

![](figure-pbc/plot-pbc-vs-time-clustered-1.png)

Finally, we evaluate how the survival curves (beyond 910 days) differ
between the two groups based on the subject classifications:

\
`clustering`` ``<-`` ``data``[``!`[`duplicated`](https://rdrr.io/r/base/duplicated.html)`(``data``$``id``)``,``]`\
`clustering_counts`` ``<-`` `[`table`](https://rdrr.io/r/base/table.html)`(``clustering``$``Uclustering``)`\
`clustering_counts`\
`#> `\
`#>   1   2 `\
`#>  92 168`\
[`prop.table`](https://rdrr.io/r/base/proportions.html)`(``clustering_counts``)`\
`#> `\
`#>      1      2 `\
`#> 0.3538 0.6462`\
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
