# Plots of node-splitting models

Produce summary plots of node-splitting models

## Usage

``` r
# S3 method for class 'nodesplit_summary'
plot(
  x,
  ...,
  pars = "d",
  stat = "dens_overlay",
  orientation = c("horizontal", "vertical", "y", "x"),
  ref_line = NA_real_
)
```

## Arguments

- x:

  A `nodesplit_summary` object.

- ...:

  Additional arguments passed on to the underlying `ggdist` plot stat,
  see Details.

- pars:

  Character vector specifying the parameters to include in the plot,
  choices include `"d"` for the direct, indirect, and network estimates
  of relative effects, `"omega"` for the inconsistency factor, and
  `"tau"` for heterogeneity standard deviation in random effects models.
  Default is `"d"`.

- stat:

  Character string specifying the `ggdist` plot stat to use. The default
  `"dens_overlay"` is a special case, producing an overlaid density
  plot.

- orientation:

  Whether the `ggdist` geom is drawn horizontally (`"horizontal"`) or
  vertically (`"vertical"`), default `"horizontal"`.

- ref_line:

  Numeric vector of positions for reference lines, by default no
  reference lines are drawn.

## Value

A `ggplot` object.

## Details

Plotting is handled by
[ggplot2](https://ggplot2.tidyverse.org/reference/ggplot2-package.html)
and the stats and geoms provided in the
[ggdist](https://mjskay.github.io/ggdist/reference/ggdist-package.html)
package. As a result, the output is very flexible. Any plotting stats
provided by `ggdist` may be used, via the argument `stat`. The default
`"dens_overlay"` is a special exception, which uses
[`ggplot2::geom_density()`](https://ggplot2.tidyverse.org/reference/geom_density.html),
to plot overlaid densities. Additional arguments in `...` are passed to
the `ggdist` stat, to customise the output.

Alternative stats can be specified to produce different summaries. For
example, specify `stat = "[half]eye"` to produce (half) eye plots, or
`stat = "pointinterval"` to produce point estimates and credible
intervals.

A full list of options and examples is found in the `ggdist` vignette
[`vignette("slabinterval", package = "ggdist")`](https://mjskay.github.io/ggdist/articles/slabinterval.html).

A `ggplot` object is returned which can be further modified through the
usual
[ggplot2](https://ggplot2.tidyverse.org/reference/ggplot2-package.html)
functions to add further aesthetics, geoms, themes, etc.

## See also

[`summary.nma_nodesplit_df()`](https://dmphillippo.github.io/multinma/dev/reference/summary.nma_nodesplit_df.md)

## Examples

``` r
# \donttest{
# Run smoking node-splitting example if not already available
if (!exists("smk_fit_RE_nodesplit")) example("example_smk_nodesplit", run.donttest = TRUE)
# }
# \donttest{
# Summarise the node-splitting results
(smk_nodesplit_summary <- summary(smk_fit_RE_nodesplit))
#> Node-splitting models fitted for 6 comparisons.
#> 
#> ------------------------------ Node-split Group counselling vs. No intervention ---- 
#> 
#>                  mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net            1.10 0.44  0.23  0.82  1.10 1.38  1.99     1772     2133    1
#> d_dir            1.05 0.75 -0.33  0.56  1.03 1.52  2.63     3172     2607    1
#> d_ind            1.12 0.54  0.05  0.78  1.13 1.47  2.18     1516     1826    1
#> omega           -0.07 0.88 -1.72 -0.65 -0.10 0.49  1.75     2114     2226    1
#> tau              0.87 0.20  0.56  0.73  0.84 0.99  1.34     1005     1936    1
#> tau_consistency  0.84 0.19  0.55  0.71  0.82 0.95  1.27     1210     1979    1
#> 
#> Residual deviance: 54 (on 50 data points)
#>                pD: 44.3
#>               DIC: 98.3
#> 
#> Bayesian p-value: 0.9
#> 
#> ------------------------- Node-split Individual counselling vs. No intervention ---- 
#> 
#>                 mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           0.85 0.25  0.38  0.68 0.84 1.01  1.36     1130     1796    1
#> d_dir           0.88 0.25  0.40  0.71 0.88 1.04  1.39     1555     2434    1
#> d_ind           0.55 0.68 -0.73  0.11 0.54 0.98  1.97     1114     1424    1
#> omega           0.32 0.70 -1.10 -0.13 0.34 0.78  1.65      974     1471    1
#> tau             0.85 0.20  0.55  0.71 0.82 0.95  1.32      943     1329    1
#> tau_consistency 0.84 0.19  0.55  0.71 0.82 0.95  1.27     1210     1979    1
#> 
#> Residual deviance: 54.7 (on 50 data points)
#>                pD: 44.4
#>               DIC: 99.1
#> 
#> Bayesian p-value: 0.62
#> 
#> -------------------------------------- Node-split Self-help vs. No intervention ---- 
#> 
#>                  mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net            0.50 0.41 -0.28  0.23  0.48 0.75  1.39     1550     1387    1
#> d_dir            0.33 0.55 -0.76 -0.01  0.32 0.67  1.43     3916     2487    1
#> d_ind            0.70 0.61 -0.51  0.30  0.69 1.08  1.98     2772     2660    1
#> omega           -0.37 0.83 -2.00 -0.91 -0.37 0.17  1.25     2873     2541    1
#> tau              0.87 0.19  0.56  0.73  0.84 0.98  1.31     1450     1893    1
#> tau_consistency  0.84 0.19  0.55  0.71  0.82 0.95  1.27     1210     1979    1
#> 
#> Residual deviance: 53.8 (on 50 data points)
#>                pD: 44.1
#>               DIC: 97.9
#> 
#> Bayesian p-value: 0.65
#> 
#> ----------------------- Node-split Individual counselling vs. Group counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.25 0.42 -1.09 -0.53 -0.25  0.02  0.60     2663     2552    1
#> d_dir           -0.11 0.49 -1.09 -0.43 -0.10  0.21  0.82     3523     3128    1
#> d_ind           -0.52 0.61 -1.73 -0.92 -0.52 -0.13  0.71     1705     1790    1
#> omega            0.41 0.69 -0.94 -0.04  0.41  0.85  1.81     1813     2011    1
#> tau              0.85 0.19  0.55  0.72  0.83  0.96  1.29     1278     1542    1
#> tau_consistency  0.84 0.19  0.55  0.71  0.82  0.95  1.27     1210     1979    1
#> 
#> Residual deviance: 54.4 (on 50 data points)
#>                pD: 44.6
#>               DIC: 99
#> 
#> Bayesian p-value: 0.53
#> 
#> ------------------------------------ Node-split Self-help vs. Group counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.60 0.49 -1.59 -0.93 -0.60 -0.28  0.38     2998     2731    1
#> d_dir           -0.62 0.68 -1.95 -1.05 -0.62 -0.18  0.72     3655     3006    1
#> d_ind           -0.62 0.70 -2.02 -1.07 -0.61 -0.16  0.73     1856     2008    1
#> omega            0.00 0.91 -1.78 -0.59 -0.01  0.59  1.86     1960     2265    1
#> tau              0.88 0.21  0.57  0.74  0.85  0.99  1.36      889     1463    1
#> tau_consistency  0.84 0.19  0.55  0.71  0.82  0.95  1.27     1210     1979    1
#> 
#> Residual deviance: 54.1 (on 50 data points)
#>                pD: 44.4
#>               DIC: 98.6
#> 
#> Bayesian p-value: 0.98
#> 
#> ------------------------------- Node-split Self-help vs. Individual counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.35 0.42 -1.22 -0.62 -0.36 -0.08  0.49     2209     2168    1
#> d_dir            0.06 0.66 -1.22 -0.36  0.06  0.50  1.34     3019     3111    1
#> d_ind           -0.63 0.52 -1.64 -0.97 -0.62 -0.28  0.37     1933     2549    1
#> omega            0.69 0.83 -0.91  0.17  0.69  1.22  2.32     1989     2274    1
#> tau              0.85 0.19  0.56  0.72  0.83  0.96  1.28     1049     1828    1
#> tau_consistency  0.84 0.19  0.55  0.71  0.82  0.95  1.27     1210     1979    1
#> 
#> Residual deviance: 53.7 (on 50 data points)
#>                pD: 44
#>               DIC: 97.8
#> 
#> Bayesian p-value: 0.37

# Plot the node-splitting results
plot(smk_nodesplit_summary)


# Plot the inconsistency factors instead, change the plot stat to half-eye,
# and add a reference line at 0
plot(smk_nodesplit_summary, pars = "omega", stat = "halfeye", ref_line = 0)


# Plot a comparison of the heterogeneity under the node-split models vs.
# the consistency model
plot(smk_nodesplit_summary, pars = "tau")

# }
```
