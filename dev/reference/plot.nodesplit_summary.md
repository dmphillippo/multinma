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
#> d_net            1.11 0.43  0.27  0.81  1.09 1.39  2.00     1967     2518    1
#> d_dir            1.06 0.77 -0.38  0.54  1.03 1.55  2.60     3170     2510    1
#> d_ind            1.12 0.53  0.04  0.78  1.11 1.46  2.16     1525     2320    1
#> omega           -0.06 0.92 -1.77 -0.66 -0.08 0.52  1.83     2121     2416    1
#> tau              0.87 0.21  0.55  0.73  0.84 0.98  1.36      963     1407    1
#> tau_consistency  0.84 0.19  0.55  0.70  0.81 0.94  1.26     1246     2328    1
#> 
#> Residual deviance: 54.4 (on 50 data points)
#>                pD: 44.4
#>               DIC: 98.7
#> 
#> Bayesian p-value: 0.94
#> 
#> ------------------------- Node-split Individual counselling vs. No intervention ---- 
#> 
#>                 mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           0.85 0.23  0.42  0.70 0.84 0.99  1.32     1331     2031    1
#> d_dir           0.88 0.25  0.39  0.72 0.87 1.04  1.40     1581     2125    1
#> d_ind           0.59 0.67 -0.67  0.13 0.57 1.02  1.96     1346     1506    1
#> omega           0.29 0.69 -1.10 -0.16 0.30 0.75  1.58     1360     1467    1
#> tau             0.86 0.20  0.55  0.72 0.83 0.97  1.32      932     1769    1
#> tau_consistency 0.84 0.19  0.55  0.70 0.81 0.94  1.26     1246     2328    1
#> 
#> Residual deviance: 54.2 (on 50 data points)
#>                pD: 44.3
#>               DIC: 98.5
#> 
#> Bayesian p-value: 0.65
#> 
#> -------------------------------------- Node-split Self-help vs. No intervention ---- 
#> 
#>                  mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net            0.48 0.39 -0.27  0.22  0.48 0.74  1.26     2072     2670    1
#> d_dir            0.33 0.55 -0.74 -0.01  0.33 0.67  1.43     2829     2674    1
#> d_ind            0.70 0.64 -0.51  0.28  0.68 1.10  2.01     1989     2432    1
#> omega           -0.37 0.84 -2.19 -0.88 -0.35 0.17  1.25     2001     2219    1
#> tau              0.88 0.20  0.56  0.74  0.84 0.98  1.35     1002     1696    1
#> tau_consistency  0.84 0.19  0.55  0.70  0.81 0.94  1.26     1246     2328    1
#> 
#> Residual deviance: 53.7 (on 50 data points)
#>                pD: 44.2
#>               DIC: 97.8
#> 
#> Bayesian p-value: 0.66
#> 
#> ----------------------- Node-split Individual counselling vs. Group counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.26 0.42 -1.10 -0.52 -0.26  0.01  0.56     2961     2984    1
#> d_dir           -0.10 0.49 -1.09 -0.42 -0.11  0.22  0.86     3974     3156    1
#> d_ind           -0.51 0.62 -1.77 -0.91 -0.49 -0.11  0.69     1603     1774    1
#> omega            0.40 0.66 -0.91 -0.03  0.39  0.85  1.71     1804     2110    1
#> tau              0.86 0.19  0.57  0.73  0.84  0.97  1.30     1403     2033    1
#> tau_consistency  0.84 0.19  0.55  0.70  0.81  0.94  1.26     1246     2328    1
#> 
#> Residual deviance: 53.5 (on 50 data points)
#>                pD: 43.9
#>               DIC: 97.5
#> 
#> Bayesian p-value: 0.54
#> 
#> ------------------------------------ Node-split Self-help vs. Group counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.62 0.48 -1.58 -0.93 -0.62 -0.32  0.27     3024     3132 1.00
#> d_dir           -0.60 0.66 -1.94 -1.02 -0.61 -0.18  0.67     3607     3087 1.00
#> d_ind           -0.64 0.69 -2.05 -1.08 -0.63 -0.19  0.69     1728     1798 1.00
#> omega            0.04 0.89 -1.66 -0.56  0.05  0.61  1.89     1957     1912 1.00
#> tau              0.87 0.19  0.56  0.74  0.85  0.98  1.32     1211     1653 1.01
#> tau_consistency  0.84 0.19  0.55  0.70  0.81  0.94  1.26     1246     2328 1.00
#> 
#> Residual deviance: 53.9 (on 50 data points)
#>                pD: 44.2
#>               DIC: 98
#> 
#> Bayesian p-value: 0.96
#> 
#> ------------------------------- Node-split Self-help vs. Individual counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.36 0.41 -1.17 -0.63 -0.36 -0.09  0.43     2568     2672    1
#> d_dir            0.07 0.65 -1.21 -0.35  0.07  0.51  1.37     3569     3242    1
#> d_ind           -0.62 0.52 -1.70 -0.95 -0.61 -0.29  0.40     1612     2084    1
#> omega            0.70 0.81 -0.90  0.16  0.68  1.22  2.32     2253     2326    1
#> tau              0.85 0.19  0.55  0.71  0.83  0.97  1.29     1036     1699    1
#> tau_consistency  0.84 0.19  0.55  0.70  0.81  0.94  1.26     1246     2328    1
#> 
#> Residual deviance: 53.9 (on 50 data points)
#>                pD: 44.1
#>               DIC: 98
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
