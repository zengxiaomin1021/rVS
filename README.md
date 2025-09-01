# rVS

## Purpose

The goal of `rVS` is to provides an implementation of the Vaganov–Shashkin (VS) model (Vaganov et al., 2006; Anchukaitis et al., 2020) and it's simplified verison of VS-Lite model  (Tolwinski-Ward et al., 2011, 2013), which simulate tree-ring width. The package enables fast and easy interaction with the model, and the `R` re-implementation facilitates computationally intensive sensitivity analysis and calibration.

## Installation

### Install Development Version from GitHub

```r
# Install devtools (if not already installed)
install.packages("devtools")

# Install from GitHub
devtools::install_github("zengxiaomin1021/rVS")
```

## Quick Start

Here's a basic usage example:

```r
library("rVS)

# Example 1: Modeling tree-ring width using VS model
output <- VSM_R(T, P, phi, syear,eyear, p)
print(output)

# Example 2: Modeling tree-ring width using VS-Lite model
output<- VSLite(T, P, phi, syear,eyear, p)
print(output)
```

## License

This project is licensed under the GPL-3.


## References

Vaganov, E., Hughes, M., Shashkin, A., 2006. Growth Dynamics of Tree Rings: an Image of Past and Future Environments. Springer-Verlag.

Anchukaitis, K.J., M.N. Evans, Hughes, M.K.,  Vaganov, E., 2020. An interpreted language implementation of the Vaganov-Shashkin tree-ring proxy system model, Dendrochronologia 60, 125677, doi:10.1016/j.dendro.2020.125677.

Tolwinski-Ward, S.E., Evans, M.N., Hughes, M.K., Anchukaitis, K.J., 2011. An efficient forward model of the climate controls on interannual variation in tree-ring width. Clim. Dyn. 36(11-12), 2419-2439, https://doi.org/10.1007/s00382-010-0945-5.

Tolwinski-Ward, S.E., Anchukaitis, K.J., Evans, M.N., 2013. Bayesian parameter estimation and interpretation for an intermediate model of tree-ring width. Clim. Past. 9(4), 1481-1493, https://doi.org/10.5194/cp-9-1481-2013


