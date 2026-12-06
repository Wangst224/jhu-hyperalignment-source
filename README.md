# SMOPRO: Smooth Procrustes Hyperalignment on the Sphere

Smooth Procrustes aligns images to a template with a regularized orthogonal Procrustes map that is pulled toward spatial neighbourhoods on the sphere. The neighbourhoods are defined after a smooth warp of the locations (an area-preserving flow), and the warp is chosen by cross-validation.

This is a research prototype.

## Installation

```r
# install.packages("devtools")
devtools::install_github("Wangst224/smooth-procrustes")
```

## Example

```r
library(SMOPRO)
set.seed(1)

V = 50; n = 40
coords = matrix(rnorm(3 * V), ncol = 3)
coords = coords / sqrt(rowSums(coords^2))                                  # locations on the unit sphere (x, y, z)
X = matrix(rnorm(n * V), n)                                                # subject data (time x locations)
M = X %*% polar(matrix(rnorm(V * V), V)) + 0.1 * matrix(rnorm(n * V), n)  # template

# Build the cross-validated objective, then optimize it over the warp parameters
objective = CV_MSE(X, M, make_splits(nrow(X), K = 5), coords, gamma = 1, delta = 1)
opt = optim(c(0.1, 0.1, 0.1), objective)

warped = warp(coords, opt$par)   # warped locations
```

Three parameters give a rigid rotation; 8, 15, 24, ... give a smooth flow.

`objective` is an ordinary R function of the parameters, so `optim()` can be replaced by any other optimizer, such as `nlminb()` or a function from another package.

## License

MIT
