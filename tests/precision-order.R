library(YourCast)

# A three-cycle distinguishes the pivot from its inverse.
W <- matrix(c(2, .2, .1, .2, 6, .3, .1, .3, 4), 3)
theta <- 2
set.seed(23)
draws <- YourCast:::sample.improper.normal(W, theta, 5, verbose = FALSE)
stopifnot(isTRUE(all.equal(draws$covar, solve(theta * W))))

# Sorting the inputs into pivot order should only permute the returned rows.
p <- c(2, 3, 1)
set.seed(23)
sorted <- YourCast:::sample.improper.normal(W[p, p], theta, 5, verbose = FALSE)
stopifnot(isTRUE(all.equal(draws$x[p, ], sorted$x)))
