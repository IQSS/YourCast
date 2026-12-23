library(YourCast)

Z <- cbind(intercept = 1, trend = c(-1, 0, 2))
rownames(Z) <- c("a", "b", "c")
V <- matrix(c(2, 0.5, 0.5, 1), 2)
expected <- diag(Z %*% V %*% t(Z))

env.base <- new.env()
env.base$env.who <- list2env(list(
    whocov = list("11" = Z), who.age.digits = 1, who.cntry.digits = 1,
    who.digit.first = 0
))
actual <- YourCast:::std.MAP(list("1" = V))
stopifnot(isTRUE(all.equal(actual[["11"]], sqrt(expected))))

env.base$verbose <- FALSE
env.base$env.cxc <- list2env(list(D = diag(c(2, 1)), who.mean.age.profile = 0))
env.base$env.who$whoinsampy <- list("11" = matrix(1:3))
env.base$env.who$cntry.vec <- 1
env.base$env.who$age.vec <- 1
env.base$env.who$who.Ha.sigma <- 1
env.base$env.who$who.Ht.sigma <- 1
set.seed(1)
prior <- YourCast:::prior.variance(env.base$env.cxc, N = 3)
expected <- diag(Z %*% solve(env.base$env.cxc$D) %*% t(Z))
stopifnot(isTRUE(all.equal(prior$var.vec, expected)))
