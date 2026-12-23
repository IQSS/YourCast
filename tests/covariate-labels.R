library(YourCast)

X <- cbind(income = 1:3, age = 4:6)
rownames(X) <- c("1998", "1999", "2000")
before <- list(a = X, b = X)
after <- list(a = X[, "income", drop = FALSE], b = X)
labels <- YourCast:::list.covariates(after)
stopifnot(identical(labels, list(a = "income", b = c("income", "age"))))

omitted <- YourCast:::find.omitted.cov(labels, YourCast:::list.covariates(before))
stopifnot(identical(omitted$a, "age"), length(omitted$b) == 0)
