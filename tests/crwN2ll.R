library(crawl)

y <- cbind(c(0, 2, 1, 3, 5, 4), c(1, 4, 2, 5, 6, 8))
n <- nrow(y)
likelihood <- function(theta, activity = NULL, rho = NULL, drift = FALSE) {
    crwN2ll(theta, fixPar = rep(NA_real_, length(theta)),
            y = y, noObs = numeric(n), delta = rep(1, n),
            mov.mf = matrix(1, n), err.mfX = matrix(1, n), err.mfY = NULL,
            rho = rho, activity = activity, n.errX = 1, n.errY = 0,
            n.mov = 1, driftMod = drift, prior = NULL, need.hess = FALSE)
}

theta <- log(c(0.5, 1.2, 0.8))

# Positive and negative correlations imply different errors for this path.
positive <- likelihood(theta, rho = rep(0.6, n))
negative <- likelihood(theta, rho = rep(-0.6, n))
stopifnot(is.finite(positive), is.finite(negative),
          !isTRUE(all.equal(positive, negative)))

# With phi = 1, constant activity a scales sigma^2 by a and beta by 1/a.
a <- 0.5
adjusted <- theta + c(0, log(a) / 2, -log(a))
stopifnot(isTRUE(all.equal(likelihood(c(theta, 0), activity = rep(a, n)),
                           likelihood(adjusted))))

# Both drift parameters follow the activity parameter in a combined model.
drift <- log(c(0.4, 3))
stopifnot(isTRUE(all.equal(
    likelihood(c(theta, 0, drift), activity = rep(a, n), drift = TRUE),
    likelihood(c(adjusted, drift), drift = TRUE))))
