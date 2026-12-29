library(crawl)

# Two known parameter draws with a common, fixed location error.
y <- cbind(c(0, 2, 1, 3, 5, 4), c(1, 4, 2, 5, 6, 8))
n <- nrow(y)
p <- log(c(0.5, 1.2, 0.8))
q <- log(c(0.5, 0.6, 1.5))
one.draw <- function(par) matrix(c(1, 0, 0, par), nrow = 1)
sim <- structure(list(
    y = y, noObs = numeric(n), delta = rep(1, n), mov.mf = matrix(1, n),
    err.mfX = matrix(1, n), n.errX = 1, n.errY = 0, n.mov = 1,
    driftMod = FALSE, par = p, fixPar = c(p[1], NA, NA), Cmat = diag(3),
    thetaSampList = list(one.draw(p), one.draw(q)),
    Time.name = "time", TimeNum = seq_len(n), time.scale = 1, return_posix = FALSE
), class = "crwSimulator")

# Holding the random numbers fixed isolates the effect of the parameter draw.
set.seed(45)
a <- crwPostIS(sim, thetaSamp = 1)
set.seed(45)
b <- crwPostIS(sim, thetaSamp = 2)
stopifnot(identical(a$par, p), identical(b$par, q),
          !identical(a$alpha.sim, b$alpha.sim))

expected <- crwN2ll(q[-1], sim$fixPar, y, sim$noObs, sim$delta,
                    sim$mov.mf, sim$err.mfX, NULL, n.errX = 1, n.errY = 0,
                    n.mov = 1, driftMod = FALSE, prior = NULL, need.hess = FALSE)
stopifnot(isTRUE(all.equal(b$loglik, -expected / 2)))
