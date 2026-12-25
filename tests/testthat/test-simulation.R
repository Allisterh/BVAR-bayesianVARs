test_that("bvar_sim() uses supplied factor log-variances", {
  n <- 20L
  idivol <- matrix(-200, n, 3) # idiosyncratic errors are practically zero
  facvol <- matrix(seq(-1, 1, length.out = n), n, 1)
  sim <- bvar_sim(lags = 0L, factor_idivol = idivol, factor_facvol = facvol)
  expect_identical(sim$idivol, idivol)
  expect_identical(sim$facvol, facvol)
  expect_null(sim$idipara)
  expect_null(sim$facpara)
  expect_equal(unname(sim$y), unname(t(tcrossprod(sim$facload, sim$fac))))
})

test_that("bvar_sim() scales errors according to supplied log-variances", {
  Dvol <- matrix(-1, 20, 3)
  U <- diag(3)
  U[1, 2] <- 0.5
  set.seed(1)
  sim1 <- bvar_sim(lags = 0L, sigma_type = "cholesky", cholesky_U = U,
                   cholesky_Dvol = Dvol)
  set.seed(1)
  sim2 <- bvar_sim(lags = 0L, sigma_type = "cholesky", cholesky_U = U,
                   cholesky_Dvol = Dvol + 2*log(2))
  expect_identical(sim1$Dvol, Dvol)
  expect_null(sim1$Dpara)
  expect_equal(sim2$y, 2*sim1$y)
})

test_that("bvar_sim() simulates log-variances that are not supplied", {
  sim <- bvar_sim(factor_idivol = matrix(-2, 20, 3))
  expect_identical(dim(sim$y), c(20L, 3L))
  expect_identical(dim(sim$facvol), c(20L, 1L))
  expect_false(is.null(sim$facpara))

  expect_no_error(bvar_sim(factor_factors = 0L, factor_idivol = matrix(-2, 20, 3)))
})

test_that("bvar_sim() rejects invalid log-variances", {
  vol <- matrix(-2, 20, 3)
  expect_error(bvar_sim(n = 10L, factor_idivol = vol), "dimension")
  expect_error(bvar_sim(factor_idivol = vol, factor_facvol = vol), "dimension")
  expect_error(bvar_sim(factor_facvol = rep(0, 20)), "dimension")
  expect_error(bvar_sim(factor_idivol = replace(vol, 1, NA)), "missing")
  expect_error(bvar_sim(factor_idivol = vol, factor_idipara = vol), "not both")
  expect_error(bvar_sim(factor_facvol = vol[, 1, drop = FALSE],
                        factor_facpara = matrix(c(0.9, 0.1), 1)), "not both")
  expect_error(bvar_sim(sigma_type = "cholesky", cholesky_Dvol = vol,
                        cholesky_Dpara = c(-10, 0.9, 0.1)), "not both")
})

test_that("bvar_sim() uses supplied factors", {
  n <- 20L
  fac <- cbind(sin(1:n), cos(1:n))
  facload <- matrix(c(1, 0.5, -0.5, 0, 1, 2), 3, 2)
  # idiosyncratic errors are practically zero
  sim <- bvar_sim(lags = 0L, factor_factors = 2L, factor_facload = facload,
                  factor_idivol = matrix(-200, n, 3), factor_fac = fac)
  expect_equal(unname(sim$y), fac %*% t(facload))
  expect_identical(sim$fac, t(fac))
  expect_null(sim$facvol)
  expect_null(sim$facvol0)
  expect_null(sim$facpara)

  # idiosyncratic log-variances are simulated if not supplied
  sim <- bvar_sim(factor_fac = fac[, 1, drop = FALSE])
  expect_identical(dim(sim$y), c(n, 3L))
  expect_identical(dim(sim$idivol), c(n, 3L))
})

test_that("bvar_sim() rejects invalid factors", {
  fac <- matrix(0, 20, 1)
  expect_error(bvar_sim(factor_fac = t(fac)), "dimension")
  expect_error(bvar_sim(n = 10L, factor_fac = fac), "dimension")
  expect_error(bvar_sim(factor_fac = fac, factor_facvol = fac), "must not")
  expect_error(bvar_sim(factor_fac = fac, factor_facpara = matrix(c(0.9, 0.1), 1)),
               "must not")
})
