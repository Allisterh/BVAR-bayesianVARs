#' Simulate data from a VAR model
#'
#' `bvarsim()` generates simulated data from a VAR model.
#'
#' @param n positive integer indicating the length of the series to be
#'   generated. If omitted and log-variances or factors are supplied via
#'   `factor_idivol`, `factor_facvol`, `factor_fac` or `cholesky_Dvol`, `n` is
#'   set to their number of rows.
#' @param series positive integer greater or equal to 2 indicating the number
#'   of time-series.
#' @param lags integer greater or equal to zero indicating the order of the VAR,
#'   i.e. number of lags.
#' @param stable logical indicating whether it should be simulated from a stable
#'   VAR process.
#' @param PHI *Optional* matrix of coefficients. Must have exactly `series`
#'   columns, and `series*lags+trend+season` (`intercept=FALSE`) or
#'   `series*lags+intercept+trend+(season-1L)*(!isFALSE(season))`
#'   (`intercept=TRUE`) rows. If `stable=TRUE`, the stable criterion must be
#'   fulfilled. If omitted, the coefficients matrix is randomly generated.
#' @param intercept logical indicating whether to include a constant term.
#' @param trend logical indicating whether to include a trend term.
#' @param season Either `season=FALSE` and no season term is included, or a
#'   positive integer indicating the frequency of the seasonal dummies.
#' @param y_init *Optional* `series` times `lags` matrix with the initial
#'   observations. If omitted, the initial observations are set to the
#'   unconditional mean, if possible, or set to zero else.
#' @param heteroskedastic logical indicating whether the error term is featuring
#'   stochastic volatility. Has no effect on log-variances that are supplied via
#'   `factor_idivol`, `factor_facvol` or `cholesky_Dvol`.
#' @param sigma_type character, either `"factor"` or `"cholesky"`, indicating
#'   the specification of the error term.
#' @param factor_factors integer greater or equal to zero indicating the number
#'   of factors if `sigma_type = "factor"`.
#' @param factor_facload Either a matrix of dimension `series` times
#'   `factor_factors` or one of the keywords `"sparse"` or `"dense"`. See
#'   [factorstochvol::fsvsim()]. Only relevant if `sigma_type = "factor"`.
#' @param factor_idipara *Optional* matrix of idiosyncratic SV parameters, if
#'   `sigma_type="factor"`. If omitted, values are generated. See
#'   [factorstochvol::fsvsim()]. If `heteroskedastic=FALSE` the idiosyncratic
#'   erros will be iid Gaussian with zero mean and variance
#'   `exp(factor_idipara[,1])` (columns 2 and 3 will then be ignored).
#' @param factor_facpara *Optional* matrix of factor SV parameters. If omitted,
#'   values are generated. See [factorstochvol::fsvsim()]. Only relevant if
#'   `sigma_type="factor"` AND `factor_factors>0`!
#' @param cholesky_U *Optional* `series` times `series` upper triangular matrix
#'   with ones on the diagonal indicating the contemporaneous coefficients if
#'   `sigma_type="cholesky"`.
#' @param cholesky_Dpara *Optional* matrix of SV parameters for the "structural"
#'   errors if `sigma_type="cholesky"`. Must have exactly three columns and
#'   `series` rows. A vector of length 3 will be recycled accordingly. The first
#'   column refers to the mean, the second to the persistence, and the third to
#'   the vola of the log-variances of the "structural" errors. If omitted,
#'   values are generated. If `heteroskedastic=FALSE`, the "structural" errors
#'   will be iid Gaussian with zero mean and variance `exp(choleksy_Dpara[,1])`
#'   (columns 2 and 3 will then be ignored).
#' @param factor_idivol *Optional* `n` times `series` matrix of idiosyncratic
#'   log-variances, if `sigma_type="factor"`. If supplied, the idiosyncratic
#'   log-variances are not simulated and `factor_idipara` must not be specified.
#' @param factor_facvol *Optional* `n` times `factor_factors` matrix of factor
#'   log-variances, if `sigma_type="factor"`. If supplied, the factor
#'   log-variances are not simulated and `factor_facpara` must not be specified.
#' @param cholesky_Dvol *Optional* `n` times `series` matrix of log-variances of
#'   the "structural" errors, if `sigma_type="cholesky"`. If supplied, the
#'   log-variances are not simulated and `cholesky_Dpara` must not be specified.
#' @param factor_fac *Optional* `n` times `factor_factors` matrix of factors, if
#'   `sigma_type="factor"`. If supplied, neither the factors nor their
#'   log-variances are simulated, and `factor_facvol` and `factor_facpara` must
#'   not be specified. Note that the returned `fac` is the transpose, i.e. of
#'   dimension `factor_factors` times `n`.
#'
#' @returns An object of type `bayesianVARs_bvarsim`, a list containing the
#'   following objects:
#'  * `y`: The simulated data.
#'  * `y_init`: The initial observations that were used to generate the data.
#'  * `PHI`: The matrix of coefficients.
#'
#'   If `sigma_type="factor"`, the list additionally contains:
#'  * `fac`: The `n` times `factor_factors` matrix of factors.
#'  * `facload`: The factor loadings matrix.
#'  * `facvol`: Latent factor log-variances of the error term.
#'  * `facvol0`: Initial factor log-variance.
#'  * `facpara`: The parameters of the factor volatility processes.
#'  * `idivol`: Latent idiosyncratic log-variances of the error term.
#'  * `idivol0`: Initial idiosyncratic log-variance.
#'  * `idipara`: The parameters of the idiosyncratic volatility processes.
#'
#'   If `sigma_type="cholesky"` the list additionally contains:
#'  * `Dvol`: Latent log-variances of the "structural" error term.
#'  * `Dvol0`: Initial log-variance.
#'  * `Dpara`: The parameters of the volatility processes related to the "structural" error term.
#'
#'   Parameters and initial values of volatility processes are not returned for
#'   log-variances that were supplied by the user. If `factor_fac` was supplied,
#'   `facvol`, `facvol0` and `facpara` are not returned.
#'
#' @export
#'
#' @examples
#' sim <- bvar_sim()
#'
#' # Supply the log-variances instead of the parameters of the SV processes
#' idivol <- matrix(-2, 100, 3)
#' facvol <- matrix(rep(c(-1, 1), each = 50), 100, 1)
#' sim2 <- bvar_sim(factor_idivol = idivol, factor_facvol = facvol)
#'
#' # Supply the factors
#' sim3 <- bvar_sim(factor_fac = matrix(rnorm(100), 100, 1))
bvar_sim <- function(n = 200L, series = 3L, lags = 1L, stable = TRUE, PHI = NULL, 
                     intercept = FALSE, trend = FALSE, season = FALSE,  y_init = NULL,
                     heteroskedastic = TRUE, sigma_type = c("factor", "cholesky"),
                     factor_factors = 1L, factor_facload = "sparse", factor_idipara,
                     factor_facpara, cholesky_U = NULL,
                     cholesky_Dpara = NULL, factor_idivol = NULL,
                     factor_facvol = NULL, cholesky_Dvol = NULL,
                     factor_fac = NULL) {
  if(series < 2L) stop("'series' must be an integer greater than or equal to 2!")
  cnY <- paste0("y", 1:series)
  sigma_type <- sigma_type[1]
  # user-supplied latent states (log-variances and factors)
  latent <- if(sigma_type == "factor") {
    list(factor_idivol = factor_idivol, factor_facvol = factor_facvol,
         factor_fac = factor_fac)
  } else {
    list(cholesky_Dvol = cholesky_Dvol)
  }
  latent <- latent[!vapply(latent, is.null, logical(1))]
  if(missing(n) && length(latent) > 0L) n <- NROW(latent[[1]])
  for(v in names(latent)) {
    nc <- if(v %in% c("factor_facvol", "factor_fac")) factor_factors else series
    if(!is.matrix(latent[[v]]) || !is.numeric(latent[[v]]) ||
       any(dim(latent[[v]]) != c(n, nc)) || any(!is.finite(latent[[v]]))) {
      stop("'", v, "' must be a numeric matrix of dimension c(", n, ",", nc,
           ") without missing or infinite values!")
    }
  }
  if(!is.null(latent[["factor_idivol"]]) && !missing(factor_idipara)) {
    stop("Supply either 'factor_idivol' or 'factor_idipara', not both!")
  }
  if(!is.null(latent[["factor_facvol"]]) && !missing(factor_facpara)) {
    stop("Supply either 'factor_facvol' or 'factor_facpara', not both!")
  }
  if(!is.null(latent[["factor_fac"]]) &&
     (!is.null(factor_facvol) || !missing(factor_facpara))) {
    stop("If 'factor_fac' is supplied, 'factor_facvol' and 'factor_facpara' must not be specified!")
  }
  if(!is.null(latent[["cholesky_Dvol"]]) && !is.null(cholesky_Dpara)) {
    stop("Supply either 'cholesky_Dvol' or 'cholesky_Dpara', not both!")
  }
  remainingseasons <- if(!base::isFALSE(season)) season - intercept else season
  K <- as.integer(lags*series+intercept+trend+remainingseasons)
  lags <- as.integer(lags)
  series <- as.integer(series)
  if(is.null(PHI)) {
    PHI <- matrix(0, K, series)
    if(lags>0) {
      upper <- upper.tri(matrix(0, series, series))
      lower <- lower.tri(matrix(0, series, series))
      od <- rep(FALSE, series^2)
      od[upper | lower] <- TRUE
      nod <- sum(od)
      od_sparseness <- 0.99
      diag_denseness <- 0.8
      for(rep in seq_len(1000L)) {
        for(l in seq_len(lags)) {
          diag(PHI[(series*(l-1L)+1L):(l*series),]) <- rnorm(series, mean = 0.3/l^2, sd = .3/l^2)*rbinom(series, 1, diag_denseness)
          PHI[(series*(l-1L)+1L):(l*series),][od] <- rnorm(nod, sd = .3/l^2)*rbinom(nod, 1, 1-od_sparseness)
        }
        comp <- get_companion(PHI[1:(lags*series),], lags)
        if(max(Mod(eigen(comp, only.values = TRUE)[["values"]]))<1) {
          break
        } 
      }
      if(max(Mod(eigen(comp, only.values = TRUE)[["values"]]))>=1 & stable) {
        stop("'stable=TRUE', however, could not find stable coefs!")
      }
    }
    if(intercept) {
      PHI[lags*series + 1L,] <- seq(0.5, 0, length.out = series)*sample(c(-1,1), series, replace = TRUE)
    }
    if(trend) {
      PHI[lags*series+intercept + 1L,] <- seq(0, 0.5, length.out = series)*sample(c(-1,1), series, replace = TRUE)
    }
    if(!base::isFALSE(season)) {
      PHI[(nrow(PHI)-remainingseasons + 1L):nrow(PHI),] <- runif(series*remainingseasons, -1, 1)*sample(c(-1,1), series*remainingseasons, replace = TRUE)
    }
  } else {
    dimPHI <- dim(PHI)
    if(!identical(dimPHI, c(K, series))) {
      stop("'dim(PHI)='", dimPHI, ". Expected: c(", K, ",", series, "). ")
    }
    if(lags>0){
      comp <- get_companion(PHI[1:(lags*series),], lags)
      if(max(Mod(eigen(comp, only.values = TRUE)[["values"]]))>=1 & stable) {
        stop("'stable=TRUE', however supplied 'PHI' does not fulfill stable criterion!")
      } 
    }
  }
  cnPHI <- character()
  if(lags>0) {
    cnPHI <- paste0(rep(paste0(cnY,".l"),lags), rep(1:lags, each = series))  
  }
  if(intercept) {
    cnPHI <- c(cnPHI, "intercept")
  }
  if(trend) {
    cnPHI <- c(cnPHI, "trend")
  }
  if(!base::isFALSE(season)) {
    cnPHI <- c(cnPHI, paste0("s", 1:season))
    cnPHI <- head(cnPHI, K)
  }
  rownames(PHI) <- cnPHI
  colnames(PHI) <- cnY
  if(sigma_type == "factor") {
    if(identical(factor_facload, "sparse")) {
      if(factor_factors == 0L) {
        factor_facload <- "dense" # no loadings to simulate, avoids crash in fsvsim()
      } else if(series < factor_factors + 2L) {
        stop("'factor_facload=\"sparse\"' requires 'series >= factor_factors + 2'. Use \"dense\" or supply a matrix!")
      }
    }
    fsv <- factorstochvol::fsvsim(n = n, series = series, factors = factor_factors,
                                  facload = factor_facload, idipara = factor_idipara,
                                  facpara = factor_facpara, 
                                  heteroskedastic = rep(heteroskedastic, series + factor_factors))
    if(length(latent) > 0L) {
      # fsvsim() cannot condition on latent states: replace them and redraw
      if(!is.null(factor_idivol)) {
        fsv[["idivol"]] <- factor_idivol
        fsv[["idivol0"]] <- fsv[["idipara"]] <- NULL
      }
      if(!is.null(factor_facvol)) {
        fsv[["facvol"]] <- factor_facvol
        fsv[["facvol0"]] <- fsv[["facpara"]] <- NULL
      }
      if(is.null(factor_fac)) {
        fac <- draw_from_logvar(fsv[["facvol"]])
      } else {
        fac <- factor_fac
        fsv[["facvol"]] <- fsv[["facvol0"]] <- fsv[["facpara"]] <- NULL
      }
      fsv[["fac"]] <- t(fac)
      fsv[["y"]] <- fac %*% t(fsv[["facload"]]) + draw_from_logvar(fsv[["idivol"]])
    }
    resi <- fsv[["y"]]
  } else if (sigma_type == "cholesky") {
    if(is.null(cholesky_U)) {
      nU <- 0.5*series*(series-1L)
      U <- diag(series)
      U[upper.tri(U)] <- rnorm(nU, 0, 0.2) * rbinom(nU, 1, 0.1)
    } else {
      if(!identical(dim(cholesky_U), c(series, series))) {
        stop("'dim(cholesky_U)'=", dim(cholesky_U), "; expected c(", series, ",", series,") !")
      }
      if(any(cholesky_U[lower.tri(cholesky_U)]!=0) | any(diag(cholesky_U)!=1)) {
        stop("'cholesky_U' must be an upper triangular matrix with ones on the diagonal!")
      }
      U <- cholesky_U
    }
    if(!is.null(cholesky_Dvol)) {
      fsv <- list(y = draw_from_logvar(cholesky_Dvol), idivol = cholesky_Dvol)
    } else {
      if(is.null(cholesky_Dpara)) {
        Dpara <- cbind(-10, runif(series, 0.85,0.98), runif(series, .1,.3))
      } else {
        if(length(cholesky_Dpara) == 3L) {
          Dpara <- matrix(cholesky_Dpara, series, 3, byrow = TRUE)
        } else if (is.matrix(cholesky_Dpara)) {
          if(!identical(dim(cholesky_Dpara), c(series, 3L))) {
            stop("'cholesky_Dpara' must either be of length 3, or a matrix of dimension c(series,3L)!")
          }
          Dpara <- cholesky_Dpara        
        } else {
          stop("'cholesky_Dpara' is of wrong dimensions!")
        }
      }
      if(heteroskedastic) {
        if(any(abs(Dpara[,2])>=1)) {
          stop("All entries of the 2. column of 'cholesky_Dpara' have to be smaller than 1 in absolute values!")
        }
        if(any(Dpara[,3]<=0)) {
          stop("All entries of the 3. column of 'cholesky_Dpara' have to be greater than 0!")
        }
      }
      colnames(Dpara) <- c("mu", "phi", "sigma")
      fsv <- factorstochvol::fsvsim(n = n, series = series, factors = 0L,
                                    idipara = Dpara, heteroskedastic = rep(heteroskedastic, series))
    }
    resi <- t(backsolve(U, t(fsv[["y"]]), transpose = TRUE))
  } else {
    stop("'sigma_type' ", sigma_type, " does not exist!")
  }
  
  if(is.null(y_init)) {
    y_init <- matrix(0L, series, lags)
    if(stable & intercept & lags > 0L) {
      tosolve <- diag(series)
      for(l in seq_len(lags)) {
        tosolve <- tosolve - PHI[(series*(l-1L)+1L):(l*series),]
      }
      y_init <- matrix(as.vector(solve(t(tosolve), PHI[lags*series+1L,])), series, lags)
    }  
  } else {
    if(!identical(dim(y_init), c(series, lags)) | !is.numeric(y_init)) {
      stop("'y_init', if supplied, must be of dimension c(", series, ",", lags , ")!")
    }
  }
  
  theseason <- 1L
  y_lags <- y_init
  y <- matrix(as.numeric(NA), n, series)
  for(tidx in seq_len(n)) {
    y[tidx,] <- resi[tidx,] 
    if(lags>0){
      y[tidx,] <- y[tidx,] + as.vector(y_lags)%*%PHI[1:(series*lags),] 
    }
    if(intercept) {
      y[tidx,] <- y[tidx,] + PHI[(series*lags)+1L,]
    }
    if(trend) {
      y[tidx,] <- y[tidx,] + tidx*PHI[(series*lags)+intercept+1L,]
    }
    if(!base::isFALSE(season)) {
      if(theseason>season) {
        theseason <- 1L
      }
      if(!intercept | theseason != season) {
        y[tidx,] <- y[tidx,] + tail(PHI, remainingseasons)[theseason,] 
      }
      theseason <- theseason + 1L
    }
    if(lags>1){
      y_lags[,2:lags] <- y_lags[,1:(lags-1L)]
    } 
    if(lags>0L) {
      y_lags[,1] <- y[tidx,]
    }
  }
  colnames(y) <- cnY
  res <- list()
  res[["y"]] <- y
  res[["y_init"]] <- y_init
  res[["PHI"]] <- PHI
  if(sigma_type == "factor") {
    res[["fac"]] <- t(fsv[["fac"]])
    res[["facload"]] <- fsv[["facload"]]
    res[["facvol"]] <- fsv[["facvol"]]
    res[["facvol0"]] <- fsv[["facvol0"]]
    res[["facpara"]] <- fsv[["facpara"]]
    res[["idivol"]] <- fsv[["idivol"]]
    res[["idivol0"]] <- fsv[["idivol0"]]
    res[["idipara"]] <- fsv[["idipara"]]
  }
  if(sigma_type == "cholesky") {
    res[["Dpara"]] <- fsv[["idipara"]]
    res[["Dvol"]] <- fsv[["idivol"]]
    res[["Dvol0"]] <- fsv[["idivol0"]]
    res[["U"]] <- U
  }
  class(res) <- "bayesianVARs_bvarsim"
  res
}

# n times k matrix of independent N(0, exp(logvar)) draws
draw_from_logvar <- function(logvar) {
  matrix(rnorm(length(logvar)), nrow(logvar), ncol(logvar)) * exp(logvar/2)
}
