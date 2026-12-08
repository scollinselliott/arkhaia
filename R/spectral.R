#' Least Squares Spectral Analysis (LSSA)
#'
#' Performs a simple least squares fitting to time indexed data of the form \eqn{x(t) = \beta_{0} + \sum_{i =1}^n \beta_{1i} \cos (2 \pi f t) + \beta_{2i} \sin(2 \pi f t)}, using a range of potential frequencies \insertCite{vanicek_approximate_1969,vanicek_further_1971}{arkhaia}. Intercept may be ommitted. 
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object.
#' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
#' @param intercept Whether to include the intercept. Default is \code{TRUE}.
#' @param type Type of output. Can be either \code{"frequency"} (the default) or \code{"period"}.
#' 
#' @examples
#' t_ <- runif(100, 0, 100)
#' y <- 5 * sin(0.1 * t_) - 2.3 * cos(0.3 * t_ + 1)
#' dat <- time_series(t = t_, x = y)
#' LSSA(dat)
#' 
#' @returns A data frame containing the power and residual sum of squares for each frequency, as well as coefficients.
#' 
#' @references
#'   \insertAllCited{}
#' 
#' @importFrom Rdpack reprompt
#' @export
LSSA <- function(x, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, type = "frequency") {
    UseMethod("LSSA")
}

#' @rdname LSSA
#' @export
LSSA.time_series <- function(x, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, type = "frequency") {
  if (nlevels(x[,3]) > 1) {
    warning("More than one variate in time series. Pooling observations.")
  }

  if (isTRUE(intercept)) {
      intrcpt <- 1
  } else if (isFALSE(intercept)) {
      intrcpt <- 0
  } else (
    stop('intercept must be TRUE or FALSE')
  )

  P <- LSSA_arma(as.matrix(x[,1:2]), freqs, intrcpt)

  if (type == "frequency") {
    out <- data.frame(freqs = freqs, power = P[,1], rss = P[,2], coef_cos = P[,3], coef_sin = P[,4], coef_const = P[,5])
  } else if (type == "period") {
    out <- data.frame(period = 1/freqs, power = P[,1], rss = P[,2], coef_cos = P[,3], coef_sin = P[,4], coef_const = P[,5])
  } else {
    stop('type must be "frequency" or "period"')
  }
  return(out)
}



#' Least Squares Spectral Analysis via Lowest Frequency Iteration (LSSA-LFI)
#'
#' Performs a simple least squares fitting to time indexed data of the form  \eqn{x(t) = \beta_{0} + \sum_{i =1}^n \beta_{1i} \cos (2 \pi f t) + \beta_{2i} \sin(2 \pi f t)}, using an input of frequencies (see \code{\link[arkhaia]{LSSA}}). In a lowest frequency iteration (LFI), the lowest frequency peak (not the highest powered frequency) is chosen for regression, up to a chosen number of iterations. Intercept may be ommitted. The lowest frequency is equivalent to the longest period.
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object with only one variate.
#' @param subset Whether to subset a multivariate time_series input to fit just one variate. Default is \code{NULL}.
#' @param n_iter The number of iterations to run. Default is 1.
#' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
#' @param intercept Whether to include the intercept. Default is \code{TRUE}.
#' @param AIC If \code{TRUE}, only the result that has yeilded the lowest AIC is given \insertCite{akaike_information_1973}{arkhaia}. Default is \code{FALSE}.
#' @param quiet Whether to suppress warning messages. Default is \code{FALSE}.
#' @returns A list containing:
#' \itemize{
#'  \item A list of the coefficients for each iteration (the intercept is included in the first iteration).
#'  \item A vector of the frequencies.
#'  \item The residual sum of squares (RSS) after each iteration (decreasing).
#'  \item The AIC upon each iteration. (If the parameter AIC is \code{TRUE}, this will stop at the lowest AIC value produced by the frequencies tested).
#' }
#' 
#' @references
#'   \insertAllCited{}
#'
#' @importFrom Rdpack reprompt
#' @export
LSSA_LFI <- function(x, subset = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, AIC = FALSE, quiet = FALSE) {
    UseMethod("LSSA_LFI")
}

#' @rdname LSSA_LFI
#' @export
LSSA_LFI.time_series <- function(x, subset = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, AIC = FALSE, quiet = FALSE) {
  if (!is.null(subset)) {
    if (subset %in% levels(x$variate)) {
      x <- x[x$variate == subset, ]
      x$variate <- factor(x$variate)
    } else {
      stop("subset not in variate column.")
    }
  }
  x$variate <- factor(x$variate)
  x <- x[order(x$variate), ]
  if (nlevels(x[,3]) > 1 & isFALSE(quiet)) {
    warning("more than one variate in time series. Pooling observations.")
  }

  if (isTRUE(intercept)) {
    intrcpt = 1
  } else if (isFALSE(intercept)) {
    intrcpt = 0
  } else {
    stop('intercept must be TRUE or FALSE')
  }

  out0 <- LSSA_LFI_arma(as.matrix(x[,1:2]), n_iter, freqs, intrcpt)

  out <- list(coefs = out0[,1:3], freqs = out0[,4], rss = out0[,5], aic = out0[,6])

  if (isTRUE(AIC)) {
    idx <- which.min(out$aic)
    out <- list(coefs = out0[1:idx,1:3], freqs = out0[1:idx, 4], rss = out0[1:idx, 5], aic = out0[1:idx, 6])
  }
  class(out) <- c("LSSA_LFI", "list")

  nxi <- nrow(x)
  rss0 <- sum((x[,2] - mean(x[,2]))^2)
  aic0 <- 2 * (1 + intrcpt) + nxi * log(rss0 / nxi) + nxi + nxi * log(2 * pi)
  if (aic0 < min(out0[,6]) & isFALSE(quiet)) {
    warning(paste0('intercept-only model scores better than LSSA-LFI model. AIC: ', round(aic0,3)))
  }
  return(out)
}



#' Linear Dependence via LSSA-LFI Model Selection
#'
#' For a \code{\link[arkhaia]{time_series}} with multiple variates, will compute the Akaike Information Criterion (AIC) for candidate partitions of sets of variates \insertCite{akaike_information_1973}{arkhaia}, using a \code{\link[arkhaia]{LSSA_LFI}} model, in order to determine whether variates are dependent upon the same process.
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object with more than one variate.
#' @param sets Candidate partitions of variates to evaluate; must be a \code{list} of \code{lists} containing the indices of the levels  in \code{x$variate}. If left \code{NULL}, two sets are evaluated: all series pooled together \code{[1]} and all series kept separate \code{[2]}.
#' @param n_iter The number of iterations to run for the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is 1.
#' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
#' @param intercept Whether to include the intercept in the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is \code{TRUE}.
#' @returns The index of the set yielding the lowest AIC. If \code{sets} is \code{NULL}, the output of \code{[1]} indicates linear dependence among all time series is preferred; if the output is \code{[2]}, linear independence among all time series.
#'  
#' @references
#'   \insertAllCited{}
#'
#' @importFrom Rdpack reprompt
#' @export
LSSA_LFI_dependence <- function(x, sets = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE) {
    UseMethod("LSSA_LFI_dependence")
}

#' @rdname LSSA_LFI_dependence
#' @export
LSSA_LFI_dependence.time_series <- function(x, sets = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE) {
  if (nlevels(x$variate) < 2) {
    stop("time_series input must contain more than one variate.")
  }
  x$variate <- factor(x$variate)
  x <- x[order(x$variate), ]
  n <- nlevels(x$variate)
  # y <- as.matrix(do.call(rbind, x))
  x_rows <- table(x$variate) # unlist(lapply(x, nrow))
  idx <- c(0, cumsum(x_rows)[1:(n-1)]) 

  # if sets is null; first set is pooled, second separate
  if ( is.null(sets) ) {
    pld <- rep(0, n)
    tog <- 0:(n-1)
    sets0 <- matrix(c(pld, tog), nrow = 2, byrow = TRUE)
  } else {
    lev <- levels(x$variate)
    for (i in 1:n) {
      sets1 <- unlist(sets)
      sets1[sets1 == lev[i]] <- i
      sets <- utils::relist(sets1, sets)
    }
    sets1 <- unlist(sets)
    sets1 <- as.numeric(sets1)
    sets <- utils::relist(sets1, sets)
    sets0 <- partition_list_to_matrix_arma(sets)
  }
  
  if (isTRUE(intercept)) {
      intrcpt <- 1
  } else if (isFALSE(intercept)) {
      intrcpt <- 0
  } else (
    stop('intercept must be TRUE or FALSE')
  )

  # add 1 for R indexing
  out <- LSSA_LFI_dependence_arma(as.matrix(x[,1:2]), idx, x_rows, sets0, n_iter, freqs, intrcpt) + 1
  
  return(out)
}



#' Trim to Time Period
#'
#' For a data frame in which the first column contains a time index and the second colum observations, trim the data frame to include observations only with a given epoch (time interval) of \eqn{[t,t+h)}.
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object.
#' @param epoch A numeric vector given the start and end time indices of the epoch.
#' @returns A data frame containing only those observations with time indices within the epoch.
#' 
#' @export
trim_epoch <- function(x, epoch = NULL) {
    UseMethod("trim_epoch")
}

#' @rdname trim_epoch
#' @export
trim_epoch.time_series <- function(x, epoch = NULL) {
  if (!(is.numeric(epoch) & length(epoch) == 2)  ) {
    stop("epoch must a numeric vector of length 2 indicating start and end.")
  }
  if (epoch[2] < epoch[1]) {
    stop("start of epoch must be earlier than end.")
  }

  out <- x[x$t >= epoch[1] & x$t < epoch[2]  ,]
  out <- as.data.frame(out)
  out$variate <- factor(out$variate)
  class(out) <- c("time_series", "data.frame")
  return(out)
}



#' Repartition (Regroup) Variates
#'
#' Given multiple time series in a \code{\link[arkhaia]{time_series}} object, this function renames the variates according to new grouping, expressed as a list of the variate names in each group (\code{set}). Returns a \code{time_series} object using the new partitioning of variates.
#' 
#' @param x A \code{time_series} object containing multiple  time series, each of which should be a matrix or data frame with time index in the first column and value in the second.
#' @param set A \code{list} of vectors containing the names of variates in each of the new groups.
#' 
#' @examples 
#' idx <- runif(40, 0, 100)
#' x1 <- runif(10, 0, 1) + 3
#' x2 <- runif(10, 0, 1) + 2
#' x3 <- runif(10, 0, 1) + 1
#' x4 <- runif(10, 0, 1)
#' x <- time_series(t = idx, x = c(x1,x2,x3,x4),
#'   variate = c(rep("x1", 10), rep("x2", 10), 
#'   rep("x3", 10), rep("x4", 10)))
#' 
#' repartition(x, set = list(c("x1", "x4"), "x2", "x3"))
#' 
#' @returns A \code{list} containing the data according to the partition structure described by \code{set}.
#' 
#' @export
repartition <- function(x, set = NULL) {
    UseMethod("repartition")
}

#' @rdname repartition
#' @export
repartition.time_series <- function(x, set = NULL) {
  x$variate <- factor(x$variate)
  if (!is.list(set)) {
    stop("repartitioning set must be provided.")
  }
  vars <- unlist(set)
  if (TRUE %in% is.na(match(vars, levels(x$variate)))) {
    stop("set contains variates not in x")
  }
  if (TRUE %in% is.na(match(levels(x$variate), vars))) {
    stop("variates in x are not designated in set")
  }
  x$variate <- as.character(x$variate)
  for (i in 1:length(set)) {
    x[x$variate %in% set[[i]], 3] <- i
  }
  out <- x
  out$variate <- factor(out$variate)
  class(out) <- c("time_series", "data.frame")
  return(out)
}



#' LSSA-LFI Model
#'
#' Generates a data frame of values \eqn{x(t)} of the model generated by \code{\link[arkhaia]{LSSA_LFI}}.
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object with only one variate.
#' @param t_  A vector giving samples range of \eqn{t} for computing \eqn{x(t)}. Default is from the minimum to maximum time index sampled at 0.01 intervals.
#' @param n_iter The number of iterations to run. Default is 1.
#' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
#' @param intercept Whether to include the intercept in the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is \code{TRUE}.
#' @param label Default is \code{"model"}.
#' @returns A \code{\link[arkhaia]{time_series}} object \eqn{t, x(t)}.
#' 
#' @export
LSSA_LFI_model <- function(x, t_ = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, label = "model") {
    UseMethod("LSSA_LFI_model")
}

#' @rdname LSSA_LFI_model
#' @export
LSSA_LFI_model.time_series <- function(x, t_ = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, label = "model") {  
  if (isTRUE(intercept)) {
    intrcpt <- 1
  } else if (isFALSE(intercept)) {
    intrcpt <- 0
  } else {
    stop('intercept must be TRUE or FALSE')
  }

  x <- x[order(x$variate), ]

  if (is.null(t_)) {
    t_ <- seq(min(x[,1]), max(x[,1]), by = 0.01)
  }

  Y <- LSSA_LFI_model_arma(as.matrix(x[,1:2]), t_, n_iter, freqs, intrcpt) 

  out <- data.frame(t = Y[,1], x = Y[,2], variate =  rep(label, length(t_)))
  colnames(out) <- colnames(x)
  class(out) <- c("time_series", "data.frame")
  return(out)
}



#' Linear Dependence via LSSA-LFI Model Selection: Validation
#'
#' Estimates the probability of linear dependence between two groups of time series observations using a LSSA-LFI model selection (see \code{\link[arkhaia]{LSSA_LFI_dependence}}), established by a validation procedure. Three validation procedures are covered for variates whose model selection indicates dependence: (1) resampling from the best-fitting LSSA-LFI model; (2) permutation of observations between dependent variates; and (3) where there are additional variates beyond the dependent group, evaluating whether the inclusion of each additional variate as an "attendant" variate causes a change in the model selection. 
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object with at least three variates.
#' @param dep A vector of the dependent variates to evaluate in \code{x}, given levels in \code{x$variate}.
#' @param n_iter The number of iterations to run. Default is 1.
#' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
#' @param intercept Whether to include the intercept in the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is \code{TRUE}.
#' @param method The method of validation to be used to produce a probability density (according to a Beta distribution) of whether the variates in \code{dep} are linearlly dependent. Options are:
#' \itemize{
#'  \item \code{resampling} Resamples random observations from the LSSA-LFI model selected for the dependent variates on each iteration, and evaluates whether a LSSA-LFI model of linear dependence with number of terms \eqn{k > 0} is chosen again. Variance of the resamples is set with \code{sigma2}.
#'  \item \code{permutation} Uses Monte Carlo permutation of observations among the dependent variates. On each iteration, observations between the dependent variates are shuffled, and evaluates whether a LSSA-LFI model of linear dependence with number of terms \eqn{k > 0} is chosen again.
#'  \item \code{attendant} Requires the inclusion of additional variates beyond those in \code{dep}. Linear dependence is then re-evaluated including each additional variate as an "attendant" variate.
#' }
#' @param sigma2 The variance of normal distribution used in resampling. If \code{NULL} (the default), variance is set according to the mean squared error yielded from the best-fitting LSSA-LFI model.
#' @param mc The number of Monte Carlo samples to draw if using \code{resampling} or \code{permutation}. Default is \code{10e4}.
#' @param prob The prior probability used in the output \insertCite{haldane_note_1932,jeffreys_theory_1961}{arkhaia}. Default is \code{"haldane"}, returning a probability of \eqn{k/(n-2)}, where \eqn{k} are the number of times the pair is validated as dependent, and \eqn{n} is the total number of variates in the input. If \code{"jeffreys"} is used, the Jeffreys prior is used in a Beta distribution, returning \eqn{\alpha = k + 0.5, \beta = n - k - 1.5}, with a mean probability of \eqn{\alpha/(\alpha + \beta)}. The option \code{"laplace"} uses a flat prior, returning \eqn{\alpha = k + 1, \beta = n - k - 1}. Note that the mean of the Beta distribution is not necessarily the most probable outcome.
#' @param quiet Whether to suppress warning messages. Default is \code{FALSE}.
#'
#' @returns A list containing:
#' \itemize{
#'  \item \code{mean} The expected value of the probability that there is linear dependence between two time series, in which 1 indicates linear dependence (in terms of a LSSA-LFI model) and 0 indicates independence, for all variates in \code{dep}
#'  \item \code{coefs} The coefficients of a probability distribution. If \code{prob} is \code{"haldane"}, the terms are \code{k} and \code{n} (since a Beta distribution with a zero is undefined). If \code{prob} is either \code{"jeffreys"} or \code{"laplace"}, the parameters of a Beta distribution are given as \code{alpha} and \code{beta}.
#' }
#' 
#' @references
#'   \insertAllCited{}
#' 
#' @export
LSSA_LFI_validate <- function(x, dep = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, method = "resampling", sigma2 = NULL, mc = 10e4, prob = "haldane", quiet = FALSE) {
    UseMethod("LSSA_LFI_validate")
}

#' @rdname LSSA_LFI_validate
#' @export
LSSA_LFI_validate.time_series <- function(x, dep = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, method = "resampling", sigma2 = NULL, mc = 10e4, prob = "haldane", quiet = FALSE) {

  x$variate <- factor(x$variate)
  x <- x[order(x$variate), ]

  if (is.null(dep)) {
    stop("must supply the set of dependent variates in x to validate.")
  }
  if (!is.character(dep)) {
    stop("invalid input type for dep.")
  }
  # if (length(pair) != 2) {
  #   stop("pair must contain two elements")
  # }
  if (NA %in% match(dep, levels(x$variate))) {
    stop("dep contains element(s) not in time_series input")
  }
  if (!(prob %in% c("haldane", "jeffreys", "laplace"))) {
    stop('prob must be "haldane", "jeffreys", or "laplace"')
  }

  if (isTRUE(intercept)) {
      intrcpt <- 1
  } else if (isFALSE(intercept)) {
      intrcpt <- 0
  } else (
    stop('intercept must be TRUE or FALSE')
  )

  xd <- x[x$variate %in% dep, ]
  xd$variate <- factor(xd$variate)
  n <- nlevels(xd$variate)
  x_rows <- table(xd$variate)
  idx <- c(0, cumsum(x_rows)[1:(n-1)]) 
  if (length(x_rows) == 1) {
    idx <- idx[1]
  }

  if (length(dep) == 2) {
    sets0 <- matrix(c(0,0,
                      0,1), ncol = 2, byrow = TRUE)
  } else if (length(dep) == 3) {
    sets0 <- matrix(c(0,0,0,
                      0,0,1,
                      0,1,0,
                      0,1,1,
                      0,1,2), ncol = 3, byrow = TRUE)
  } else if (length(dep) == 4) {
    sets0 <- matrix(c(0,0,0,0,
                      0,0,0,1,
                      0,0,1,0,
                      0,1,0,0,
                      0,1,1,1,
                      0,0,1,1,
                      0,1,0,1,
                      0,1,1,0,
                      0,0,1,2,
                      0,1,0,2,
                      0,1,2,0,
                      0,1,1,2,
                      0,1,2,2,
                      0,1,2,1,
                      0,1,2,3), ncol = 4, byrow = TRUE)
  } else {
    stop('dep exceeds possible number of variates to validate')
  }

  if (method %in% c("resampling", "permutation")) {
    # add 1 for R indexing
    chk <- LSSA_LFI_dependence_arma(as.matrix(xd[,1:2]), idx, x_rows, sets0, n_iter, freqs, intrcpt) + 1
    #chk <- LSSA_LFI_dependence(xd, sets = sets0, n_iter = n_iter, freqs = freqs, intercept = intercept)
    if (chk != 1) {
      stop('cannot validate via resampling/permutation: dependent LSSA-LFI model not best fit for variates in dep')
    }

    mod0 <- LSSA_LFI(xd, n_iter = n_iter, freqs = freqs, intercept = intercept, AIC = TRUE, quiet = TRUE)
    nxi <- nrow(xd)
    rss0 <- sum((xd[,2] - mean(xd[,2]))^2)
    aic0 <- 2 * (1 + intrcpt) + nxi * log(rss0 / nxi) + nxi + nxi * log(2 * pi)
    if (aic0 < mod0$aic[length(mod0$aic)]) {
      stop('intercept-only model fits dependent variates best')
    }
  }



  ##########################################################################################

  if (method == "resampling") {

    if (TRUE %in% c(x_rows < 4)) {
      stop("must have more than four observations for each variate.")
    }

    mod <- LSSA_LFI_model(xd, t_ = xd[,1], n_iter = nrow(mod0$coefs), freqs = freqs, intercept = intercept)

    if (is.null(sigma2)) {
      sigma <- sqrt(mod0$rss[length(mod0$rss)]/nrow(xd))
    } else if (!(is.numeric(sigma2))) {
      stop('sigma2 must be numeric.')
    } else {
      sigma <- sqrt(sigma2)
    }

    eps <- stats::rnorm(mc*nrow(xd), 0, sigma)
    x_mod0 <- matrix(mod[,2], nrow = nrow(xd), ncol = mc) + eps

    out_mc <- LSSA_LFI_error_arma(as.matrix(xd[,1:2]), x_mod0, idx, sets0, x_rows, n_iter, freqs, intrcpt, mc)
    res <- as.numeric(out_mc == 0)

    # if (length(dep) == 2) {
    # } else if (length(dep) == 3) {
    #  res <- as.numeric(out_mc %in% c(0,1))
    #} else if (length(dep) == 4) {
    #  res <- as.numeric(out_mc %in% c(0,1,2,5,8))
    #}

    if (prob == "jeffreys") {
      alpha <- sum(res) + 0.5
      beta <- mc - sum(res) + 0.5
      coefs <- c(alpha, beta)
      names(coefs) <- c("alpha", "beta")
      out <- list(mean = alpha/(alpha + beta), coefs = coefs)
    } else if (prob == "haldane") {
      k <- sum(res)
      coefs <- c(k, mc)
      names(coefs) <- c("k", "n")
      out <- list(mean = k/mc, coefs = coefs)
    } else if (prob == "laplace") {
      alpha <- sum(res) + 1
      beta <- mc - sum(res) + 1
      coefs <- c(alpha, beta)
      names(coefs) <- c("alpha", "beta")
      out <- list(mean = alpha/(alpha + beta), coefs = coefs)
    }

  ##########################################################################################
  } else if (method == "permutation") {

    # n <- nlevels(xd$variate)
    # x_rows <- table(xd$variate)
    # idx <- c(0, cumsum(x_rows)[1:(n-1)]) 

    if (TRUE %in% c(x_rows < 4)) {
      stop("must have more than four observations for each variate.")
    }

    if (length(dep) == 2) {
      sets0 <- matrix(c(0,0,
                        0,1), ncol = 2, byrow = TRUE)
    } else if (length(dep) == 3) {
      sets0 <- matrix(c(0,0,0,
                        0,0,1,
                        0,1,0,
                        0,1,1,
                        0,1,2), ncol = 3, byrow = TRUE)
    } else if (length(dep) == 4) {
      sets0 <- matrix(c(0,0,0,0,
                        0,0,0,1,
                        0,0,1,0,
                        0,1,0,0,
                        0,1,1,1,
                        0,0,1,1,
                        0,1,0,1,
                        0,1,1,0,
                        0,0,1,2,
                        0,1,0,2,
                        0,1,2,0,
                        0,1,1,2,
                        0,1,2,2,
                        0,1,2,1,
                        0,1,2,3), ncol = 4, byrow = TRUE)
    } else {
      stop('dep may at most 4 variates with "permutation" as method')
    }

    out_mc <- LSSA_LFI_dependence_perm_arma(as.matrix(xd[,1:2]), idx, x_rows, sets0, n_iter, freqs, intrcpt, mc)

    res <- as.numeric(out_mc == 0)

    if (prob == "jeffreys") {
      alpha <- sum(res) + 0.5
      beta <- mc - sum(res) + 0.5
      coefs <- c(alpha, beta)
      names(coefs) <- c("alpha", "beta")
      out <- list(mean = alpha/(alpha + beta), coefs = coefs)
    } else if (prob == "haldane") {
      k <- sum(res)
      coefs <- c(k, mc)
      names(coefs) <- c("k", "n")
      out <- list(mean = k/mc, coefs = coefs)
    } else if (prob == "laplace") {
      alpha <- sum(res) + 1
      beta <- mc - sum(res) + 1
      coefs <- c(alpha, beta)
      names(coefs) <- c("alpha", "beta")
      out <- list(mean = alpha/(alpha + beta), coefs = coefs)
    }
    
  } else if (method == "attendant") {

    base <- x[x$variate %in% dep,]
    base$variate <- as.numeric(factor(base$variate))
    lev <- levels(x$variate)

    idx_p <- match(dep, lev)
    attend <- lev[-idx_p]
    res <- numeric(length(attend))

    if (length(dep) == 2) {
      sets0 <- matrix(c(0,0,0,
                        0,0,1,
                        0,1,0,
                        0,1,1,
                        0,1,2), ncol = 3, byrow = TRUE)
    } else if (length(dep) == 3) {
      sets0 <- matrix(c(0,0,0,0,
                        0,0,0,1,
                        0,0,1,0,
                        0,1,0,0,
                        0,1,1,1,
                        0,0,1,1,
                        0,1,0,1,
                        0,1,1,0,
                        0,0,1,2,
                        0,1,0,2,
                        0,1,2,0,
                        0,1,1,2,
                        0,1,2,2,
                        0,1,2,1,
                        0,1,2,3), ncol = 4, byrow = TRUE)
    } else {
      stop('dep may at most 3 variates with "attendant" as method')
    }

    for (i in 1:length(attend)) {
      y0 <- x[x$variate == attend[i], ]
      y0$variate <- rep(3, nrow(y0))
      y <- rbind(base, y0)
      y_rows <- table(y$variate)
      idx <- c(0, cumsum(y_rows)[1:2]) 
      out_mc <- LSSA_LFI_dependence_arma(as.matrix(y[,1:2]), idx, y_rows, sets0, n_iter, freqs, intrcpt)

      if (out_mc %in% c(0,1)) {
        res[i] <- 1
      }
    }
    if (prob == "jeffreys") {
      alpha <- sum(res) + 0.5
      beta <- length(attend) - sum(res) + 0.5
      coefs <- c(alpha, beta)
      names(coefs) <- c("alpha", "beta")
      out <- list(mean = alpha/(alpha + beta), coefs = coefs)
    } else if (prob == "haldane") {
      k <- sum(res)
      coefs <- c(k, length(attend))
      names(coefs) <- c("k", "n")
      out <- list(mean = k/length(attend), coefs = coefs)
    } else if (prob == "laplace") {
      alpha <- sum(res) + 1
      beta <- length(attend) - sum(res) + 1
      coefs <- c(alpha, beta)
      names(coefs) <- c("alpha", "beta")
      out <- list(mean = alpha/(alpha + beta), coefs = coefs)
    }
  } else {
    stop('method must be "resampling", "permutation", or "attendance".')
  }

  return(out)

}



# #' Pairwise Validation Selection of Linearly Dependent LSSA-LFI Models
# #'
# #' Evaluate pairwise linear dependence between observations using a LSSA-LFI validated model selection (see \code{\link[arkhaia]{LSSA_LFI_validate}}). 
# #' 
# #' @param x A \code{\link[arkhaia]{time_series}} object with at least three variates.
# #' @param n_iter The number of iterations to run. Default is 1.
# #' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
# #' @param intercept Whether to include the intercept in the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is \code{TRUE}.
# #' @param prob The form of probability used in the output \insertCite{haldane_note_1932,jeffreys_theory_1961}{arkhaia}. Default is \code{"haldane"}, returning a probability of \eqn{k/(n-2)}, where \eqn{k} are the number of times the pair is validated as dependent, and \eqn{n} is the total number of variates in the input. If \code{"jeffreys"} is used, the Jeffreys prior is used in a Beta distribution, returning \eqn{\alpha = k + 0.5, \beta = n - k - 1.5}, with a mean probability of \eqn{\alpha/(\alpha + \beta)}. The option \code{"laplace"} uses a flat prior, returning \eqn{\alpha = k + 1, \beta = n - k - 1}. Note that the mean of the Beta distribution is not necessarily the most probable outcome.
# #' @returns An upper-triangular matrix, containing the probability of linear dependence between series.
# #' 
# #' @export
# LSSA_LFI_pairwise <- function(x, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, prob = "haldane") {
#     UseMethod("LSSA_LFI_pairwise")
# }

# #' @rdname LSSA_LFI_pairwise
# #' @export
# LSSA_LFI_pairwise.time_series <- function(x, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, prob = "haldane") {
#   x$variate <- factor(x$variate)
#   x <- x[order(x$variate), ]
#   n_factors <- nlevels(x$variate)
#   if (n_factors < 3) {
#     stop("need at least three variates to evaluate pairwise.")
#   }

#   lev <- levels(x$variate)
#   mat_k <- matrix(NA, nrow = n_factors, ncol = n_factors)
#   for (i in 1:(n_factors-1)) {
#     for (j in (i+1):n_factors) {
#       pair <- c(lev[i],lev[j])
#       out <- LSSA_LFI_validate(x, pair, n_iter = n_iter, freqs = freqs, intercept = intercept, prob = "haldane")
#       mat_k[i,j] <- out$coefs[1]
#     }
#   }
#   if (prob == "haldane") {
#     mat <- mat_k / (n_factors-2)
#     rownames(mat) <- levels(x$variate)
#     colnames(mat) <- levels(x$variate)
#     out <- list(mean = mat)
#   } else if (prob == "jeffreys") {
#     mat_alpha <- mat_k + 0.5
#     mat_beta <- n_factors - mat_k - 1.5
#     mat <- mat_alpha / (mat_alpha + mat_beta)
#     coefs <- list(alpha = mat_alpha, beta = mat_beta)
#     out <- list(mean = mat, coefs = coefs)
#   } else if (prob == "laplace") {
#     mat_alpha <- mat_k + 1
#     mat_beta <- n_factors - mat_k - 1
#     mat <- mat_alpha / (mat_alpha + mat_beta)
#     coefs <- list(alpha = mat_alpha, beta = mat_beta)
#     out <- list(mean = mat, coefs = coefs)
#   }
#   return(out)
# }



# #' Period-Variable Linear Dependence via LSSA-LFI Model Selection: Validation
# #'
# #' Evaluate pairwise linear dependence between two time series using a LSSA-LFI valdiated model selection (see \code{\link[arkhaia]{LSSA_LFI_validate}}), with variable-length time periods. That is, the probability of linear dependence between variates is computed within a specified set of intervals \eqn{[t, t+h)}, returning a matrices of coefficients according to a binomial or beta distribution (depending on the form of the probability specified). Validation by resampling or permutation requires that a model of linear dependence is the best fit. This assumption is not required for validation by including attendant variates. But, if in any interval an intercept-only model fits best (i.e., it is not possible to determine whether there is or is not a moving equilibrium), \code{NA} is registered. 
# #' 
# #' Five or more unique observations are required in each interval for fitting an LSSA-LFI model, which are counted according to the scale set by \code{resolution}.
# #' 
# #' @param x A \code{\link[arkhaia]{time_series}} object with at least three variates.
# #' @param dep A vector of the dependent variates to evaluate in \code{x}, given levels in \code{x$variate}.
# #' @param n_iter The number of iterations to run. Default is 1.
# #' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
# #' @param intercept Whether to include the intercept in the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is \code{TRUE}.
# #' @param t_range The range of the time period. Default are the minimum and maximum dates spanned by the data in \code{x}.
# #' @param h_range The range of the potential windows of \eqn{h}. Default is from 0 to entire span of \code{t_range}. 
# #' @param t_grid The length of interval along which to sample \eqn{t}. Default is 1.
# #' @param h_grid The length of interval along which to sample \eqn{h}. Default is 1.
# #' @param resolution Used for counting minimum number of observations within each interval, to avoid having to set \code{freqs} if one variate is sparsely attested over time but another is not. The default value given for \code{resolution} is 1, which for the timescale of years means that observations must be attested in at least 4 different years.
# #' @param method The method of validation to be used: \code{resampling}, \code{permutation}, or \code{attendant}. See \code{\link[arkhaia]{LSSA_LFI_validate}}.
# #' @param sigma2 The variance of normal distribution used when the method is resampling. If \code{NULL} (the default), variance is set according to the mean squared error yielded from the best-fitting LSSA-LFI model.
# #' @param mc The number of Monte Carlo samples to draw if using \code{resampling} or \code{permutation}. Default is \code{10e4}.
# #' @param prob The form of probability used in the output. Default is \code{"haldane"}, which yields terms for a binomial model; other options are \code{"jeffreys"}, \code{"laplace"}, which yield terms for a beta model. See \code{\link[arkhaia]{LSSA_LFI_validate}} for more information.
# #' @param quiet Whether to suppress warning messages. Default is \code{FALSE}.
# #' 
# #' @returns A matrix giving the probability of linear dependence, predicated upon time \eqn{t} and window length \eqn{h}.
# #'
# #' @export
# LSSA_LFI_epoch <- function(x, dep = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, t_range = NULL, h_range = NULL, t_grid = 1, h_grid = 1, resolution = 1, method = "attendant", sigma2 = NULL, mc = 10e4, prob = "haldane", quiet = FALSE) {
#     UseMethod("LSSA_LFI_epoch")
# }

# #' @rdname LSSA_LFI_epoch
# #' @export
# LSSA_LFI_epoch.time_series <- function(x, dep = NULL, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, t_range = NULL, h_range = NULL, t_grid = 1, h_grid = 1, resolution = 1, method = "attendant", sigma2 = NULL, mc = 10e4, prob = "haldane", quiet = FALSE) {
#   x$variate <- factor(x$variate)
#   x <- x[order(x$variate), ]
#   if (is.null(dep)) {
#     stop("must supply the set of dependent variates in x to validate.")
#   }
#   if (!is.character(dep)) {
#     stop("invalid input type for dep.")
#   }
#   # if (length(pair) != 2) {
#   #   stop("pair must contain two elements")
#   # }
#   if (NA %in% match(dep, levels(x$variate))) {
#     stop("dep contains element(s) not in time_series input")
#   }
#   if (!(prob %in% c("haldane", "jeffreys", "laplace"))) {
#     stop('prob must be "haldane", "jeffreys", or "laplace"')
#   }

#   if (isTRUE(intercept)) {
#     intrcpt <- 1
#   } else if (isFALSE(intercept)) {
#     intrcpt <- 0
#   } else {
#     stop('intecept must be TRUE or FALSE.')
#   }

#   start_ <- min(x$t)
#   end_ <- max(x$t)
#   if (is.null(t_range)) {
#     t_ <- seq(start_, end_, by = t_grid)
#   } else {
#     t_ <- seq(t_range[1], t_range[2], by = t_grid)
#   }
#   if (is.null(h_range)) {
#     h_ <- seq(h_grid, (end_ - start_) + h_grid, by = h_grid)
#   } else {
#     h_ <- seq(h_range[1], h_range[2], by = h_grid)
#   }
#   mat_k <- matrix(NA, nrow = length(t_), ncol = length(h_))
#   mat_n <- matrix(NA, nrow = length(t_), ncol = length(h_))
#   mat_params <- matrix(NA, nrow = length(t_), ncol = length(h_))

#   if (length(dep) == 2) {
#     sets0 <- matrix(c(0,0,0,
#                       0,0,1,
#                       0,1,0,
#                       0,1,1,
#                       0,1,2), ncol = 3, byrow = TRUE)
#     if (method == "attendant" & nlevels(x$variate) < 3) {
#       stop("need at least three variates to validate two variates for dependence")
#     }
#   } else if (length(dep) == 3) {
#     sets0 <- matrix(c(0,0,0,0,
#                       0,0,0,1,
#                       0,0,1,0,
#                       0,1,0,0,
#                       0,1,1,1,
#                       0,0,1,1,
#                       0,1,0,1,
#                       0,1,1,0,
#                       0,0,1,2,
#                       0,1,0,2,
#                       0,1,2,0,
#                       0,1,1,2,
#                       0,1,2,2,
#                       0,1,2,1,
#                       0,1,2,3), ncol = 4, byrow = TRUE)
#     if (method == "attendant" & nlevels(x$variate) < 4) {
#       stop("need at least four variates to validate three variates for dependence")
#     }
#   } else {
#     stop('dep exceeds possible number of variates to validate')
#   }
#   for (ti in 1:length(t_)) {
#     for (hi in 1:length(h_)) {
#       if (t_[ti] + h_[hi] <= end_) {
#         do_lssa <- TRUE
#         trimmed <- trim_epoch(x, epoch = c(t_[ti], t_[ti] + h_[hi]))
#         t_count <- data.frame(t = round(trimmed$t / resolution) * resolution, variate = trimmed$variate)
#         t_count <- unique(t_count)
#         n_obs_ <- table(t_count$variate)
#         vars_ <- names(n_obs_[n_obs_ > 4])
#         trimmed <- trimmed[trimmed$variate %in% vars_,]
#         x_count <- data.frame(x = trimmed[,2], variate = trimmed$variate)
#         x_count <- unique(x_count)
#         n_obs_ <- table(x_count$variate)
#         vars_ <- names(n_obs_[n_obs_ > 4])
#         trimmed <- trimmed[trimmed$variate %in% vars_,]
#         trimmed$variate <- factor(trimmed$variate)

#         if ((length(dep) == 2 & nlevels(trimmed$variate) < 3) | (length(dep) == 3 & nlevels(trimmed$variate) < 4)) {
#           do_lssa <- FALSE
#         }        
#         if (NA %in% match(dep, vars_)) { 
#         #if (!(dep[1] %in% vars_ & pair[2] %in% vars_)) {
#           do_lssa <- FALSE
#         }
        
#         if (isTRUE(do_lssa)) {
#           n_iter_ <- min(c(n_obs_, n_iter))

#           n <- nlevels(trimmed$variate)
#           x_rows <- table(trimmed$variate)
#           idx <- c(0, cumsum(x_rows)[1:(n-1)]) 
#           if (length(x_rows) == 1) {
#             idx <- idx[1]
#           }

#           if (method %in% c("resampling", "permutation")) {
#             # check whether linear dependence is the best model
#             chk <- LSSA_LFI_dependence_arma(as.matrix(trimmed[,1:2]), idx, x_rows, sets0, n_iter, freqs, intrcpt) + 1 # add 1 for R indexing
#             #chk <- LSSA_LFI_dependence(xd, sets = sets0, n_iter = n_iter, freqs = freqs, intercept = intercept)
#             if (chk %in% c(1,2)) {
#               # check whether k > 0, if not assign 0
#               out1 <- LSSA_LFI(trimmed, n_iter = n_iter_, freqs = freqs, intercept = intercept, AIC = TRUE, quiet = TRUE)
#               rss0 <- sum((trimmed[,2] - mean(trimmed[,2]))^2)
#               nxi <- nrow(trimmed)
#               aic0 <- 2 * (1 + intrcpt) + nxi * log(rss0 / nxi) + nxi + nxi * log(2 * pi)
#               if (aic0 > out1$aic[length(out1$rss)]) {
#                 out0 <- LSSA_LFI_validate(trimmed, dep = dep, n_iter = n_iter_, freqs = freqs, intercept = intercept, method = method, sigma2 = sigma2, mc = mc, prob = "haldane", quiet = TRUE)
#                 mat_k[(length(h_) - hi)+1,ti] <- out0$coefs[1]
#                 mat_n[(length(h_) - hi)+1,ti] <- out0$coefs[2]
#               }
#             }
#           } else if (method == "attendant") {
#             # check whether k > 0, if not assign 0
#             print("1")
#             trimmed0 <- trimmed[trimmed$variate %in% dep,]
#             print(trimmed0)
#             out1 <- LSSA_LFI(trimmed0, n_iter = n_iter_, freqs = freqs, intercept = intercept, AIC = TRUE, quiet = TRUE)
#             print("2")
#             rss0 <- sum((trimmed0[,2] - mean(trimmed0[,2]))^2)
#             nxi <- nrow(trimmed0)
#             aic0 <- 2 * (1 + intrcpt) + nxi * log(rss0 / nxi) + nxi + nxi * log(2 * pi)
#             if (aic0 > out1$aic[length(out1$rss)]) {
#               out0 <- LSSA_LFI_validate(trimmed, dep, n_iter = n_iter_, freqs = freqs, intercept = intercept, method = "attendant", sigma2 = sigma2, mc = mc, prob = "haldane", quiet = TRUE)
#               print("3")
#               mat_k[(length(h_) - hi)+1,ti] <- out0$coefs[1]
#               mat_n[(length(h_) - hi)+1,ti] <- out0$coefs[2]
#             }
#           }
#         }
#       }
#     }
#     message("Percent complete: ", round(ti/length(t_), 2)*100, "%")
#   }
#   colnames(mat_k) <- t_
#   rownames(mat_k) <- rev(h_)
#   colnames(mat_n) <- t_
#   rownames(mat_n) <- rev(h_)
    
#   if (prob == "haldane") {
#     mat <- mat_k / mat_n
#     coefs <- list(k = mat_k, n = mat_n)
#     out <- list(mean = mat, coefs = coefs)
#   } else if (prob == "jeffreys") {
#     mat_alpha <- mat_k + 0.5
#     mat_beta <- mat_n - mat_k + 0.5
#     mat <- mat_alpha / (mat_alpha + mat_beta)
#     coefs <- list(alpha = mat_alpha, beta = mat_beta)
#     out <- list(mean = mat, coefs = coefs)
#   } else if (prob == "laplace") {
#     mat_alpha <- mat_k + 1
#     mat_beta <- mat_n - mat_k + 1
#     mat <- mat_alpha / (mat_alpha + mat_beta)
#     coefs <- list(alpha = mat_alpha, beta = mat_beta)
#     out <- list(mean = mat, coefs = coefs)
#   }

#   return(out)
# }



#' Partitioned LSSA-LFI Model Terms and AIC
#'
#' For multiple time series contained in a \code{\link[arkhaia]{time_series}} object, this function will compute the Akaike Information Criterion (AIC) as the number of terms (\code{n_iter}) is increased. This function can be performed after \code{\link[arkhaia]{LSSA_LFI_dependence}} and \code{\link[arkhaia]{repartition}} to determine the appropriate number of terms.
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object.
#' @param n_iter The number of iterations to run for the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is 1.
#' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
#' @param intercept Whether to include the intercept in the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is \code{TRUE}.
#' @param AIC If \code{TRUE}, only the result that has yeilded the lowest AIC is given \insertCite{akaike_information_1973}{arkhaia}. Default is \code{FALSE}.
#' 
#' @returns A data frame giving the number of iterations and the AIC for each. 
#'  
#' @references
#'   \insertAllCited{}
#'
#' @importFrom Rdpack reprompt
#' @export
LSSA_LFI_multi <- function(x, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, AIC = FALSE) {
    UseMethod("LSSA_LFI_multi")
}

#' @rdname LSSA_LFI_multi
#' @export
LSSA_LFI_multi.time_series <- function(x, n_iter = 1, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE, AIC = FALSE) {

  x$variate <- factor(x$variate)
  x <- x[order(x$variate), ]
  n <- nlevels(x$variate)
  x_rows <- table(x$variate)
  idx <- c(0, cumsum(x_rows)[1:(n-1)]) 
  if (length(x_rows) == 1) {
    idx <- idx[1]
  }

  if (isTRUE(intercept)) {
    intrcpt <- 1
  } else if (isFALSE(intercept)) {
    intrcpt <- 0
  } else {
    stop('intercept must be TRUE or FALSE')
  }

  out <- LSSA_LFI_multi_arma(as.matrix(x[,1:2]), idx, x_rows, n_iter, freqs, intrcpt)

  out <- as.data.frame(out)
  colnames(out) <- c("n_iter", "rss", "aic")

  if (isTRUE(AIC)) {
    m <- which.min(out$aic)
    out <- as.numeric(out[m,])
    names(out) <- c("n_iter", "rss", "aic")
  }

  return(out)
}



#' Partitioned LSSA-LFI Model Terms and AIC: Composite Number of Parameters
#'
#' For multiple time series contained in a \code{\link[arkhaia]{time_series}} object, this function yields the optimal number of terms in a LSSA-LFI model according to the Akaike Information Criterion (AIC), with the number of terms in each variate (group) free to vary, including the case of an intercept-only model. This function can be performed after \code{\link[arkhaia]{LSSA_LFI_dependence}} has determined the optimal partition into which to group linearly dependent series and likewise \code{\link[arkhaia]{repartition}} has been run to regroup dependent series together. For the situation where all time series must have the same number of terms, \code{\link[arkhaia]{LSSA_LFI_multi}} should be used, but this function can elicit a better fitting model, since it allows for a differing number of parameters for each variate.
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object.
#' @param freqs A vector of frequencies to evaluate. By default a grid from 0.001 to 0.5 is tested at an interval of 0.005.
#' @param intercept Whether to include the intercept in the least squares spectral analysis via lowest frequency iteration (LSSA-LFI). Default is \code{TRUE}.
#' 
#' @returns A list giving the number of parameters (\code{k}) and residual sum of squares (\code{rss}) for each dataset in \code{x}, along with the AIC for the paritioned model. 
#' @returns A list containing
#' \itemize{
#'  \item \code{k} The number of sets of parameters in each group.
#' \item \code{rss} The residual sum of squares for each group.
#' \item \code{aic} The AIC of the model.
#' }
#' 
#' @export
LSSA_LFI_comp <- function(x, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE) {
    UseMethod("LSSA_LFI_comp")
}

#' @rdname LSSA_LFI_comp
#' @export
LSSA_LFI_comp.time_series <- function(x, freqs = seq(0.001, 0.5, by = 0.0005), intercept = TRUE) {  
  x$variate <- factor(x$variate)
  x <- x[order(x$variate), ]

  nx <- nrow(x)
  n <- nlevels(x$variate)
  x_rows <- table(x$variate) # unlist(lapply(x, nrow))
  idx <- c(0, cumsum(x_rows)[1:(n-1)]) 

  if (isTRUE(intercept)) {
    intrcpt <- 1
  } else if (isFALSE(intercept)) {
    intrcpt <- 0
  } else {
    stop('intercept must be TRUE or FALSE')
  }

  rss_i <- numeric(n)
  K <- numeric(n)

  lev <- levels(x$variate)

  for (i in 1:n) {
    xsub <- x[x$variate == lev[i], ]
    xsub$variate <- factor(xsub$variate)
    nxi <- nrow(xsub)
    lssa_lfi_i <- LSSA_LFI(xsub, n_iter = nxi-1, intercept = intercept, AIC = TRUE, quiet = TRUE)
    k <- length(lssa_lfi_i$rss)
    rss0 <- sum((xsub[,2] - mean(xsub[,2]))^2)
    aic0 <- 2 * (1 + intrcpt) + nxi * log(rss0 / nxi) + nxi + nxi * log(2 * pi)
    if (aic0 < lssa_lfi_i$aic[k]) {
      rss_i[i] <- rss0
      K[i] <- 0
    } else {
      rss_i[i] <- lssa_lfi_i$rss[k]
      K[i] <- k
    }
  }

  aic <- 2 * (3 *(sum(K)) + n) + nx * log(sum(rss_i) / nx) + nx + nx * log(2 * pi) 

  out <- list(k = K, rss = rss_i, aic = aic)

  return(out)
}



#' Fit a Decaying Trend-after-Event (DTE) Model
#'
#' For multiple time-indexed observations and a number of events, \eqn{r = 1, \ldots, n_r}, that occur at a given time index, this function performs a regression of the form \eqn{x(t) = \beta_0 + \sum_{r = 1}^{n_r} \gamma e^{-\lambda t} (t-t_r) I(t_r \leq t )  }, where \eqn{I(t_r \leq t )} is an indicator function equaling 1 if \eqn{t_r \leq t}. Estimation of \eqn{\gamma}, \eqn{\lambda}, and \eqn{\beta_0} is performed numerically on specified ranges of potential values. The intercept term is not used where cases where a zero intercept is expected (e.g., standardized observations).
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object.
#' @param events A vector of the time indices of the events, \eqn{t_1, \ldots, t_{n_r}}.
#' @param gamma The range of values of \eqn{\gamma} to evaluate. Default is \code{c(-10,10)}.
#' @param lambda The range of values of \eqn{\lambda} to evaluate. Default is \code{c(0,5)}.
#' @param intercept The range of values of the intercept \eqn{\beta_0} to evaluate. If  \code{FALSE} is given instead (the default) no intercept term is included.
#' @param incr Increment by which to sample values of \code{gamma} and \code{lambda}. Default is \code{0.01}.
#' @param weights For multivariate time series, will weight the residual sum of squares proportionally to the number of observations in each variate, if \code{TRUE} (the default). If \code{FALSE} all observations are weighted the same.
#' 
#' @examples
#' # generate example of positive trend (gamma = 2) 
#' # after event with slow decay (lambda = 0.05)
#' set.seed(9)
#' t_ <- runif(100, 0, 100)
#' events <- c(0, 54, 89)
#' gam <- 2
#' lam <- 0.05
#' x_ev1 <-  (t_ - events[1]) * gam  * exp(- lam * (t_ - events[1]))
#' x_ev2 <-  (t_ - events[2]) * gam  * exp(- lam * (t_ - events[2]))
#' x_ev3 <-  (t_ - events[3]) * gam  * exp(- lam * (t_ - events[3]))
#' x_ev1[t_ < events[1]] <- 0
#' x_ev2[t_ < events[2]] <- 0
#' x_ev3[t_ < events[3]] <- 0
#' y <- x_ev1 + x_ev2 + x_ev3 + rnorm(length(t_), 0, 0.25)
#' dat <- time_series(t = t_, x = y)
#' 
#' # fit model
#' res <- DTE(dat, events, gamma = c(-2.5,2.5), lam = c(0,0.1))
#' 
#' # coefficients
#' res$coefs
#' 
#' @returns A list containing
#' \itemize{
#'  \item \code{$coefs} A vector of coefficients and the residual sum of squares.
#'  \item \code{$residuals} A matrix of the residual sum of squares for samples within the ranges of \eqn{\gamma} and \eqn{\lambda}.
#'   \item \code{$y} A vector of the values of \eqn{f(x)} according to the coefficients.
#' }
#' 
#' @importFrom Rdpack reprompt
#' @export
DTE <- function(x, events, gamma = c(-10,10), lambda = c(0,5), intercept = FALSE, incr = 0.01, weights = TRUE) {
    UseMethod("DTE")
}

#' @rdname DTE
#' @export
DTE.time_series <- function(x, events, gamma = c(-10,10), lambda = c(0,5), intercept = FALSE, incr = 0.01, weights = TRUE) {
  x$variate <- factor(x$variate)
  x <- x[order(x$variate), ]
  if (!(is.numeric(events))) {
    stop("events must be numeric")
  }
  if (TRUE %in% c(max(x$t) < events)) {
    stop("at least one event is later than maximum in x")
  }
  if (!(is.numeric(gamma) & length(gamma) == 2)) {
    stop("invalid range for gamma")
  }
  if (!(is.numeric(lambda) & length(lambda) == 2)) {
    stop("invalid range for lambda")
  }
  if (is.numeric(intercept)) {
    if (length(intercept) != 2) {
      stop("invalid range for intercept")
    }
    if (intercept[1] > intercept[2]) {
      stop("invalid range for intercept")
    }
    if ((intercept[2]-intercept[1]) < incr) {
      stop("invalid increment used")
    }
  } else {
    if (intercept != FALSE) {
      stop("invalid input for intercept")
    }
  }
  if (gamma[1] > gamma[2]) {
    stop("invalid range for gamma")
  }  
  if (lambda[1] > lambda[2]) {
    stop("invalid range for lambda")
  }
  if (lambda[1] < 0 | lambda[2] < 0) {
    stop("lambda must be non-negative")
  }
  if ((gamma[2]-gamma[1]) < incr | (lambda[2]-lambda[1]) < incr) {
    stop("invalid increment used")
  }
  if (!inherits(weights, "logical")) {
    stop("weights must be logical.")
  }

  gammas <- seq(gamma[1], gamma[2], by = incr)
  lambdas <- seq(lambda[1], lambda[2], by = incr)
  if (nlevels(x$variate) > 1 & isTRUE(weights)) {
    total <- table(x$variate)
    weights <- 1/total[x$variate]
  } else {
    weights <- rep(1, nrow(x))
  }

  if (!is.numeric(intercept)) {
    out0 <- dtem_arma(as.matrix(x[,1:2]), events, gammas, lambdas, weights) 
    idx <- which(out0 == min(out0), arr.ind = TRUE)
    coefs <- c(gammas[idx[1]], lambdas[idx[2]], out0[idx])
    names(coefs) <- c("gamma", "lambda", "rss")
  } else {
    intercepts <- seq(intercept[1], intercept[2], by = incr)
    out0 <- dtem_intrcpt_arma(as.matrix(x[,1:2]), events, gammas, lambdas, intercepts, weights) 
    idx <- which(out0 == min(out0), arr.ind = TRUE)
    coefs <- c(gammas[idx[1]], lambdas[idx[2]], intercepts[idx[3]], out0[idx])
    names(coefs) <- c("gamma", "lambda", "intercept", "rss")
  }
  if (is.numeric(intercept)) {
    intrcpt <- intercepts[idx[3]]
  } else if (isFALSE(intercept)) {
    intrcpt <- 0
  }
  y <- dtem_model_arma(as.vector(x[,1]), events, gammas[idx[1]], lambdas[idx[2]], intrcpt)

  out <- list(coefs = coefs,  rss = out0, y = y)
  class(out) <- c("DTE", "list")
  return(out)
}

#' @export 
print.DTE <- function(x, ...) {
  cat("Decaying Trend-after-Event Regression: \n")
  print(x$coefs)
} 




#' Decaying Trend-after-Event (DTE) Model
#'
#' Generates a data frame of values \eqn{x(t)} of a decaying trend-after-event model (see \code{\link[arkhaia]{DTE}}) given a range of \eqn{t}, and specified values of \eqn{\gamma, \lambda, \beta_0}. 
#' 
#' @param x  A vector giving samples range of \eqn{t} for computing \eqn{x(t)}.
#' @param events A vector of the time indices of the events, \eqn{t_1, \ldots, t_{n_r}}.
#' @param gamma The rate parameter \eqn{\gamma}.
#' @param lambda The decay parameter \eqn{\lambda}.
#' @param intercept The value of the intercept \eqn{\beta_0}. Default is \code{0}.
#' @param label Default is \code{"model"}.
#' @returns A \code{\link[arkhaia]{time_series}} object containing \eqn{t, x(t)}.
#' 
#' @export
DTE_model <- function(x = NULL, events = NULL, gamma = NULL, lambda = NULL, intercept = 0, label = "model") {
    UseMethod("DTE_model")
}

#' @rdname DTE_model
#' @export
DTE_model.numeric <- function(x = NULL, events = NULL, gamma = NULL, lambda = NULL, intercept = 0, label = "model") {
  if (is.null(x) | is.null(gamma) | is.null(events) | is.null(lambda) | is.null(intercept)) {
    stop("one or more inputs is NULL.")
  }
  if (!(inherits(x, "numeric") & inherits(events, "numeric") & inherits(gamma, "numeric") & inherits(lambda, "numeric") & inherits(intercept, "numeric") )) {
    stop("inputs must be numeric.")
  } 

  y <- dtem_model_arma(x, events, gamma, lambda, intercept)

  out <- data.frame(t = x, x = y, variate =  rep(label, length(x)))
  class(out) <- c("time_series", "data.frame")
  return(out)
}




#' Create a Time Series Object
#'
#' Creates an object of class \code{time_series}. Input may be given as a matrix or data frame, by giving a filename for a \code{csv} file in the working directory, or directly from numeric vectors. The output consists of a \code{data.frame} of class \code{time_series}, in which the first column contains time indices (\code{t}), the second the value of observations (\code{x}), and the third contains a label as a factor column (\code{variate}). Multiple time series may be contained in the same \code{time_series} object, distinguished by different labels in the \code{variate} column.
#' 
#' @param input A matrix or data frame; or a filename given as character.
#' @param t A numeric vector of time indices; if used, also requires also input \code{x}.
#' @param x A numeric vector of values observed at time indices in \code{t}. 
#' @param variate The label of the variate. If none is given, default is \code{"x"}.
#' @param log Whether to take the logarithm of observations for \code{x} (default is \code{FALSE}).
#' @param inverse Whether to use the inverse of observations (default is \code{FALSE}). If both \code{log} and \code{inverse} are true, the log inverse (\eqn{\log(1/x)}) is used.
#' @param standard Whether to standardize the observations, using \eqn{z = (x -\bar{x})/s}, grouped by variate (default is \code{FALSE}). This operation is performed after \code{log} and/or \code{inverse}.
#' @param ... Additional arguments for importing from csv.
#' \itemize{
#'  \item \code{header} If a filename, whether the csv file contains a header (default \code{TRUE}).
#'  \item \code{tabular} If a filename, whether the data are presented in a tabular fonrmat, as opposed to "long" (tidyverse) format (default \code{TRUE}). 
#' } 
#' 
#' @examples
#' idx <- runif(100,0,100)
#' x <- cumsum(rnorm(100,0,1))
#' label <- rep("x", 100)
#' mat <- matrix(c(idx, x, label), ncol = 3)
#' time_series(mat)
#' 
#' dat <- data.frame(idx, x, label)
#' time_series(dat)
#' 
#' time_series(t = idx, x = x, variate = label)
#'  
#' @returns A time_series object.
#' 
#' @export
time_series <- function(input, t = NULL, x = NULL, variate = NULL, log = FALSE, inverse = FALSE, standard = FALSE, ...) {
  UseMethod("time_series")
}
#' 
#' @rdname time_series
#' @export
time_series.matrix <- function(input, t = NULL, x = NULL, variate = NULL, log = FALSE, inverse = FALSE, standard = FALSE, ...) {
  out <- time_series.data.frame(input, log = log, inverse = inverse, standard = standard)
  return(out)
}
#' 
#' @rdname time_series
#' @export
time_series.data.frame <- function(input, t = NULL, x = NULL, variate = NULL, log = FALSE, inverse = FALSE, standard = FALSE, ...) {
  out <- input
  if (NA %in% out) {
    stop('input cannot contain NA')
  }
  if (ncol(out) == 2) {
    out <- data.frame(t = as.numeric(out[,1]), x = as.numeric(out[,2]), variate = factor(rep("x", nrow(out))))
  } else if (ncol(out) == 3) {
    out <- data.frame(t = as.numeric(out[,1]), x = as.numeric(out[,2]), variate = factor(as.character(out[,3])))
  } else {
    stop('invalid dimensions. If reading from csv check whether "tabular = TRUE" should be used')
  }
  if (isTRUE(inverse)) {
    out$x <- 1/(out$x)
  }
  if (isTRUE(log)) {
    out$x <- log(out$x)
  }
  if (isTRUE(standard)) {
    out$x <- array2DF(tapply(out$x, out$variate, scale))$Value
    colnames(out) <- c("t", "z", "variate")
  }
  class(out) <- c("time_series", "data.frame")
  return(out)
}
#' 
#' @rdname time_series
#' @export
time_series.character <- function(input, t = NULL, x = NULL, variate = NULL, log = FALSE, inverse = FALSE, standard = FALSE, ...) {
  out <- input
  other <- list(...)
  if (!"header" %in% names(other)) {
    header <- FALSE
  } else {
    header <- other$header
  }
  if (!"tabular" %in% names(other)) {
    tabular <- FALSE
  } else {
    tabular <- other$tabular
  }
  out <- utils::read.csv(out, header = header)
  if (isTRUE(tabular)) {
    out <- data.frame(out[1], utils::stack(out[2:ncol(out)]))
  }
  out <- out[!is.na(out[,2]),]
  rownames(out) <- NULL
  out <- time_series.data.frame(input = out, log = log, inverse = inverse, standard = standard)
  return(out)
}
#' 
#' @rdname time_series
#' @export
time_series.numeric <- function(input = NULL, t = NULL, x = NULL, variate = NULL, log = FALSE, inverse = FALSE, standard = FALSE, ...) {
  if (is.null(t) | is.null(x)) {
    stop("no input given; t and/or x are NULL")
  }
  if (length(t) != length(x)) {
    stop("t and x are of different length")
  }
  if (is.null(variate)) {
    variate <- rep("x", length(t))
  } else {
    if (length(variate) == 1) {
      variate <- rep(variate, length(t))
    } else {
      if (length(variate) != length(t)) {
        stop("t and variate are of different length")
      }
    }
  }
  input <- data.frame(t = t, x = x, variate = variate)
  out <- time_series.data.frame(input = input, log = log, inverse = inverse, standard = standard)
  return(out)
}

#' @export 
plot.time_series <- function(x, ...) {
  if (names(x)[2] == "x") {
    plot(x$t, x$x, ...)
  } else if (names(x)[2] == "z") {
    plot(x$t, x$z, ...)
  }
}



#' Beta Distribution - Highest Density Region (HDR)
#' 
#' Given parameters \eqn{\alpha} and \eqn{\beta}, and the amount of probability to be contained in the region of highest density, will return the lower and upper bounds of the highest density region using a numerical approach. The HDR will not be estimated if both \eqn{\alpha, \beta < 1}. 
#' 
#' If \eqn{\alpha < 1} or \eqn{\beta < 1}, the integral of the p.d.f. will be improper, but the HDR can still be estimated. The most probable outcome will approach either 0 or 1, though with the p.d.f. \eqn{f(x) \rightarrow \infty}.
#' 
#' @param alpha The parameter \eqn{\alpha}.
#' @param beta The parameter \eqn{\beta}.
#' @param prob The amount of probability to be contained in the HDR.
#' @param grid The interval of the sampling grid to estimate the HDR. Default is \code{0.001}.
#'  
#' @returns Lower and upper bounds of the HDR.
#' 
#' @export
betaHDR <- function(alpha, beta, prob, grid = 0.001) {
  UseMethod("betaHDR")
}
#' 
#' @rdname betaHDR
#' @export
betaHDR.numeric <- function(alpha, beta, prob, grid = 0.001) {
  if (prob >= 1) {
    stop('prob must be less than 1.')
  }
  if (length(alpha) == 2) {
    alpha <- alpha[1]
    beta <- beta[2]
  }
  if (!inherits(beta, "numeric") | length(beta) > 1) {
    stop('invalid input for beta.')
  }
  if (alpha == 1.0 & beta == 1.0) {
    stop("continuous uniform distribution. No unique HDR.")
  }
  if (alpha == 0 | beta == 0) {
    stop("alpha, beta cannot equal 0.")
  }
  if (alpha < 1.0 & beta < 1.0) {
    stop("both alpha and beta cannot be < 1.")
  }
  x <- seq(0, 1, by = grid)
  if (alpha > 1 & beta > 1) {
    y <- stats::dbeta(x, alpha, beta)
    argmax <- x[which.max(y)]
    y_seq <- seq(0, max(y), by = grid)
    chk <- TRUE
    idx <- 0
    for (i in length(y_seq):1) {
      if (isTRUE(chk)) {
        pr <- sum(y[y_seq[i] < y]) * grid
        if (prob < pr) {
          chk <- FALSE
        }
        idx <- i
      }
    }

    x3 <- max(x[y_seq[idx] < y])
    x2 <- min(x[y_seq[idx] < y])
    x4 <- x3 + grid
    x1 <- x2 - grid
    y <-  stats::dbeta(c(x1,x2,x3,x4), alpha, beta)

    if (x1 > 0) {
      L <- stats::approx(c(y[1], y[2]), y = c(x1, x2), xout = y_seq[idx])$y
    } else {
      L <- 0
    }
    if (x4 < length(x)) {
      U <- stats::approx(c(y[4], y[3]), y = c(x4, x3), xout = y_seq[idx])$y
    } else {
      U <- 1
    }
  } else if (alpha <= 1.0 & beta >= 1.0) {
    x <- x[x > 0]
    y <- stats::dbeta(x, alpha, beta)
    y_seq <- seq(0, max(y), by = grid)
    chk <- TRUE
    idx <- 0
    for (i in 1:length(y_seq)) {
      if (isTRUE(chk)) {
        pr <- sum(y[y < y_seq[i]]) * grid
        if (1 - prob < pr) {
          chk <- FALSE
        }
        idx <- i
      }
    }
    argmax <- 0.0
    L <- 0
    U <- min(x[y < y_seq[idx]])
  } else if (alpha >= 1.0 & beta <= 1.0) {
    x <- x[x < 1]
    y <- stats::dbeta(x, alpha, beta)
    y_seq <- seq(0, max(y), by = grid)
    chk <- TRUE
    idx <- 0
    for (i in 1:length(y_seq)) {
      if (isTRUE(chk)) {
        pr <- sum(y[y < y_seq[i]]) * grid
        if (1 - prob < pr) {
          chk <- FALSE
        }
        idx <- i
      }
    }
    argmax <- 1.0
    L <- max(x[y < y_seq[idx]])
    U <- 1
  }

  out <- c(L, U, argmax)
  names(out) <- c("lower", "upper", "argmax")
  return(out)
}



#' Standardize Time Series by Period Breaks
#'
#' For a \code{\link[arkhaia]{time_series}} object and a vector of time indices which constitute period breaks, returns another \code{\link[arkhaia]{time_series}} in which observations are standardized internally to their period. Breaks create half-open intervals, as either the end of a period or its start. For an end, a break at \eqn{t_i} creates two periods, \eqn{[t_0, t_i ], (t_i, t_n]}, whereas the start (the default) creates two periods  \eqn{[t_0, t_i), [t_i, t_n]}.
#' 
#' @param x A \code{\link[arkhaia]{time_series}} object.
#' @param breaks A vector of the time indices of the period breaks.
#' @param start Whether the breaks are the start or end of a period. If \code{TRUE} (the default) the 
#' 
#' @examples
#' x <- time_series(t = 1:10, x = c(rnorm(5, mean = 3, sd = 4), rnorm(5, mean = -1, sd = 0.5) ))
#' standardize_epoch(x, breaks = 5, start = FALSE)
#' 
#' @returns A time_series object.
#' 
#' @export
standardize_epoch <- function(x, breaks = NULL, start = TRUE) {
  UseMethod("standardize_epoch")
}
#' 
#' @rdname standardize_epoch
#' @export
standardize_epoch.time_series <- function(x, breaks = NULL, start = TRUE) {
  x$variate <- factor(x$variate)
  if (is.null(breaks) | !is.numeric(breaks)) {
    stop('breaks must be numeric vector.')
  }
  if (length(breaks) < 1) {
    stop('breaks must have at least one element.')
  }
  colnames(x) <- c("t", "x", "variate")
  breaks <- sort(breaks)
  epoch <- numeric(nrow(x))
  if (length(breaks) > 1) {
    epoch[x$t < breaks[1]] <- 1
    epoch[x$t > breaks[length(breaks)]] <- length(breaks) + 1
    if (identical(start, TRUE) ) {
      for (i in 2:length(breaks)) {
        epoch[breaks[i-1] <= x$t & x$t < breaks[i]] <- i
      }
    } else if (identical(start, FALSE) ) {
      for (i in 2:length(breaks)) {
        epoch[breaks[i-1] < x$t & x$t <= breaks[i]] <- i
      }
    } else {
      stop('start must be TRUE or FALSE.')
    }
  } else if (length(breaks) == 1) {
    if (identical(start, TRUE) ) {
      epoch[x$t < breaks] <- 1
      epoch[x$t >= breaks] <- 2
    } else if (identical(start, FALSE) ) {
      epoch[x$t <= breaks] <- 1
      epoch[x$t > breaks] <- 2
    } else {
      stop('start must be TRUE or FALSE.')
    }
  }
  x$epoch <- factor(paste(x$variate, epoch))
  z <- array2DF(tapply(x$x, x$epoch, scale))$Value
  out <- data.frame(t = x$t, z = z, variate = x$variate)
  class(out) <- c("time_series", "data.frame")
  return(out)
}



