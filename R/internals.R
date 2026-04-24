# ============================================================================
# npfseir: internal helpers
# ============================================================================

# Parameter bounds (compact Theta, Remark 3.1 of the paper)
.KAPPA_LO  <- 0.001; .KAPPA_HI  <- 0.500
.SIGMA_LO  <- 0.001; .SIGMA_HI  <- 2.000
.MUPSI_LO  <- -4.0;  .MUPSI_HI  <- 2.0


# ----------------------------------------------------------------------------
# Exact OU transition parameters (Section 2.2, eq. 2)
# ----------------------------------------------------------------------------

#' Compute exact Ornstein-Uhlenbeck discrete-time transition parameters
#'
#' For the continuous-time OU SDE
#' \eqn{d\Psi_t = \kappa(\mu_\Psi - \Psi_t)\,dt + \sigma_\Psi\,dW_t},
#' the exact one-day transition is
#' \eqn{\Psi_n | \Psi_{n-1} \sim N(\mu_\Psi + \alpha(\Psi_{n-1}-\mu_\Psi), \tau^2)}
#' with \eqn{\alpha = e^{-\kappa}} and
#' \eqn{\tau^2 = \sigma_\Psi^2(1-e^{-2\kappa})/(2\kappa)}.
#'
#' @param kappa     Positive mean-reversion speed.
#' @param sigma_psi Positive continuous-time volatility.
#' @return A named list with elements `alpha` and `tau`.
#' @export
#' @examples
#' ou_params(kappa = 0.05, sigma_psi = 0.10)
ou_params <- function(kappa, sigma_psi) {
  alpha <- exp(-kappa)
  tau2  <- (sigma_psi^2 / (2 * kappa)) * (1 - exp(-2 * kappa))
  list(alpha = alpha, tau = sqrt(max(tau2, 0)))
}


# ----------------------------------------------------------------------------
# Prior sampling (Section 3.5)
# ----------------------------------------------------------------------------
.sample_prior <- function(K) {
  kappa  <- pmin(pmax(rgamma(K, shape = 2, rate = 40), .KAPPA_LO), .KAPPA_HI)
  sigma  <- pmin(pmax(rgamma(K, shape = 2, rate = 20), .SIGMA_LO), .SIGMA_HI)
  mu_psi <- pmin(pmax(rnorm(K, mean = log(0.3), sd = 1), .MUPSI_LO), .MUPSI_HI)
  cbind(kappa = kappa, sigma_psi = sigma, mu_psi = mu_psi)
}


# ----------------------------------------------------------------------------
# Reflect proposal into bounds
# ----------------------------------------------------------------------------
.reflect <- function(x, lo, hi) {
  if (x < lo) x <- 2 * lo - x
  if (x > hi) x <- 2 * hi - x
  pmin(pmax(x, lo), hi)
}

.jitter_theta <- function(theta, h) {
  proposal <- theta + h * rnorm(3)
  proposal[1] <- .reflect(proposal[1], .KAPPA_LO, .KAPPA_HI)
  proposal[2] <- .reflect(proposal[2], .SIGMA_LO, .SIGMA_HI)
  proposal[3] <- .reflect(proposal[3], .MUPSI_LO, .MUPSI_HI)
  proposal
}


# ----------------------------------------------------------------------------
# Jittering bandwidth
# ----------------------------------------------------------------------------
.bandwidth <- function(n, h_min = 0.01, h_max = 0.10, rho = 0.995) {
  h_min + (h_max - h_min) * rho^n
}


# ----------------------------------------------------------------------------
# Systematic resampling -- O(M)
# ----------------------------------------------------------------------------
.systematic_resample <- function(w) {
  M         <- length(w)
  positions <- (runif(1) + seq(0, M - 1)) / M
  cumw      <- cumsum(w)
  idx       <- findInterval(positions, cumw) + 1L
  pmin(pmax(idx, 1L), M)
}


# ----------------------------------------------------------------------------
# Propagate M inner state particles one step (Section 3.3 Step 1a)
# state matrix: M x 5, columns = [S, E, I, R, Psi]
# ----------------------------------------------------------------------------
.propagate_inner <- function(states, theta, fixed) {
  kappa     <- theta[1]; sigma_psi <- theta[2]; mu_psi <- theta[3]
  ou        <- ou_params(kappa, sigma_psi)
  alpha     <- ou$alpha;  tau <- ou$tau

  eps  <- fixed$eps;   gam  <- fixed$gamma
  delt <- fixed$delta; b    <- fixed$b
  N    <- fixed$N;     sc   <- fixed$sigma_comp
  M    <- nrow(states)

  S   <- states[, 1]; E <- states[, 2]
  I   <- states[, 3]; R <- states[, 4]; Psi <- states[, 5]
  beta <- exp(Psi)
  foi  <- beta * S * I / N

  noise <- matrix(rnorm(M * 5), M, 5)

  # Euler-Maruyama for compartments, reflected at zero
  nS   <- pmax(S + (b * N - foi - delt * S)    + sc * noise[, 1], 0)
  nE   <- pmax(E + (foi  - (eps + delt) * E)   + sc * noise[, 2], 0)
  nI   <- pmax(I + (eps * E - (gam + delt) * I)+ sc * noise[, 3], 0)
  nR   <- pmax(R + (gam * I - delt * R)         + sc * noise[, 4], 0)

  # Exact OU transition (no Euler error)
  nPsi <- mu_psi + alpha * (Psi - mu_psi) + tau * noise[, 5]

  cbind(nS, nE, nI, nR, nPsi)
}


# ----------------------------------------------------------------------------
# Poisson log-likelihood for M particles (Section 3.3 Step 1b)
# ----------------------------------------------------------------------------
.log_lik <- function(states, obs_n, fixed) {
  lam <- pmax(fixed$q * fixed$eps * states[, 2], 1e-10)
  obs_n * log(lam) - lam     # omit log(obs_n!) constant
}


# ----------------------------------------------------------------------------
# Weighted empirical quantiles
# ----------------------------------------------------------------------------
.wquantile <- function(x, w, probs = c(0.025, 0.5, 0.975)) {
  ord  <- order(x)
  cw   <- cumsum(w[ord])
  sapply(probs, function(p) x[ord[which(cw >= p)[1]]])
}
