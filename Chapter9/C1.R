rm(list=ls())
## ---- Simulated data -------------------------------------------
set.seed(2024)
n <- 100
beta_true <- c(0.5, 0.8)              # true (beta0, beta1)
z <- runif(n, -1.5, 1.5)
y <- rpois(n, exp(beta_true[1] + beta_true[2] * z))
cat("n =", n, "  sum(y) =", sum(y), "  range(y) =", range(y), "\n")
W <- cbind(1, z)                  # design matrix, rows (1, z_i)
Q <- diag(c(0.01, 0.01))          # prior precision of (beta0, beta1)

## ---- Log-posterior, gradient and negative Hessian -------------
h <- function(B) {
  eta <- drop(W %*% B)
  -0.5 * sum(B * (Q %*% B)) + sum(y * eta - exp(eta))
}
grad <- function(B) drop(-Q %*% B + t(W) %*% (y - exp(drop(W %*% B))))
negH <- function(B) Q + t(W) %*% (exp(drop(W %*% B)) * W)

## ---- Step 2: mode by Newton-Raphson and Gaussian approximation
B <- c(0, 0)
iter <- 0
repeat {
  iter <- iter + 1
  step <- solve(negH(B), grad(B))
  B <- B + step
  if (max(abs(step)) < 1e-10) break
}
B_star <- B
H      <- negH(B_star)
Sigma  <- solve(H)
sd_G   <- sqrt(diag(Sigma))

cat("Newton-Raphson iterations:", iter, "\n")
cat("Posterior mode B*:", round(B_star, 3), "\n\n")
cat("Negative Hessian H:\n");  print(round(H, 3))
cat("\nCovariance H^{-1}:\n");  print(round(Sigma, 3))
cat("\nPosterior correlation:", round(cov2cor(Sigma)[1, 2], 3), "\n\n")

## ---- Exact posterior on a fine grid (for checking) -------------
## grid centred at the mode, +/- 6 approximate posterior sds
d  <- 0.001
b0 <- seq(B_star[1] - 6 * sd_G[1], B_star[1] + 6 * sd_G[1], by = d)
b1 <- seq(B_star[2] - 6 * sd_G[2], B_star[2] + 6 * sd_G[2], by = d)
logp <- outer(b0, b1, Vectorize(function(a, b) h(c(a, b))))
P <- exp(logp - max(logp)); P <- P / sum(P)   # grid probabilities
exact0 <- rowSums(P) / d                       # density of beta0
exact1 <- colSums(P) / d                       # density of beta1

## ---- Full Laplace approximation for each coefficient ----------
## Fix one coefficient at t, find the conditional mode of the
## other by Newton-Raphson, apply a 1-D Laplace approximation.
full_laplace <- function(grid, which_fixed) {
  logg <- sapply(grid, function(t) {
    a <- B_star[3 - which_fixed]               # start at joint mode
    for (k in 1:50) {
      Bt <- if (which_fixed == 2) c(a, t) else c(t, a)
      g  <- grad(Bt)[3 - which_fixed]
      C  <- negH(Bt)[3 - which_fixed, 3 - which_fixed]
      a  <- a + g / C
      if (abs(g / C) < 1e-12) break
    }
    Bt <- if (which_fixed == 2) c(a, t) else c(t, a)
    h(Bt) - 0.5 * log(negH(Bt)[3 - which_fixed, 3 - which_fixed])
  })
  p <- exp(logg - max(logg))
  p / sum(p) / d                                 # normalised density
}
LA0 <- full_laplace(b0, 1)
LA1 <- full_laplace(b1, 2)

## ---- Posterior summaries --------------------------------------
summ_dens <- function(x, dens) {
  p <- dens * d; p <- p / sum(p); cp <- cumsum(p)
  m <- sum(x * p)
  c(mean = m, sd = sqrt(sum(p * (x - m)^2)),
    q0.025 = x[which(cp >= 0.025)[1]], q0.975 = x[which(cp >= 0.975)[1]])
}
summ_gauss <- function(m, s)
  c(mean = m, sd = s, q0.025 = m - qnorm(0.975) * s, q0.975 = m + qnorm(0.975) * s)

res <- rbind(
  "beta0 Gaussian"     = summ_gauss(B_star[1], sd_G[1]),
  "beta0 full Laplace" = summ_dens(b0, LA0),
  "beta0 exact"        = summ_dens(b0, exact0),
  "beta1 Gaussian"     = summ_gauss(B_star[2], sd_G[2]),
  "beta1 full Laplace" = summ_dens(b1, LA1),
  "beta1 exact"        = summ_dens(b1, exact1))
print(round(res, 3))

## ---- Plots -----------------------------------------------------
cols <- c(exact = "black", gauss = "#D55E00", la = "#0072B2")

par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.5, 1))

## (a) Data and fitted mean curve with 95% band (Gaussian approx.)
zz  <- seq(min(z), max(z), length.out = 200)
Wz  <- cbind(1, zz)
eta_m  <- drop(Wz %*% B_star)
eta_sd <- sqrt(rowSums((Wz %*% Sigma) * Wz))
plot(z, y, pch = 19, col = "grey40", ylim = c(0, max(y) + 1), xlab = "z", ylab = "y",
     main = "(a) Data and fitted mean")
polygon(c(zz, rev(zz)),
        c(exp(eta_m - 1.96 * eta_sd), rev(exp(eta_m + 1.96 * eta_sd))),
        col = adjustcolor(cols["gauss"], 0.2), border = NA)
lines(zz, exp(eta_m), lwd = 2, col = cols["gauss"])
points(z, y, pch = 19, col = "grey40")
lines(zz, exp(beta_true[1] + beta_true[2] * zz), lty = 3, lwd = 2)
legend("topleft", c("observed counts", "exp(eta*) with 95% band", "true mean"),
       pch = c(19, NA, NA), lty = c(NA, 1, 3), lwd = c(NA, 2, 2),
       col = c("grey40", cols["gauss"], "black"), bty = "n")

## (b) Joint posterior: exact contours vs Gaussian approximation
lev  <- c(0.5, 0.9, 0.99)
## exact highest-density contour levels
ps   <- sort(P, decreasing = TRUE)
cut  <- sapply(lev, function(l) ps[which(cumsum(ps) >= l)[1]])
contour(b0, b1, P, levels = cut, drawlabels = FALSE, lwd = 2,
        xlim = range(b0[abs(b0 - B_star[1]) < 4 * sd_G[1]]),
        ylim = range(b1[abs(b1 - B_star[2]) < 4 * sd_G[2]]),
        xlab = expression(beta[0]), ylab = expression(beta[1]),
        main = "(b) Joint posterior")
## Gaussian contours (ellipses)
Si <- solve(Sigma)
G  <- outer(b0, b1, Vectorize(function(a, b) {
  v <- c(a, b) - B_star; drop(t(v) %*% Si %*% v)
}))
contour(b0, b1, G, levels = qchisq(lev, 2), drawlabels = FALSE,
        lwd = 2, lty = 2, col = cols["gauss"], add = TRUE)
points(B_star[1], B_star[2], pch = 4, cex = 1.5, lwd = 2)
points(beta_true[1], beta_true[2], pch = 17, cex = 1.3, col = "darkgreen")
legend("topright", c("exact", "Gaussian approx.", "mode B*", "true value"),
       lty = c(1, 2, NA, NA), pch = c(NA, NA, 4, 17), lwd = 2,
       col = c(cols["exact"], cols["gauss"], "black", "darkgreen"), bty = "n")

## (c) Marginal of beta0
plot(b0, exact0, type = "l", lwd = 3, col = cols["exact"],
     xlim = B_star[1] + c(-4, 4) * sd_G[1], xlab = expression(beta[0]),
     ylab = "Posterior density", main = expression("(c) Marginal of " * beta[0]))
lines(b0, dnorm(b0, B_star[1], sd_G[1]), lwd = 2, lty = 2, col = cols["gauss"])
lines(b0, LA0, lwd = 2, lty = 3, col = cols["la"])
abline(v = beta_true[1], col = "darkgreen", lty = 4)
legend("topleft", c("exact", "Gaussian", "full Laplace"),
       lty = c(1, 2, 3), lwd = c(3, 2, 2), col = cols, bty = "n")

## (d) Marginal of beta1
plot(b1, exact1, type = "l", lwd = 3, col = cols["exact"],
     xlim = B_star[2] + c(-4, 4) * sd_G[2], xlab = expression(beta[1]),
     ylab = "Posterior density", main = expression("(d) Marginal of " * beta[1]))
lines(b1, dnorm(b1, B_star[2], sd_G[2]), lwd = 2, lty = 2, col = cols["gauss"])
lines(b1, LA1, lwd = 2, lty = 3, col = cols["la"])
abline(v = beta_true[2], col = "darkgreen", lty = 4)
legend("topleft", c("exact", "Gaussian", "full Laplace"),
       lty = c(1, 2, 3), lwd = c(3, 2, 2), col = cols, bty = "n")

 
