# Computational Statistics - Topic 06: Lee-Carter mortality model
# Points 1 to 5

setwd("C:/Users/Seif Jaber/Downloads/cs_mortality_project")

# run_points_1_2 = FALSE : skip points 1-2 and start from mortality_clean.rds
#                          (the file that the points 1-2 code below already saved)
# run_points_1_2 = TRUE  : re-run points 1-2 from the raw HMD files
#                          (needs the 'deaths' and 'exposures' folders)
run_points_1_2 <- FALSE

if (run_points_1_2) {

# =================================================================
# POINTS 1-2 (teammate's code, unchanged)
# =================================================================

#computational statistics: mortality forecasting (lee-carter)



setwd("/Users/albertzorka/Desktop/MSc/1.st semester/Computational_Statistics")



#step 1.

# Download the 1x1 Exposure to risk and number of deaths data for all countries in HMD
E <- read.table("exposures/Exposures_1x1/Exposures_1x1.txt",header = TRUE,skip = 2)
D <- read.table("deaths/Deaths_1x1/deaths_1x1.txt",header = TRUE,skip = 2)

#file.exists("exposures/Exposures_1x1/Exposures_1x1.txt")

# Identify populations with data available from 1960
keep_populations <- intersect(
  unique(E$PopName[E$Year == 1960]),
  unique(D$PopName[D$Year == 1960])
)
# Keep selected populations
E <- E[E$PopName %in% keep_populations, ]
D <- D[D$PopName %in% keep_populations, ]
# Restrict years to 1960-2019
E <- E[E$Year >= 1960 & E$Year <= 2019, ]
D <- D[D$Year >= 1960 & D$Year <= 2019, ]
# Separate female and male exposure data
E_Female <- E[, c("PopName", "Year", "Age", "Female")]
E_Male   <- E[, c("PopName", "Year", "Age", "Male")]
names(E_Female)[4] <- "Female_E"
names(E_Male)[4]   <- "Male_E"
# Separate female and male deaths data
D_Female <- D[, c("PopName", "Year", "Age", "Female")]
D_Male   <- D[, c("PopName", "Year", "Age", "Male")]
names(D_Female)[4] <- "Female_D"
names(D_Male)[4]   <- "Male_D"



#step 2



years <- 1960:2019
sexes <- c("Female", "Male")

#one table per sex with the columns popName, year, age, d, e
combine <- function(deaths, exposures) {
  x <- merge(deaths, exposures, by = c("PopName", "Year", "Age"))
  names(x)[4:5] <- c("D", "E")

  #missing values are coded: "." -> these columns are read as text
  x$D <- as.numeric(x$D)
  x$E <- as.numeric(x$E)

  #age is text because the last hmd age is "110+"
  x$Age <- as.integer(sub("+", "", x$Age, fixed = TRUE))

  x[order(x$PopName, x$Year, x$Age), ]
}

data_sex <- list(Female = combine(D_Female, E_Female),
                 Male   = combine(D_Male,   E_Male))

#step 1 keeps every population observed in 1960
#year up to 2019: 
#a_x: average over the years used
#b_x: estimated from the changes over those years

n_years <- tapply(data_sex$Female$Year, data_sex$Female$PopName,
                  function(y) length(unique(y)))
complete <- names(n_years)[n_years == length(years)]

#remove overlapping series (no person is counted twice)
overlapping <- c("FRACNP", "GBRTENW", "GBRCENW", "GBR_SCO", "GBR_NIR",
                 "NZL_MA", "NZL_NM")
populations <- sort(setdiff(complete, overlapping))

cat("\npopulations analysed:", length(populations), "\n")
print(populations)

data_sex <- lapply(data_sex, function(x) x[x$PopName %in% populations, ])


for (s in sexes) {
  x <- data_sex[[s]]
  #complete grid: every population, year and age (0, ..., 110) exactly once
  cat("\n---", s, "---\n")
  cat("missing deaths / exposures:  ", sum(is.na(x$D)), "/", sum(is.na(x$E)), "\n")
  stopifnot(!anyNA(x$D), !anyNA(x$E))
  cat("negative deaths / exposures: ", sum(x$D < 0), "/", sum(x$E < 0), "\n")
  cat("zero deaths / zero exposure: ", sum(x$D == 0), "/", sum(x$E == 0), "\n")
  cat("deaths > 0 with exposure 0:  ", sum(x$D > 0 & x$E == 0), "\n")
  cat("deaths > exposure (E > 0):   ", sum(x$D > x$E & x$E > 0), "\n")
  #hmd redistributes deaths of unknown age -> so counts need not be integers.
  #this matters for step 3: dpois() should not be used on these values.
  cat("non-integer death counts:    ", sum(x$D != round(x$D)), "\n")
}

#where are the zero-death cells?
zero_by_pop <- sapply(data_sex, function(x) tapply(x$D == 0, x$PopName, sum))
cat("\nzero-death cells per population (largest first):\n")
print(head(zero_by_pop[order(-rowSums(zero_by_pop)), ], 10))

#sum deaths and exposures over all ages >= cutoff (ages below are unchanged)
group_ages <- function(x, cutoff) {
  aggregate(x[, c("D", "E")],
            by = list(Age     = pmin(x$Age, cutoff),
                      Year    = x$Year,
                      PopName = x$PopName),
            FUN = sum)
}

#for each candidate cut-off: how sparse are the old ages?
assess_cutoff <- function(cutoff) {
  do.call(rbind, lapply(sexes, function(s) {
    g   <- group_ages(data_sex[[s]], cutoff)
    top <- g$Age == cutoff
    data.frame(
      cutoff              = cutoff,
      sex                 = s,
      zero_exposure_cells = sum(g$E == 0),
      zero_death_cells_50 = sum(g$D[g$Age >= 50] == 0),
      min_deaths_open     = min(g$D[top]),
      share_open_under_10 = mean(g$D[top] < 10),
      max_rate_open       = max(g$D[top] / g$E[top])
    )
  }))
}

cutoff_table <- do.call(rbind, lapply(c(80, 85, 90, 95, 100), assess_cutoff))
cat("\ncomparison of candidate open age groups:\n")
print(cutoff_table, row.names = FALSE, digits = 3)

#plot for cutoff - this can be deleted
m <- t(sapply(sexes, function(s)
  cutoff_table$min_deaths_open[cutoff_table$sex == s]))
colnames(m) <- unique(cutoff_table$cutoff)

png("cutoff_plot.png", width = 1600, height = 1000, res = 200)
b <- barplot(m, beside = TRUE, col = c( "plum3", "powderblue"),
             ylim = c(0, 230), legend.text = sexes,
             xlab = "Open age group starts at",
             ylab = "Smallest yearly deaths in open group")
text(b, m, round(m), pos = 3, cex = 0.7)
dev.off()

#cutoff age:90
age_max <- 90

grouped <- lapply(data_sex, group_ages, cutoff = age_max)

#atore it as age x year matrices
ages <- 0:age_max

to_matrix <- function(x, pop, column) {
  x <- x[x$PopName == pop, ]
  x <- x[order(x$Year, x$Age), ]          
  stopifnot(nrow(x) == length(ages) * length(years))
  matrix(x[[column]], nrow = length(ages), ncol = length(years),
         dimnames = list(age = ages, year = years))
}

#access as, for example: mort$HUN$Male$D  and  mort$HUN$Male$E
mort <- lapply(setNames(populations, populations), function(pop) {
  lapply(setNames(sexes, sexes), function(s) {
    list(D = to_matrix(grouped[[s]], pop, "D"),
         E = to_matrix(grouped[[s]], pop, "E"))
  })
})

#some visualization

#log deathrate, with zero-death cells shown as gaps
log_rate <- function(pop, s, year) {
  d <- mort[[pop]][[s]]$D[, as.character(year)]
  e <- mort[[pop]][[s]]$E[, as.character(year)]
  ifelse(d > 0, log(d / e), NA)
}

pdf("step2_diagnostics.pdf", width = 10, height = 5)

#hungary against all other populations in three years
for (year in c(1960, 1990, 2019)) {
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  for (s in sexes) {
    others <- sapply(setdiff(populations, "HUN"), log_rate, s = s, year = year)
    matplot(ages, others, type = "l", lty = 1, col = "azure4",
            xlab = "Age (90 = 90+)", ylab = "log death rate",
            main = paste(s, year))
    lines(ages, log_rate("HUN", s, year), col = "deeppink", lwd = 2)
    legend("topleft", c("Hungary", "Other populations"),
           col = c("deeppink", "azure4"), lwd = 2, bty = "n")
  }
}

#data quality: a large population, hungary and the two smallest ones
for (pop in intersect(c("USA", "HUN", "LUX", "ISL"), populations)) {
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  for (s in sexes) {
    rates <- sapply(c(1960, 1990, 2019), log_rate, pop = pop, s = s)
    matplot(ages, rates, type = "l", lty = 1, col = c("black", "royalblue3", "indianred"),
            xlab = "Age (90 = 90+)", ylab = "log death rate",
            main = paste(pop, s))
    legend("topleft", c("1960", "1990", "2019"),
           col = c("black", "royalblue3", "indianred"), lwd = 1, bty = "n")
  }
}

dev.off()

saveRDS(mort, "mortality_clean.rds")
cat("\ndone: mortality_clean.rds and step2_diagnostics.pdf\n")


#it was just to check
#mort <- readRDS("/Users/albertzorka/Desktop/MSc/1.st semester/Computational_Statistics/mortality_clean.rds")

#names(mort)                 
#mort$HUN$Male$D[1:5, 1:5]   

}

# =================================================================
# POINTS 3-5 (built on the mortality list from points 1-2)
# =================================================================

mort <- readRDS("mortality_clean.rds")

populations <- names(mort)
sexes  <- c("Female", "Male")
ages   <- 0:90                # 90 means 90+
years  <- 1960:2019
n_pop  <- length(populations)
n_age  <- length(ages)
n_year <- length(years)

# ---------------------------------------------------------------
# POINT 3: negative log-likelihood (Poisson) and its gradient
# ---------------------------------------------------------------
# D ~ Poisson(mu),  log mu = log E + a_x + b_x * k_t
# constraints built in: last b = 1 - sum(other b), last k = -sum(other k)
# theta = (a[1:91], b[1:90], k[1:59])  -> 240 parameters

neg_log_lik <- function(theta, D, E) {
  n_age  <- nrow(D)
  n_year <- ncol(D)
  a <- theta[1:n_age]
  b <- theta[(n_age + 1):(2 * n_age - 1)]
  k <- theta[(2 * n_age):(2 * n_age + n_year - 2)]
  b <- c(b, 1 - sum(b))
  k <- c(k, -sum(k))

  b_matrix <- matrix(b, nrow = n_age, ncol = n_year)
  k_matrix <- matrix(k, nrow = n_age, ncol = n_year, byrow = TRUE)
  log_mu <- log(E) + a + b_matrix * k_matrix

  -sum(D * log_mu - exp(log_mu))      # log(D!) dropped (constant)
}

gradient <- function(theta, D, E) {
  n_age  <- nrow(D)
  n_year <- ncol(D)
  a <- theta[1:n_age]
  b <- theta[(n_age + 1):(2 * n_age - 1)]
  k <- theta[(2 * n_age):(2 * n_age + n_year - 2)]
  b <- c(b, 1 - sum(b))
  k <- c(k, -sum(k))

  b_matrix <- matrix(b, nrow = n_age, ncol = n_year)
  k_matrix <- matrix(k, nrow = n_age, ncol = n_year, byrow = TRUE)
  r <- D - E * exp(a + b_matrix * k_matrix)       # residuals

  grad_a <- -apply(r, 1, sum)
  grad_b <- -apply(r * k_matrix, 1, sum)
  grad_k <- -apply(r * b_matrix, 2, sum)

  c(grad_a,
    grad_b[1:(n_age - 1)]  - grad_b[n_age],
    grad_k[1:(n_year - 1)] - grad_k[n_year])
}

# quick check: analytic gradient vs numerical slope (Hungary, female)
D <- mort$HUN$Female$D
E <- mort$HUN$Female$E
theta_test <- c(log(apply(D, 1, sum) / apply(E, 1, sum)), rep(1 / n_age, n_age - 1), rep(0, n_year - 1))
h <- 1e-5
theta_plus  <- theta_test; theta_plus[61]  <- theta_plus[61]  + h
theta_minus <- theta_test; theta_minus[61] <- theta_minus[61] - h
cat("gradient check:", (neg_log_lik(theta_plus, D, E) - neg_log_lik(theta_minus, D, E)) / (2 * h),
    "vs", gradient(theta_test, D, E)[61], "\n")


# ---------------------------------------------------------------
# POINT 4: maximum likelihood with optim for every population and sex
# ---------------------------------------------------------------

n_par <- 2 * n_age + n_year - 2

est_a <- array(NA, dim = c(n_pop, n_age, 2), dimnames = list(populations, ages, sexes))
est_b <- est_a
est_k <- array(NA, dim = c(n_pop, n_year, 2), dimnames = list(populations, years, sexes))
theta_hat   <- array(NA, dim = c(n_par, n_pop, 2), dimnames = list(NULL, populations, sexes))
hessian_hat <- array(NA, dim = c(n_par, n_par, n_pop, 2))
convergence <- matrix(NA, n_pop, 2, dimnames = list(populations, sexes))

for (i in 1:n_pop) {
  for (s in 1:2) {
    D <- mort[[populations[i]]][[sexes[s]]]$D
    E <- mort[[populations[i]]][[sexes[s]]]$E

    # starting values
    a0 <- log(apply(D, 1, sum) / apply(E, 1, sum))
    k0 <- n_age * log(apply(D, 2, sum) / apply(E * exp(a0), 2, sum))
    k0 <- k0 - mean(k0)
    theta0 <- c(a0, rep(1 / n_age, n_age - 1), k0[1:(n_year - 1)])

    fit <- optim(theta0, neg_log_lik, gradient, D = D, E = E,
                 method = "BFGS", hessian = TRUE,
                 control = list(maxit = 10000, reltol = 1e-16))

    theta_hat[, i, s]     <- fit$par
    hessian_hat[, , i, s] <- fit$hessian
    convergence[i, s]     <- fit$convergence

    b <- fit$par[(n_age + 1):(2 * n_age - 1)]
    k <- fit$par[(2 * n_age):n_par]
    est_a[i, , s] <- fit$par[1:n_age]
    est_b[i, , s] <- c(b, 1 - sum(b))
    est_k[i, , s] <- c(k, -sum(k))

    cat(populations[i], sexes[s], "convergence:", fit$convergence, "\n")
  }
}
cat("fits converged:", sum(convergence == 0), "of", 2 * n_pop, "\n")

# plots: Hungary (red) vs the other populations (grey)
pdf("points1-5_plots.pdf", width = 11, height = 7)
for (s in 1:2) {
  par(mfrow = c(1, 3))
  matplot(ages, t(est_a[, , s]), type = "l", lty = 1, col = "grey70", ylab = "a_x", main = sexes[s])
  lines(ages, est_a["HUN", , s], col = "red", lwd = 2)
  matplot(ages, t(est_b[, , s]), type = "l", lty = 1, col = "grey70", ylab = "b_x", main = sexes[s])
  lines(ages, est_b["HUN", , s], col = "red", lwd = 2)
  matplot(years, t(est_k[, , s]), type = "l", lty = 1, col = "grey70", ylab = "k_t", main = sexes[s])
  lines(years, est_k["HUN", , s], col = "red", lwd = 2)
}
dev.off()


# ---------------------------------------------------------------
# POINT 5: standard errors and 95% / 99% confidence intervals
# ---------------------------------------------------------------
# variance-covariance matrix = solve(Hessian)  (full 240 x 240 matrix)
# SE of the last b: Var(1 - sum b) = sum of the whole b-block of the matrix

se_a <- est_a
se_b <- est_a
se_b_block <- est_a        # only the a-b block inverted, for comparison
idx_a <- 1:n_age
idx_b <- (n_age + 1):(2 * n_age - 1)

for (i in 1:n_pop) {
  for (s in 1:2) {
    V <- solve(hessian_hat[, , i, s])
    se_a[i, , s] <- sqrt(diag(V)[idx_a])
    se_b[i, , s] <- c(sqrt(diag(V)[idx_b]), sqrt(sum(V[idx_b, idx_b])))

    V_block <- solve(hessian_hat[c(idx_a, idx_b), c(idx_a, idx_b), i, s])
    se_b_block[i, , s] <- c(sqrt(diag(V_block)[(n_age + 1):(2 * n_age - 1)]), NA)
  }
}

cat("all standard errors valid:", !any(is.na(se_a)) & !any(is.na(se_b)), "\n")
cat("block / full SE ratio for b: median", round(median(se_b_block / se_b, na.rm = TRUE), 3),
    " min", round(min(se_b_block / se_b, na.rm = TRUE), 3), "\n")

# confidence intervals table
z95 <- qnorm(1 - 0.05 / 2)
z99 <- qnorm(1 - 0.01 / 2)

ci_table <- data.frame()
for (i in 1:n_pop) {
  for (s in 1:2) {
    for (param in c("a", "b")) {
      if (param == "a") { est <- est_a[i, , s]; se <- se_a[i, , s] }
      if (param == "b") { est <- est_b[i, , s]; se <- se_b[i, , s] }
      ci_table <- rbind(ci_table, data.frame(
        population = populations[i], sex = sexes[s], parameter = param, age = ages,
        estimate = est, se = se,
        lower95 = est - z95 * se, upper95 = est + z95 * se,
        lower99 = est - z99 * se, upper99 = est + z99 * se))
    }
  }
}
write.csv(ci_table, "points1-5_confidence_intervals.csv", row.names = FALSE)

print(ci_table[ci_table$population == "HUN" & ci_table$age %in% c(40, 50, 60, 65, 70, 80), ],
      row.names = FALSE, digits = 4)

# check: parametric bootstrap for Hungary (simulate Poisson deaths, refit, compare SDs)
set.seed(2026)
n_boot <- 100
for (s in 1:2) {
  E <- mort$HUN[[sexes[s]]]$E
  b_matrix <- matrix(est_b["HUN", , s], nrow = n_age, ncol = n_year)
  k_matrix <- matrix(est_k["HUN", , s], nrow = n_age, ncol = n_year, byrow = TRUE)
  mu_hat <- E * exp(est_a["HUN", , s] + b_matrix * k_matrix)

  boot_a <- matrix(NA, n_boot, n_age)
  boot_b <- matrix(NA, n_boot, n_age)
  for (r in 1:n_boot) {
    D_star <- matrix(rpois(n_age * n_year, mu_hat), n_age, n_year)
    fit <- optim(theta_hat[, "HUN", s], neg_log_lik, gradient, D = D_star, E = E,
                 method = "BFGS", control = list(maxit = 10000, reltol = 1e-16))
    b <- fit$par[idx_b]
    boot_a[r, ] <- fit$par[idx_a]
    boot_b[r, ] <- c(b, 1 - sum(b))
  }
  cat("bootstrap SD / Hessian SE, Hungary", sexes[s], ": a",
      round(median(apply(boot_a, 2, sd) / se_a["HUN", , s]), 3),
      "  b", round(median(apply(boot_b, 2, sd) / se_b["HUN", , s]), 3), "\n")
}

saveRDS(list(est_a = est_a, est_b = est_b, est_k = est_k, se_a = se_a, se_b = se_b),
        "points1-5_estimates.rds")
