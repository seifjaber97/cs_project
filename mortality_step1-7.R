#computational statistics: mortality forecasting (lee-carter)
# Computational Statistics - Topic 06: Lee-Carter mortality model
# Points 1 to 6

setwd("/Users/albertzorka/Desktop/MSc/1.st semester/Computational_Statistics")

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


# ---------------------------------------------------------------
# POINT 6: does Hungary differ at ages 40, 50, 60, 65, 70, 80?
# ---------------------------------------------------------------
# For each other population c, age x, sex and parameter (a_x or b_x):
#   H0: Hungary = c        (two-sided Wald test)
#   z = (est_HUN - est_c) / sqrt(se_HUN^2 + se_c^2)
# Different populations are separate data, so the estimates are independent.
#
# Multiple comparisons: 30 populations x 6 ages x 2 parameters x 2 sexes
# = 720 tests. Holm's method over all 720 keeps the probability of even one
# false rejection below 5% (or 1%), under any dependence between the tests.
#
# This section only needs the two .rds files, so it can be run on its own.

est  <- readRDS("points1-5_estimates.rds")
mort <- readRDS("mortality_clean.rds")

sexes        <- c("Female", "Male")
compare_ages <- c(40, 50, 60, 65, 70, 80)
all_pops     <- names(mort)
others       <- setdiff(all_pops, "HUN")
n_other      <- length(others)

# --- 6a: checks on the fits -------------------------------------
# score: first derivative / its approximate SD, should be close to 0 at the MLE
# phi  : Pearson dispersion, equal to about 1 if the Poisson model holds
score <- phi <- matrix(NA, length(all_pops), 2, dimnames = list(all_pops, sexes))

for (pop in all_pops) for (s in sexes) {
  D  <- mort[[pop]][[s]]$D
  E  <- mort[[pop]][[s]]$E
  b  <- est$est_b[pop, , s]
  k  <- est$est_k[pop, , s]
  mu <- E * exp(est$est_a[pop, , s] + outer(b, k))    # fitted deaths
  r  <- D - mu

  score[pop, s] <- max(abs(rowSums(r) / sqrt(rowSums(mu))),                 # a
                       abs(as.vector(r %*% k) / sqrt(as.vector(mu %*% k^2))),   # b
                       abs(as.vector(b %*% r) / sqrt(as.vector(b^2 %*% mu))))   # k
  n_free <- length(b) + length(b) + length(k) - 2                           # 240
  phi[pop, s] <- sum(r^2 / mu) / (length(D) - n_free)
}

cat("\nlargest standardised score (should be < 0.1):", max(score), "\n")
stopifnot(max(score) < 0.1)
cat("dispersion, all populations (min / median / max):",
    round(c(min(phi), median(phi), max(phi)), 2), "\n")
cat("dispersion, Hungary (female / male):", round(phi["HUN", ], 2), "\n")

# --- 6b: pairwise tests, Hungary vs each population -------------
tests <- expand.grid(other = others, age = compare_ages,
                     parameter = c("a", "b"), sex = sexes,
                     stringsAsFactors = FALSE)

# value of a_x or b_x (or its SE) for the population / age / sex of every test
pick <- function(a_array, b_array, pop) {
  index <- cbind(pop, as.character(tests$age), tests$sex)
  ifelse(tests$parameter == "a", a_array[index], b_array[index])
}
hun <- rep("HUN", nrow(tests))

tests$est_HUN   <- pick(est$est_a, est$est_b, hun)
tests$est_other <- pick(est$est_a, est$est_b, tests$other)
se_HUN          <- pick(est$se_a, est$se_b, hun)
se_other        <- pick(est$se_a, est$se_b, tests$other)

tests$diff   <- tests$est_HUN - tests$est_other      # > 0: Hungary higher
tests$z      <- tests$diff / sqrt(se_HUN^2 + se_other^2)
tests$p      <- 2 * pnorm(-abs(tests$z))
tests$p_holm <- p.adjust(tests$p, method = "holm")

# Sensitivity check: deaths vary more than Poisson (phi > 1), so the SEs are
# probably too small. Inflate each SE by sqrt(phi) (never shrink it).
phi_HUN   <- pmax(phi[cbind(hun, tests$sex)], 1)
phi_other <- pmax(phi[cbind(tests$other, tests$sex)], 1)
z_quasi   <- tests$diff / sqrt(phi_HUN * se_HUN^2 + phi_other * se_other^2)
tests$p_quasi_holm <- p.adjust(2 * pnorm(-abs(z_quasi)), method = "holm")

write.csv(tests, "points6_all_tests.csv", row.names = FALSE)

# --- 6c: summary: in how many comparisons is Hungary different? --
count_cell <- function(sex, parameter, age) {
  g <- tests[tests$sex == sex & tests$parameter == parameter & tests$age == age, ]
  higher <- g$diff > 0
  lower  <- g$diff < 0
  data.frame(
    sex = sex, parameter = parameter, age = age,
    higher_5 = sum(higher & g$p_holm < 0.05),
    lower_5  = sum(lower  & g$p_holm < 0.05),
    higher_1 = sum(higher & g$p_holm < 0.01),
    lower_1  = sum(lower  & g$p_holm < 0.01),
    quasi_higher_5 = sum(higher & g$p_quasi_holm < 0.05),
    quasi_lower_5  = sum(lower  & g$p_quasi_holm < 0.05),
    quasi_higher_1 = sum(higher & g$p_quasi_holm < 0.01),
    quasi_lower_1  = sum(lower  & g$p_quasi_holm < 0.01)
  )
}
cells <- expand.grid(age = compare_ages, parameter = c("a", "b"), sex = sexes,
                     stringsAsFactors = FALSE)
summary6 <- do.call(rbind, Map(count_cell, cells$sex, cells$parameter, cells$age))
rownames(summary6) <- NULL

cat("\nnumber of the", n_other, "populations that Hungary differs from (Holm):\n")
print(summary6, row.names = FALSE)
write.csv(summary6, "points6_summary.csv", row.names = FALSE)

# --- 6d: Hungary vs the average of the other populations --------
# One test per age / parameter / sex (24 tests, Holm).
# The average is unweighted; the 30 populations are treated as a fixed set.
vs_average <- do.call(rbind, Map(function(sex, parameter, age) {
  x     <- as.character(age)
  value <- if (parameter == "a") est$est_a[, x, sex] else est$est_b[, x, sex]
  se    <- if (parameter == "a") est$se_a[, x, sex]  else est$se_b[, x, sex]
  f     <- pmax(phi[names(se), sex], 1)

  d        <- value[["HUN"]] - mean(value[others])
  se_d     <- sqrt(se[["HUN"]]^2 + sum(se[others]^2) / n_other^2)
  se_quasi <- sqrt(f[["HUN"]] * se[["HUN"]]^2 +
                     sum(f[others] * se[others]^2) / n_other^2)
  data.frame(sex = sex, parameter = parameter, age = age,
             HUN = value[["HUN"]], average_others = mean(value[others]),
             diff = d,
             p = 2 * pnorm(-abs(d / se_d)),
             p_quasi = 2 * pnorm(-abs(d / se_quasi)))
}, cells$sex, cells$parameter, cells$age))
rownames(vs_average) <- NULL

vs_average$p_holm       <- p.adjust(vs_average$p, method = "holm")
vs_average$p_quasi_holm <- p.adjust(vs_average$p_quasi, method = "holm")

cat("\nHungary vs the average of the other populations:\n")
print(vs_average, row.names = FALSE, digits = 3)
write.csv(vs_average, "points6_vs_average.csv", row.names = FALSE)

# --- 6e: picture of all 720 results -----------------------------
# code: +2 / +1 Hungary higher at 1% / 5%, 0 not significant, negative = lower
tests$code <- sign(tests$diff) * ((tests$p_holm < 0.05) + (tests$p_holm < 0.01))
colours <- c("royalblue4", "lightskyblue", "grey95", "lightpink", "firebrick")

pdf("points6_heatmaps.pdf", width = 10, height = 8)
for (s in sexes) {
  par(mfrow = c(1, 2), mar = c(7, 6, 3, 1))
  for (param in c("a", "b")) {
    g <- tests[tests$sex == s & tests$parameter == param, ]
    z <- sapply(compare_ages, function(x) g$code[g$age == x])  # country x age
    image(seq_along(compare_ages), seq_len(n_other), t(z), col = colours,
          breaks = seq(-2.5, 2.5, 1), axes = FALSE, xlab = "Age", ylab = "",
          main = paste0(s, ": Hungary's ", param, "_x"))
    axis(1, seq_along(compare_ages), compare_ages)
    axis(2, seq_len(n_other), others, las = 1, cex.axis = 0.7)
    box()
  }
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", horiz = TRUE, bty = "n", cex = 0.8, fill = colours,
         legend = c("lower 1%", "lower 5%", "not sig.", "higher 5%", "higher 1%"))
}
dev.off()
cat("\ndone: points 6 tables (csv) and points6_heatmaps.pdf\n")

# =================================================================
# POINT 7: policy and pension-system implications
# =================================================================
# This section only reads the outputs saved by points 5-6, so it can be
# run on its own:
#   points1-5_estimates.rds, mortality_clean.rds,
#   points6_all_tests.csv, points6_summary.csv, points6_vs_average.csv
#
# It produces, for the policy discussion:
#   (a) the retirement-age window (60, 65, 70) comparison of Hungarian a_x
#       and b_x with the other populations, with significance flags;
#   (b) a "where are improvements concentrated" measure, i.e. how much of
#       the total b_x mass falls in the retirement window, per population;
#   (c) two policy-oriented figures.

est  <- readRDS("points1-5_estimates.rds")
mort <- readRDS("mortality_clean.rds")

sexes        <- c("Female", "Male")
ages         <- 0:90
all_pops     <- names(mort)
others       <- setdiff(all_pops, "HUN")
n_other      <- length(others)

# retirement-relevant ages used in the policy discussion
ret_ages     <- c(60, 65, 70)
# wider window for the "improvement concentration" measure
window_lo    <- 55
window_hi    <- 75

# -----------------------------------------------------------------
# 7a: retirement-age table, Hungary vs the rest
# -----------------------------------------------------------------
# For each sex, age in ret_ages and parameter (a_x, b_x):
#   - Hungarian estimate and its 95% CI (from the Hessian SEs)
#   - median and 10-90% range of the other populations
#   - number of other populations from which Hungary differs at 5% / 1%
#     (Holm-adjusted, taken from the point-6 tests)
#   - direction of the Hungarian deviation (higher / lower)
#
# The CI uses the normal approximation already used in point 5, which is
# justified by the parametric bootstrap check done there.

tests6 <- read.csv("points6_all_tests.csv", stringsAsFactors = FALSE)
z95    <- qnorm(0.975)

ret_table <- do.call(rbind, Map(function(s, age) {
  do.call(rbind, Map(function(param) {
    x <- as.character(age)
    value <- if (param == "a") est$est_a[, x, s] else est$est_b[, x, s]
    se    <- if (param == "a") est$se_a[, x, s]  else est$se_b[, x, s]

    hun_est <- value[["HUN"]]
    hun_se  <- se[["HUN"]]
    oth     <- value[others]

    # significant comparisons for this cell (from point 6)
    g <- tests6[tests6$sex == s & tests6$parameter == param &
                  tests6$age == age & tests6$other != "HUN", ]
    higher_5 <- sum(g$diff > 0 & g$p_holm < 0.05)
    lower_5  <- sum(g$diff < 0 & g$p_holm < 0.05)
    higher_1 <- sum(g$diff > 0 & g$p_holm < 0.01)
    lower_1  <- sum(g$diff < 0 & g$p_holm < 0.01)

    data.frame(
      sex          = s,
      parameter    = param,
      age          = age,
      HUN_est      = hun_est,
      HUN_lo95     = hun_est - z95 * hun_se,
      HUN_hi95     = hun_est + z95 * hun_se,
      other_median = median(oth),
      other_q10    = quantile(oth, 0.10, names = FALSE),
      other_q90    = quantile(oth, 0.90, names = FALSE),
      direction    = ifelse(hun_est > median(oth), "higher", "lower"),
      n_higher_5   = higher_5,
      n_lower_5    = lower_5,
      n_higher_1   = higher_1,
      n_lower_1    = lower_1,
      stringsAsFactors = FALSE
    )
  }, c("a", "b")))
}, rep(sexes, each = length(ret_ages)), rep(ret_ages, times = length(sexes))))
rownames(ret_table) <- NULL

cat("\n--- 7a: Hungarian a_x and b_x around retirement ---\n")
print(ret_table, row.names = FALSE, digits = 4)
write.csv(ret_table, "point7_retirement_table.csv", row.names = FALSE)

# -----------------------------------------------------------------
# 7b: where are mortality improvements concentrated?
# -----------------------------------------------------------------
# b_x is a loading on k_t, normalised to sum to 1 over ages. A population
# whose b_x mass sits at 55-75 will see its mortality improvements land
# exactly where pension payments are made, which is the fiscally costly
# case. We measure:
#   b_window  = sum of b_x over the 55-75 window (share of total loading)
#   b_peak_age = age at which b_x is maximal (where improvements bite most)
#   a_ret      = a_x at 65 (baseline log-mortality at retirement)
#   rank_b_window = rank of b_window among all populations (1 = most
#                   concentrated in the retirement window)

win_idx <- which(ages >= window_lo & ages <= window_hi)

improve <- do.call(rbind, lapply(all_pops, function(pop) {
  do.call(rbind, lapply(sexes, function(s) {
    b <- est$est_b[pop, , s]
    data.frame(
      population  = pop,
      sex         = s,
      b_window    = sum(b[win_idx]),          # share of b_x in 55-75
      b_peak_age  = ages[which.max(b)],       # age of maximal loading
      a_65        = est$est_a[pop, "65", s],
      stringsAsFactors = FALSE
    )
  }))
}))
rownames(improve) <- NULL

# rank within sex (1 = b_x most concentrated in the retirement window)
improve$rank_b_window <- ave(-improve$b_window, improve$sex,
                             FUN = function(v) rank(v, ties.method = "min"))

cat("\n--- 7b: concentration of b_x in the 55-75 window ---\n")
print(improve[improve$population == "HUN", ], row.names = FALSE, digits = 4)
cat("\nHungary's rank of b_window (1 = most concentrated), by sex:\n")
print(improve[improve$population == "HUN", c("sex", "rank_b_window")],
      row.names = FALSE)
write.csv(improve, "point7_improvement_concentration.csv", row.names = FALSE)

# -----------------------------------------------------------------
# 7c: figure 1 - a_x and b_x profiles over the retirement window
# -----------------------------------------------------------------
# Hungary in red, other populations as a grey band (10-90% range) plus
# median line. Two panels per sex: a_x (left) and b_x (right). The shaded
# retirement ages 60-70 are marked

plot_window <- 40:90

pdf("point7_profiles.pdf", width = 11, height = 7)
for (s in sexes) {
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))

  # ---- a_x ----
  mat <- t(est$est_a[, as.character(plot_window), s])   # ages x populations
  lo  <- apply(mat[, others, drop = FALSE], 1, quantile, 0.10, names = FALSE)
  hi  <- apply(mat[, others, drop = FALSE], 1, quantile, 0.90, names = FALSE)
  med <- apply(mat[, others, drop = FALSE], 1, median)

  plot(plot_window, med, type = "n", ylim = range(c(lo, hi, mat[, "HUN"])),
       xlab = "Age", ylab = "a_x", main = paste(s, ": baseline log-mortality"))
  rect(60, par("usr")[3], 70, par("usr")[4], col = "grey92", border = NA)
  polygon(c(plot_window, rev(plot_window)), c(lo, rev(hi)),
          col = "grey80", border = NA)
  lines(plot_window, med, col = "grey30", lwd = 1)
  lines(plot_window, mat[, "HUN"], col = "red", lwd = 2)
  legend("topleft", c("Hungary", "Other: median", "Other: 10-90%"),
         col = c("red", "grey30", "grey80"), lwd = c(2, 1, NA),
         fill = c(NA, NA, "grey80"), border = NA, bty = "n", cex = 0.8)

  # ---- b_x ----
  mat <- t(est$est_b[, as.character(plot_window), s])
  lo  <- apply(mat[, others, drop = FALSE], 1, quantile, 0.10, names = FALSE)
  hi  <- apply(mat[, others, drop = FALSE], 1, quantile, 0.90, names = FALSE)
  med <- apply(mat[, others, drop = FALSE], 1, median)

  plot(plot_window, med, type = "n", ylim = range(c(lo, hi, mat[, "HUN"])),
       xlab = "Age", ylab = "b_x", main = paste(s, ": rate of improvement"))
  rect(60, par("usr")[3], 70, par("usr")[4], col = "grey92", border = NA)
  polygon(c(plot_window, rev(plot_window)), c(lo, rev(hi)),
          col = "grey80", border = NA)
  lines(plot_window, med, col = "grey30", lwd = 1)
  lines(plot_window, mat[, "HUN"], col = "red", lwd = 2)
  legend("topleft", c("Hungary", "Other: median", "Other: 10-90%"),
         col = c("red", "grey30", "grey80"), lwd = c(2, 1, NA),
         fill = c(NA, NA, "grey80"), border = NA, bty = "n", cex = 0.8)
}
dev.off()

# -----------------------------------------------------------------
# 7d: figure 2 - ranking of populations by b_x concentration (55-75)
# -----------------------------------------------------------------
# One horizontal bar chart per sex, sorted by b_window, Hungary highlighted.

pdf("point7_b_window_ranking.pdf", width = 9, height = 7)
for (s in sexes) {
  d <- improve[improve$sex == s, ]
  d <- d[order(d$b_window), ]
  cols <- ifelse(d$population == "HUN", "red", "grey70")

  par(mar = c(4, 7, 3, 1))
  barplot(d$b_window, horiz = TRUE, names.arg = d$population, las = 1,
          col = cols, border = NA, cex.names = 0.6,
          xlab = "share of b_x in ages 55-75",
          main = paste(s, ": concentration of improvements at retirement"))
  abline(v = mean(d$b_window), lty = 2, col = "grey30")
  legend("bottomright", c("Hungary", "Other populations", "Mean"),
         fill = c("red", "grey70", NA), border = NA,
         lty = c(NA, NA, 2), col = c(NA, NA, "grey30"), bty = "n", cex = 0.8)
}
dev.off()

# -----------------------------------------------------------------
# 7e: a few numbers
# -----------------------------------------------------------------
cat("\n--- 7e: headline numbers for the policy section ---\n")

for (s in sexes) {
  a65_hun <- est$est_a["HUN", "65", s]
  a65_med <- median(est$est_a[others, "65", s])
  b65_hun <- est$est_b["HUN", "65", s]
  b65_med <- median(est$est_b[others, "65", s])
  bw_hun  <- improve$b_window[improve$population == "HUN" & improve$sex == s]
  bw_med  <- median(improve$b_window[improve$sex == s & improve$population != "HUN"])
  rk      <- improve$rank_b_window[improve$population == "HUN" & improve$sex == s]

  cat(sprintf(
    "%s: a_65(HUN)=%.3f vs median other=%.3f (diff %+.3f);  b_65(HUN)=%.4f vs median other=%.4f;  b_window(HUN)=%.3f vs median other=%.3f, rank %d/%d\n",
    s, a65_hun, a65_med, a65_hun - a65_med, b65_hun, b65_med,
    bw_hun, bw_med, rk, n_other))
}

# how many populations does Hungary differ from at 65, by parameter and sex
cat("\nSignificant differences at age 65 (Holm, 5%):\n")
sub65 <- ret_table[ret_table$age == 65, ]
print(sub65[, c("sex", "parameter", "direction", "n_higher_5", "n_lower_5",
                "n_higher_1", "n_lower_1")], row.names = FALSE)

cat("\ndone: point7_retirement_table.csv, point7_improvement_concentration.csv,\n")
cat("      point7_profiles.pdf, point7_b_window_ranking.pdf\n")
