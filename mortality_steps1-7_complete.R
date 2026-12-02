#computational statistics: mortality forecasting (lee-carter)

setwd("/Users/albertzorka/Desktop/MSc/1.st semester/Computational_Statistics")

# run_points_1_2 = FALSE : skip points 1-2 and start from mortality_clean.rds
#                          (the file that the points 1-2 code below already saved)
# run_points_1_2 = TRUE  : re-run points 1-2 from the raw HMD files
#                          (needs the 'deaths' and 'exposures' folders)
run_points_1_2 <- FALSE

if (run_points_1_2) {
  
  setwd("/Users/albertzorka/Desktop/MSc/1.st semester/Computational_Statistics")
  
  
  #step 1.
  
  
  #download the 1x1 exposure to risk and number of deaths data for all countries in HMD
  E <- read.table("exposures/Exposures_1x1/Exposures_1x1.txt",header = TRUE,skip = 2)
  D <- read.table("deaths/Deaths_1x1/deaths_1x1.txt",header = TRUE,skip = 2)
  
  #file.exists("exposures/Exposures_1x1/Exposures_1x1.txt")
  
  #identify populations with data available from 1960
  keep_populations <- intersect(
    unique(E$PopName[E$Year == 1960]),
    unique(D$PopName[D$Year == 1960])
  )
  #keep selected populations
  E <- E[E$PopName %in% keep_populations, ]
  D <- D[D$PopName %in% keep_populations, ]
  #restrict years to 1960-2019
  E <- E[E$Year >= 1960 & E$Year <= 2019, ]
  D <- D[D$Year >= 1960 & D$Year <= 2019, ]
  #separate female and male exposure data
  E_Female <- E[, c("PopName", "Year", "Age", "Female")]
  E_Male   <- E[, c("PopName", "Year", "Age", "Male")]
  names(E_Female)[4] <- "Female_E"
  names(E_Male)[4]   <- "Male_E"
  #separate female and male deaths data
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
  
  #zero-death cells?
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


mort <- readRDS("mortality_clean.rds")

populations <- names(mort)
sexes  <- c("Female", "Male")
ages   <- 0:90                # 90 means 90+
years  <- 1960:2019
n_pop  <- length(populations)
n_age  <- length(ages)
n_year <- length(years)

#point 3: negative log-likelihood (Poisson) and its gradient

#D ~ Poisson(mu),  log mu = log E + a_x + b_x * k_t
#constraints built in: last b = 1 - sum(other b), last k = -sum(other k)
#theta = (a[1:91], b[1:90], k[1:59])  -> 240 parameters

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
  
  -sum(D * log_mu - exp(log_mu))      #log(D!) dropped (constant)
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

#quick check: analytic gradient vs numerical slope (Hungary, female).
#checked at a slightly perturbed starting point, NOT at the starting values
#themselves: there the gradient of a_x is exactly 0, which proves nothing.
#one a, one b and one k parameter are checked; the two numbers should agree.
D <- mort$HUN$Female$D
E <- mort$HUN$Female$E
set.seed(1)
theta_test <- c(log(apply(D, 1, sum) / apply(E, 1, sum)), rep(1 / n_age, n_age - 1), rep(0, n_year - 1))
theta_test <- theta_test + rnorm(length(theta_test), sd = 0.01)
h <- 1e-4
for (j in c(61, 100, 200)) {                 #an a, a b and a k parameter
  theta_plus  <- theta_test; theta_plus[j]  <- theta_plus[j]  + h
  theta_minus <- theta_test; theta_minus[j] <- theta_minus[j] - h
  cat("gradient check, parameter", j, ":",
      (neg_log_lik(theta_plus, D, E) - neg_log_lik(theta_minus, D, E)) / (2 * h),
      "vs", gradient(theta_test, D, E)[j], "\n")
}



#point 4: maximum likelihood with optim for every population and sex


n_par <- 2 * n_age + n_year - 2

#classical lee-carter starting values: svd of the centred log death rates
#(+ 0.5 deaths avoids log(0) in cells without deaths)
start_svd <- function(D, E) {
  log_m <- log((D + 0.5) / E)
  a0 <- rowMeans(log_m)
  sv <- svd(log_m - a0)
  b0 <- sv$u[, 1] / sum(sv$u[, 1])             # normalised to sum to 1
  k0 <- sv$d[1] * sv$v[, 1] * sum(sv$u[, 1])
  k0 <- k0 - mean(k0)                          # normalised to sum to 0
  c(a0, b0[1:(n_age - 1)], k0[1:(n_year - 1)])
}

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
    
    #starting values 1: from the average death rates
    
    a0 <- log(apply(D, 1, sum) / apply(E, 1, sum))
    k0 <- n_age * log(apply(D, 2, sum) / apply(E * exp(a0), 2, sum))
    k0 <- k0 - mean(k0)
    theta0 <- c(a0, rep(1 / n_age, n_age - 1), k0[1:(n_year - 1)])
    
    #the likelihood has several local maxima, and BFGS can stop at a poor one
    #(e.g. Hungarian men from start 1). So we fit from two starting points and
    #keep the fit with the lower negative log-likelihood.
    #starting values 2: classical Lee-Carter SVD of the log death rates
    
    fits <- lapply(list(theta0, start_svd(D, E)), function(start)
      optim(start, neg_log_lik, gradient, D = D, E = E,
            method = "BFGS", control = list(maxit = 10000, reltol = 1e-16)))
    values <- sapply(fits, function(f) f$value)
    fit    <- fits[[which.min(values)]]
    fit$hessian <- optimHess(fit$par, neg_log_lik, gradient, D = D, E = E)
    if (abs(diff(values)) > 1) {
      cat("  note: the two starts differ by", round(abs(diff(values)), 1),
          "in the objective; start", which.min(values), "is used\n")
    }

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

#plots: hungary (red) vs the other populations (grey)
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


#point 5: standard errors and 95% / 99% confidence intervals


# variance-covariance matrix = solve(Hessian)  (full 240 x 240 matrix)
# SE of the last b: Var(1 - sum b) = sum of the whole b-block of the matrix

se_a <- est_a
se_b <- est_a
se_b_block <- est_a        #only the a-b block inverted, for comparison
idx_a <- 1:n_age
idx_b <- (n_age + 1):(2 * n_age - 1)

for (i in 1:n_pop) {
  for (s in 1:2) {
    #at a maximum of the likelihood the Hessian must be positive definite
    stopifnot(min(eigen(hessian_hat[, , i, s], symmetric = TRUE,
                        only.values = TRUE)$values) > 0)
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

#confidence intervals table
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

#check: parametric bootstrap for Hungary (simulate Poisson deaths, refit, compare SDs)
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


#point 6: does Hungary differ at ages 40, 50, 60, 65, 70, 80?

#for each other population c, age x, sex and parameter (a_x or b_x):
#h0: Hungary = c        (two-sided Wald test)
#z = (est_HUN - est_c) / sqrt(se_HUN^2 + se_c^2)
#different populations are separate data, so the estimates are independent.

#multiple comparisons: 30 populations x 6 ages x 2 parameters x 2 sexes
# = 720 tests. Holm's method over all 720 keeps the probability of even one
#false rejection below 5% (or 1%), under any dependence between the tests.


est  <- readRDS("points1-5_estimates.rds")
mort <- readRDS("mortality_clean.rds")

sexes        <- c("Female", "Male")
compare_ages <- c(40, 50, 60, 65, 70, 80)
all_pops     <- names(mort)
others       <- setdiff(all_pops, "HUN")
n_other      <- length(others)

#fit check
#score: first derivative / its approximate SD, should be close to 0 at the MLE
#phi  : Pearson dispersion, equal to about 1 if the Poisson model holds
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

#pairwise tests hungary vs each population

tests <- expand.grid(other = others, age = compare_ages,
                     parameter = c("a", "b"), sex = sexes,
                     stringsAsFactors = FALSE)

#value of a_x or b_x (or its SE) for the population / age / sex of every test
pick <- function(a_array, b_array, pop) {
  index <- cbind(pop, as.character(tests$age), tests$sex)
  ifelse(tests$parameter == "a", a_array[index], b_array[index])
}
hun <- rep("HUN", nrow(tests))

tests$est_HUN   <- pick(est$est_a, est$est_b, hun)
tests$est_other <- pick(est$est_a, est$est_b, tests$other)
se_HUN          <- pick(est$se_a, est$se_b, hun)
se_other        <- pick(est$se_a, est$se_b, tests$other)

tests$diff   <- tests$est_HUN - tests$est_other      # > 0: hungary higher
tests$z      <- tests$diff / sqrt(se_HUN^2 + se_other^2)
tests$p      <- 2 * pnorm(-abs(tests$z))
tests$p_holm <- p.adjust(tests$p, method = "holm")

#sensitivity check: deaths vary more than poisson (phi > 1), so the ses are
#probably too small. inflate each se by sqrt(phi) (never shrink it).

phi_HUN   <- pmax(phi[cbind(hun, tests$sex)], 1)
phi_other <- pmax(phi[cbind(tests$other, tests$sex)], 1)
z_quasi   <- tests$diff / sqrt(phi_HUN * se_HUN^2 + phi_other * se_other^2)
tests$p_quasi_holm <- p.adjust(2 * pnorm(-abs(z_quasi)), method = "holm")

write.csv(tests, "points6_all_tests.csv", row.names = FALSE)

#summary - differences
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

#hun vs the average of other populations

#one test per age / parameter / sex (24 tests, holm)
#the average is unweighted; the 30 populations are treated as a fixed set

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

#picture of all results
# code: +2 / +1 hungary higher at 1% / 5%, 0 not significant, negative = lower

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


#point 7: what do the differences mean for the pension system?

# a_x is the 1960-2019 AVERAGE level, not today's mortality, and b_x is only
# a RELATIVE pattern (it sums to 1). For pensions we therefore translate the
# estimates into two quantities that are easy to interpret:
#
#  (1) Remaining life expectancy at 65 (e65), from the fitted rates
#      m(x,t) = exp(a_x + b_x * k_t). This is the number of years a pension
#      is paid, and measures the LEVEL of mortality at retirement age.
#  (2) The average annual percentage fall in the death rate at age x between
#      two years:  100 * (1 - exp(b_x * (k_end - k_start) / n_years)).
#      This is the SPEED of improvement. It does not depend on the
#      normalisation chosen for b_x and k_t, because only b_x * k_t enters.
#
# Nothing here is a forecast. Only the section above (points1-5_estimates.rds)
# is needed, so this section can be run on its own.

est <- readRDS("points1-5_estimates.rds")

sexes        <- c("Female", "Male")
ages         <- 0:90                          # 90 means 90+
years        <- 1960:2019
compare_ages <- c(40, 50, 60, 65, 70, 80)
all_pops     <- dimnames(est$est_a)[[1]]
others       <- setdiff(all_pops, "HUN")

# --- 7a: remaining life expectancy at 65 -------------------------
# m: death rates for ages 0, ..., 90+ (the vector has 91 elements).
# Within a year the death rate is taken as constant. People in the open
# group 90+ live 1 / m_90+ more years on average (constant death rate).
life_expectancy <- function(m, from = 65) {
  m <- m[(from + 1):length(m)]                 # ages from, ..., 90+
  n <- length(m)
  survivors   <- c(1, cumprod(exp(-m))[-n])    # alive at the start of each age
  years_lived <- survivors * (1 - exp(-m)) / m # expected years lived within the age
  sum(years_lived[-n]) + survivors[n] / m[n]
}

# e65 for every population, year and sex
e65 <- array(NA, dim = c(length(all_pops), length(years), 2),
             dimnames = list(all_pops, years, sexes))
for (pop in all_pops) for (s in sexes) {
  rates <- exp(est$est_a[pop, , s] + outer(est$est_b[pop, , s], est$est_k[pop, , s]))
  e65[pop, , s] <- apply(rates, 2, life_expectancy)
}

# check: e65 must be plausible (about 10 to 30 years) everywhere
stopifnot(all(e65 > 10 & e65 < 30))

# --- 7b: speed of mortality improvement --------------------------
# average annual % fall in the death rate at the given ages, from year
# `from_year` to year `to_year`
improvement_rate <- function(pop, s, ages_wanted, from_year, to_year) {
  k  <- est$est_k[pop, , s]
  dk <- k[as.character(to_year)] - k[as.character(from_year)]
  unname(100 * (1 - exp(est$est_b[pop, as.character(ages_wanted), s] *
                          dk / (to_year - from_year))))
}

# --- 7c: Hungary against the other populations --------------------
# rank 1 = highest of the 31 populations (longest life / fastest improvement)
compare_row <- function(values, sex, measure) {
  data.frame(sex = sex, measure = measure,
             Hungary = values[["HUN"]],
             median_others = median(values[others]),
             lowest_other  = min(values[others]),
             highest_other = max(values[others]),
             rank_of_31 = 1 + sum(values[others] > values[["HUN"]]),
             row.names = NULL)
}

summary7 <- data.frame()
for (s in sexes) {
  for (y in c(1960, 1990, 2019)) {
    summary7 <- rbind(summary7, compare_row(e65[, as.character(y), s], s,
                                            paste0("e65 in ", y, " (years)")))
  }
  for (period in list(c(1960, 2019), c(1990, 2019))) {
    for (x in compare_ages) {
      v <- sapply(all_pops, function(p) improvement_rate(p, s, x, period[1], period[2]))
      summary7 <- rbind(summary7, compare_row(v, s,
        paste0("improvement at ", x, ", ", period[1], "-", period[2], " (% per year)")))
    }
  }
}

cat("\nHungary vs the other populations (rank 1 = highest of 31):\n")
print(summary7, row.names = FALSE, digits = 3)
write.csv(summary7, "points7_pension_summary.csv", row.names = FALSE)

cat("\nGap in years of pension at 65 in 2019 (median of others - Hungary):\n")
for (s in sexes) {
  cat(" ", s, ":", round(median(e65[others, "2019", s]) - e65["HUN", "2019", s], 2), "\n")
}
cat("Female - male difference in e65 in Hungary, 2019:",
    round(e65["HUN", "2019", "Female"] - e65["HUN", "2019", "Male"], 2), "years\n")

# --- 7d: pictures --------------------------------------------------
pdf("points7_plots.pdf", width = 10, height = 5)

# e65 over time
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
for (s in sexes) {
  matplot(years, t(e65[others, , s]), type = "l", lty = 1, col = "grey75",
          ylim = range(e65[, , s]), xlab = "Year",
          ylab = "Remaining life expectancy at 65 (years)", main = s)
  lines(years, e65["HUN", , s], col = "red", lwd = 2)
  legend("topleft", c("Hungary", "Other populations"),
         col = c("red", "grey75"), lwd = 2, bty = "n")
}

#speed of improvement by age, 1990-2019
plot_ages <- 40:85
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
for (s in sexes) {
  v <- sapply(all_pops, function(p) improvement_rate(p, s, plot_ages, 1990, 2019))
  matplot(plot_ages, v[, others], type = "l", lty = 1, col = "grey75",
          ylim = range(v), xlab = "Age",
          ylab = "Average fall in death rate (% per year)",
          main = paste(s, "1990-2019"))
  lines(plot_ages, v[, "HUN"], col = "red", lwd = 2)
  abline(h = 0, lty = 2)
  legend("topleft", c("Hungary", "Other populations"),
         col = c("red", "grey75"), lwd = 2, bty = "n")
}
dev.off()
cat("\ndone: points7_pension_summary.csv and points7_plots.pdf\n")
