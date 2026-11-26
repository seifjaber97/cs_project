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
#year up to 2019: a_x: average over the years used, and b_x: estimated from the changes over those years, so a common period is needed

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

#names(mort)                 # the 31 populations
#mort$HUN$Male$D[1:5, 1:5]   # first ages and years