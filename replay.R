# Regenerate the supplementary dataset of PMC13041141 (BMC Cardiovasc Disord 26, 277, 2026) in base R.
#
# One program, seeded once, draws the columns of Supplementary Material 2 for 74 AKI patients (P001-P074) and
# 50 controls (P075-P124), in this order. See replay.py for the stream positions and the bounds.
#
# Run:  Rscript replay.R     (exits non-zero if any claimed cell fails to reproduce)

d <- read.csv(paste0(basename(getwd()), ".csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
aki <- which(d$Group == "AKI"); con <- which(d$Group == "Control")
n1 <- 74; n2 <- 50
stopifnot(length(aki) == n1, length(con) == n2)

set.seed(2025)
gen <- list(); out <- list()
age <- c(floor(rnorm(n1, 10, 3)),            floor(rnorm(n2, 12, 3)))
ga  <- c(round(rnorm(n1, 38, 1.2), 1),       round(rnorm(n2, 39, 1), 1))
bw  <- c(round(rnorm(n1, 3000, 400)),        pmin(4500, round(rnorm(n2, 3445, 450))))
sex <- c(sample(c("Male", "Female"), n1, replace = TRUE, prob = c(0.68, 0.32)),
         sample(c("Male", "Female"), n2, replace = TRUE, prob = c(0.42, 0.58)))
icu <- c(pmax(1, floor(rnorm(n1, 30, 12))),  pmax(1, floor(rnorm(n2, 2.5, 1.5))))
hos <- c(round(rnorm(n1, 34, 14)),           pmax(5, floor(rnorm(n2, 24, 10))))
mort <- c(rbinom(n1, 1, 0.33), rep(0, n2))   # control mortality: constant 0, no draws, not claimed
seps <- c(rbinom(n1, 1, 0.25), rbinom(n2, 1, 0.10))

# the program's values are in AKI-then-control order; the sheet lists the controls first
idx <- c(aki, con)
check <- function(name, g, pub, first = length(idx)) {
  pub <- pub[idx][seq_len(first)]; g <- g[seq_len(first)]
  ok <- sum(g == pub); cat(sprintf("  %-22s %d of %d\n", name, ok, length(pub))); c(ok, length(pub))
}
num <- rbind(check("Age_days", age, d$Age_days),
             check("Gestational_age_weeks", ga, d$Gestational_age_weeks),
             check("Birth_weight_g", bw, d$Birth_weight_g),
             check("ICU_days", icu, d$ICU_days),
             check("Hospital_days", hos, d$Hospital_days))
cat_ <- rbind(check("Sex", sex, d$Sex),
              check("Mortality_ICU (AKI)", mort, d$Mortality_ICU, first = n1),
              check("Sepsis", seps, d$Sepsis))
cat(sprintf("numeric: %d of %d cells reproduced\n", sum(num[, 1]), sum(num[, 2])))
cat(sprintf("binary/categorical: %d of %d cells reproduced\n", sum(cat_[, 1]), sum(cat_[, 2])))
ok <- sum(num[, 1]) + sum(cat_[, 1]); n <- sum(num[, 2]) + sum(cat_[, 2])
cat(sprintf("%d of %d cells reproduced in R by set.seed(2025); rnorm, sample and rbinom\n", ok, n))
if (ok != n) quit(status = 1)
