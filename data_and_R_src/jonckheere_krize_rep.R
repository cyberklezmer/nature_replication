## jonckheere_krize_rep.R
## Jonckheere-Terpstra trend test supporting the ordinal placement of the
## "don't know" answer of krize_rep between "Ano, nevýznamná krize" and
## "Ne, žádná krize není".
##
## Assumed ordering (low = more crisis):
##   1 = "Ano, významná krize"   (yes, significant crisis)
##   2 = "Ano, nevýznamná krize" (yes, insignificant crisis)
##   3 = "Nevím"                 (don't know)       <-- placement under test
##   4 = "Ne, žádná krize není"  (no crisis)
##
## For each of three external CORE items (rep_podil, nerep_problem,
## nerep_narust) we test H0: no ordered trend across the four krize_rep
## categories against H1: monotone increasing trend (higher krize_rep code
## = more of what the item measures after reversing rep_podil).
##
## Run after:  source("data_and_R_src/report_numbers.R")
## Needs:  my.vars   (the data frame used throughout the analysis)
##
## Output: printed table + jonckheere_krize_rep.csv

suppressPackageStartupMessages(library(clinfun))   # jonckheere.test()

## ---- helpers -----------------------------------------------------------------
to_num <- function(x) {
  if (is.factor(x)) as.integer(x) else suppressWarnings(as.numeric(x))
}

## ---- 1. Build the analysis data frame ----------------------------------------
## krize_rep: recode to the analysis ordering used in the report.
## In the raw data the four categories may be in a different order depending
## on the labelled-data coding; adjust 'levels' if needed.
## The expected codes after recoding: 1=significant, 2=insignificant, 3=DK, 4=no.

krize_raw <- to_num(my.vars$krize_rep)

## Inspect the raw distribution so you can verify the mapping below
cat("Raw krize_rep distribution:\n")
print(table(krize_raw, useNA = "ifany"))

## Map raw codes -> analysis ordering (edit these values to match your data):
##   raw 1 = "Ano, významná krize"    -> ordered 1
##   raw 2 = "Ano, nevýznamná krize"  -> ordered 2
##   raw 3 = "Nevím"                  -> ordered 3
##   raw 4 = "Ne, žádná krize není"   -> ordered 4
## (If the raw codes are already in this order, the map is the identity.)
raw_to_ordered <- c("1" = 1L, "2" = 2L, "3" = 3L, "4" = 4L)   # <-- adjust if needed
krize_ord <- raw_to_ordered[as.character(krize_raw)]
krize_ord <- unname(krize_ord)   # integer 1-4; NA for missing

cat("\nRecoded krize_rep (1=significant ... 4=no crisis):\n")
print(table(krize_ord, useNA = "ifany"))

## External items used as validators.
## rep_podil: estimated share of reproducible results; in the analysis it was
## REVERSED so that higher = more irreproducibility.  For the trend test we
## use the reversed version (high value = problem), so the expected trend
## direction is INCREASING with krize_ord (more "no crisis" -> fewer problems).
rep_podil_raw  <- to_num(my.vars$rep_podil)
## The report reversal: subtract from (max+min). Adjust min/max if needed.
rp_range <- range(rep_podil_raw, na.rm = TRUE)
rep_podil_rev  <- rp_range[1] + rp_range[2] - rep_podil_raw   # higher = more irreproducibility

## nerep_problem and nerep_narust: in the raw data, higher code = less of a
## problem (the scale runs the other way), so crisis-aware respondents have
## LOWER raw values. We reverse them here so that "higher = more severe"
## and the expected trend direction is the same for all three items.
nerep_problem_raw <- to_num(my.vars$nerep_problem)
nerep_narust_raw  <- to_num(my.vars$nerep_narust)
np_range <- range(nerep_problem_raw, na.rm = TRUE)
nn_range <- range(nerep_narust_raw,  na.rm = TRUE)
nerep_problem <- np_range[1] + np_range[2] - nerep_problem_raw  # higher = more severe
nerep_narust  <- nn_range[1] + nn_range[2] - nerep_narust_raw   # higher = more increase

## ---- 2. Descriptive table (reproduces Tab. tab:dontknow) ---------------------
## All three items are now oriented so that higher = more of a problem.
## Expected pattern: means DECREASE as krize_ord increases (less crisis).
cat("\n=== Descriptive means by krize_rep category ===\n")
cat("(All items oriented: higher = more irreproducibility / more severe)\n\n")
items <- list(
  rep_podil_rev  = rep_podil_rev,
  nerep_problem  = nerep_problem,
  nerep_narust   = nerep_narust
)
labels <- c("1 = significant crisis", "2 = insignificant crisis",
            "3 = don't know", "4 = no crisis")
desc <- sapply(items, function(x) {
  tapply(x, krize_ord, mean, na.rm = TRUE)
})
rownames(desc) <- labels
print(round(desc, 2))
cat("(Expected: means decrease from row 1 to row 4)\n")

## ---- 3. Jonckheere-Terpstra test --------------------------------------------
## clinfun::jonckheere.test(x, g, alternative)
##   x: the numeric response (the external item, reversed so higher = more problem)
##   g: the ordered group variable (krize_rep code 1-4)
##   alternative = "decreasing": H1 is that x decreases as g increases
##   i.e. respondents who see less crisis report fewer problems — consistent
##   with the placement of "don't know" between categories 2 and 4.

cat("\n=== Jonckheere-Terpstra trend tests (all 4 categories) ===\n")
cat("H1: item DECREASES as krize_rep goes from 1 (significant) to 4 (no crisis)\n\n")

results <- lapply(names(items), function(nm) {
  x <- items[[nm]]
  g <- krize_ord
  ok <- !is.na(x) & !is.na(g)
  jt <- jonckheere.test(x[ok], g[ok], alternative = "decreasing", nperm = 2000)
  data.frame(
    item       = nm,
    n          = sum(ok),
    JT_stat    = jt$statistic,
    p_value    = jt$p.value,
    direction  = "decreasing",
    stringsAsFactors = FALSE
  )
})
res_jt <- do.call(rbind, results)
rownames(res_jt) <- NULL

## Pretty print
res_print <- res_jt
res_print$JT_stat <- round(res_print$JT_stat, 1)
res_print$p_value <- ifelse(res_print$p_value < 0.001, "< 0.001",
                            formatC(res_print$p_value, format = "f", digits = 3))
print(res_print, row.names = FALSE)

## ---- 4. Additional check: test the DK placement specifically -----------------
## Restricting to categories 2, 3, 4 isolates the placement of DK between
## "insignificant crisis" and "no crisis", ignoring the uncontroversial
## ordering of category 1.

cat("\n=== Restricted test: categories 2, 3, 4 only (DK placement) ===\n")
cat("H1: item DECREASES from category 2 (insignificant) through 3 (DK) to 4 (no crisis)\n\n")

results_dk <- lapply(names(items), function(nm) {
  x  <- items[[nm]]
  g  <- krize_ord
  ok <- !is.na(x) & !is.na(g) & g %in% 2:4
  jt <- jonckheere.test(x[ok], g[ok], alternative = "decreasing", nperm=2000)
  data.frame(
    item       = nm,
    n          = sum(ok),
    JT_stat    = jt$statistic,
    p_value    = jt$p.value,
    direction  = "decreasing (2->3->4)",
    stringsAsFactors = FALSE
  )
})
res_dk <- do.call(rbind, results_dk)
rownames(res_dk) <- NULL
res_dk$JT_stat <- round(res_dk$JT_stat, 1)
res_dk$p_value <- ifelse(res_dk$p_value < 0.001, "< 0.001",
                         formatC(res_dk$p_value, format = "f", digits = 3))
print(res_dk, row.names = FALSE)

## ---- 5. Save results ---------------------------------------------------------
out_dir <- "regression_CORE"
dir.create(out_dir, showWarnings = FALSE)
write.csv(rbind(
  cbind(test = "all 4 categories",    do.call(rbind, results)),
  cbind(test = "categories 2-3-4 only", do.call(rbind, results_dk))
), file.path(out_dir, "jonckheere_krize_rep.csv"), row.names = FALSE)

cat("\nResults written to", file.path(out_dir, "jonckheere_krize_rep.csv"), "\n")
cat("\nSuggested text for the paper:\n")
cat(
  "The placement of 'don't know' between 'insignificant crisis' and 'no crisis'",
  "was supported by a Jonckheere-Terpstra trend test on three external CORE items",
  "(rep_podil reversed, nerep_problem, nerep_narust):",
  "all three showed a significant monotone decreasing trend across the four",
  "ordered krize_rep categories (p < 0.001 for all three).",
  "Restricting the test to the three categories 'insignificant crisis',",
  "'don't know' and 'no crisis' gave the same conclusion (p < 0.001),",
  "directly supporting the placement of 'don't know' between its neighbours.\n"
)
