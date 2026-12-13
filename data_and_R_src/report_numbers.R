## report_numbers.R
## Collects every number used in the LaTeX report, so nothing has to be read
## from plots, and builds the table of scales.
##
## Needs (already in your session or sourced below):
##   my        original data (factors with labels)
##   my.vars   numeric coded data used in the PCA
##   groups    named list of variable names per group
##   PCA_analysis.R (updated version) and split_half_congruence.R
##
## Run it and paste the printed output (or attach the CSV files written to
## the folder "report_numbers").

library(psych)

source("data_and_R_src/PCA_analysis.R")
source("data_and_R_src/split_half_congruence.R")

dir.create("report_numbers", showWarnings = FALSE)

## ---- run the analysis for all groups (also rewrites the PDF figures) -------
res <- PCA.analysis(my.vars, groups, sign_flip = list(ACTIVITY = 1))

## ---- A. retention numbers ---------------------------------------------------
retention <- do.call(rbind, lapply(names(res), function(g) {
  r   <- res[[g]]
  eig <- r$eigenvalues
  ran <- r$random_eigenvalues
  rn  <- function(i) if (is.null(ran)) NA_real_ else ran[i]
  # number of components read from the plotted values: retain while observed > random
  pa_plot <- if (is.null(ran)) NA else {
    k <- which(!(eig > ran[seq_along(eig)]))
    if (length(k)) k[1] - 1 else length(eig)
  }
  data.frame(
    group = g, items = r$n_items, n_total = r$n_total,
    n_complete = r$n_complete, n_obs_pa = r$n_obs_pa,
    correlation = r$correlation,
    pa_ncomp = r$ncp_parallel, pa_from_plotted_values = pa_plot,
    eig1 = eig[1], eig2 = eig[2], eig3 = eig[3],
    rand1 = rn(1), rand2 = rn(2), rand3 = rn(3),
    pc1_pct = 100 * eig[1] / sum(eig), pc2_pct = 100 * eig[2] / sum(eig),
    var_2comp_pct = 100 * sum(eig[1:2]) / sum(eig),
    rc1_pct = unname(r$varimax_pct[1]), rc2_pct = unname(r$varimax_pct[2]),
    ncomp_for_90pct = which(r$cumvar >= 0.9 - 1e-8)[1],
    row.names = NULL
  )
}))
cat("\n=== A. Retention ===\n")
print(retention, digits = 3, row.names = FALSE)
write.csv(retention, "report_numbers/A_retention.csv", row.names = FALSE)

## ---- B. varimax loadings ----------------------------------------------------
varimax_tab <- do.call(rbind, lapply(names(res), function(g) {
  L <- res[[g]]$varimax_L          # already sign-flipped by PCA.analysis()
  data.frame(group = g, variable = rownames(L), RC1 = L[, 1], RC2 = L[, 2],
             row.names = NULL)
}))
cat("\n=== B. Varimax loadings ===\n")
print(varimax_tab, digits = 3, row.names = FALSE)
write.csv(varimax_tab, "report_numbers/B_varimax.csv", row.names = FALSE)

## ---- C. oblique (oblimin) pattern and structure, component correlation ------
## Use the already sign-flipped oblimin stored by PCA.analysis() rather than
## recomputing from scratch (which would lose the sign flip).
oblique_tab <- do.call(rbind, lapply(names(res), function(g) {
  obl <- res[[g]]$oblimin
  P   <- obl$pattern
  S   <- obl$structure
  phi <- obl$phi[1, 2]
  do.call(rbind, lapply(colnames(P), function(cn)
    data.frame(group = g, variable = rownames(P), component = cn,
               pattern = P[, cn], structure = S[, cn], phi = phi,
               row.names = NULL)))
}))
cat("\n=== C. Oblique (oblimin): pattern, structure, component correlation phi ===\n")
print(oblique_tab, digits = 3, row.names = FALSE)
write.csv(oblique_tab, "report_numbers/C_oblique.csv", row.names = FALSE)

## ---- D. split-half stability for all groups (may take a few minutes) --------
sh <- lapply(groups, function(cols) split_half_congruence(my.vars, cols))
split_tab <- do.call(rbind, lapply(names(sh), function(g)
  data.frame(group = g, component = rownames(sh[[g]]$summary),
             sh[[g]]$summary, row.names = NULL)))
cat("\n=== D. Split-half congruence (half A vs half B, 500 splits) ===\n")
print(split_tab, row.names = FALSE)
write.csv(split_tab, "report_numbers/D_splithalf.csv", row.names = FALSE)

## ---- E. table of scales ------------------------------------------------------
## For every variable: how the original answers (my) map to the codes used in
## the analysis (my.vars), number of valid and missing answers.
scale_table <- function(my, my.vars, groups) {
  do.call(rbind, lapply(names(groups), function(g) {
    do.call(rbind, lapply(groups[[g]], function(v) {
      lab  <- as.character(my[[v]])
      code <- my.vars[[v]]
      tab  <- table(label = lab, code = code, useNA = "ifany")
      cds  <- colnames(tab)
      map  <- vapply(seq_len(ncol(tab)), function(j) {
        labs <- rownames(tab)[tab[, j] > 0]
        paste(ifelse(is.na(labs), "NA", labs), collapse = " / ")
      }, character(1))
      cds[is.na(cds)] <- "NA"
      ok <- cds != "NA"
      ord <- order(suppressWarnings(as.numeric(cds[ok])))
      data.frame(
        group = g, variable = v,
        n_valid = sum(!is.na(code)), n_missing = sum(is.na(code)),
        n_categories = sum(ok),
        lowest  = paste0(cds[ok][ord][1], " = ", map[ok][ord][1]),
        highest = paste0(cds[ok][ord][length(ord)], " = ", map[ok][ord][length(ord)]),
        all_codes = paste0(cds, " = ", map, collapse = "; "),
        stringsAsFactors = FALSE)
    }))
  }))
}
scales <- scale_table(my, my.vars, groups)
rownames(scales) <- NULL
cat("\n=== E. Scales ===\n")
print(scales[, c("group", "variable", "n_valid", "n_missing", "n_categories",
                 "lowest", "highest")], row.names = FALSE)
cat("\nFull code-to-label mapping:\n")
print(scales[, c("variable", "all_codes")], row.names = FALSE)
write.csv(scales, "report_numbers/E_scales.csv", row.names = FALSE)

## ---- F. Three-component oblimin for FACTORS ---------------------------------
## Needed for Appendix: oblimin pattern loadings of the 3-FAC alternative model.
## Components are numbered by congruence with the varimax solution (via factor.congruence)
## and signed so that the largest absolute pattern loading is positive.
ob3_raw <- principal(res$FACTORS$R, nfactors = 3, rotate = "oblimin")
P3 <- unclass(ob3_raw$loadings)[, 1:3, drop = FALSE]
S3 <- unclass(ob3_raw$Structure)[, 1:3, drop = FALSE]
Wt3 <- ob3_raw$weights[, 1:3, drop = FALSE]
phi3 <- ob3_raw$Phi[1:3, 1:3, drop = FALSE]

## Match component order to varimax (2-component) loadings for consistency
Lvm2 <- res$FACTORS$varimax_L                      # 2-col varimax matrix
cg   <- abs(factor.congruence(P3, Lvm2))           # 3×2 congruence matrix
## Greedy match: assign the best-matching column of P3 to RC1 and RC2,
## leaving the third as RC3.
used <- integer(0)
ord  <- integer(3)
for (k in 1:2) {
  best <- which.max(apply(cg[, k, drop = FALSE], 1,
                          function(x) { x[used] <- -Inf; max(x) }))
  ## re-do ignoring already-used rows
  cg_tmp <- cg[, k]; cg_tmp[used] <- -Inf
  best   <- which.max(cg_tmp)
  ord[k] <- best
  used   <- c(used, best)
}
ord[3] <- setdiff(1:3, used)
P3  <- P3[,  ord]; S3  <- S3[, ord]; Wt3 <- Wt3[, ord]
phi3 <- phi3[ord, ord]

## Sign: largest absolute pattern loading positive per component
sg3 <- ifelse(P3[cbind(apply(abs(P3), 2, which.max), 1:3)] < 0, -1, 1)
P3  <- sweep(P3,  2, sg3, "*")
S3  <- sweep(S3,  2, sg3, "*")
Wt3 <- sweep(Wt3, 2, sg3, "*")
phi3 <- phi3 * outer(sg3, sg3)
colnames(P3) <- colnames(S3) <- colnames(Wt3) <- c("RC1", "RC2", "RC3")
dimnames(phi3) <- list(c("RC1","RC2","RC3"), c("RC1","RC2","RC3"))

fac3_tab <- data.frame(
  variable  = rownames(P3),
  pattern1  = P3[, 1], pattern2 = P3[, 2], pattern3 = P3[, 3],
  structure1 = S3[, 1], structure2 = S3[, 2], structure3 = S3[, 3],
  row.names = NULL
)
cat("\n=== F. FACTORS 3-component oblimin (pattern loadings) ===\n")
print(fac3_tab, digits = 3, row.names = FALSE)
cat("\nComponent correlations (phi):\n")
print(round(phi3, 4))
write.csv(fac3_tab, "report_numbers/F_fac3_oblimin.csv", row.names = FALSE)
write.csv(as.data.frame(phi3), "report_numbers/F_fac3_phi.csv")
