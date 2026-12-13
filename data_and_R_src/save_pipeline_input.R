## save_pipeline_input.R
##
## Run ONCE after executing experiments-Jirka.Rmd through the "my.vars
## construction" chunk (the last block that sets my.vars$krize_rep,
## my.vars$rep_podil, my.vars$kar_nejlepsi, my.vars$gender).
##
## What is saved:
##   my       -- labelled data frame; ordered factors keep their Czech labels;
##               used in Section 2 of the pipeline for the scale description
##   my.vars  -- numerically coded data frame used in PCA and imputation;
##               ordered factors are integer codes (1 = lowest category);
##               the three binary replication-failure items (nerep_jaMuj,
##               nerep_jaCizi, nerep_oniMuj) are 0/1/NA;
##               gender is 0 = man, 1 = woman, NA = other/non-binary;
##               kar_nejlepsi is 1 = No, 2 = Yes (top-journal publication)
##   groups   -- named list of character vectors giving the survey items for
##               each PCA group:
##                 FACTORS  (14 items) -- factors contributing to irreproducibility
##                 NOREP    ( 3 items) -- personal replication-failure experience
##                 FREQ     ( 7 items) -- perceived prevalence of QRPs / open practices
##                 FIELD    (10 items) -- features of the respondent's research field
##                 DEM      ( 6 items) -- demographics and career profile
##                 CORE     ( 5 items) -- reproducibility crisis awareness/perceptions
##                 ACTIVITY ( 6 items) -- primary research activity type

stopifnot(
  exists("my"),
  exists("my.vars"),
  exists("groups"),
  all(c("FACTORS","NOREP","FREQ","FIELD","DEM","CORE","ACTIVITY") %in% names(groups))
)

out_file <- "pipeline_input.RData"
save(my, my.vars, groups, file = out_file)
message(
  "Saved ", out_file, ":\n",
  "  my      : ", nrow(my),      " x ", ncol(my),      "\n",
  "  my.vars : ", nrow(my.vars), " x ", ncol(my.vars), "\n",
  "  groups  : ", length(groups), " groups (",
  paste(names(groups), collapse = ", "), ")"
)
