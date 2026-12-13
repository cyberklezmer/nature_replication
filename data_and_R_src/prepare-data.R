## ----setup, include=FALSE--------------------------------------------------------------------------------------
knitr::opts_chunk$set(echo = TRUE)


## --------------------------------------------------------------------------------------------------------------
## Encoding: UTF-8
library(dplyr)
library(readxl)
library(readr)
library(tidyr)
library(forcats)
library(stringr)
library(sjmisc)
library(tibble)
library(ggplot2)
library(ggrepel)
library(knitr)
source("functions.R")

if (!exists("PLOT.MOSAIC.PLOTS")) PLOT.MOSAIC.PLOTS <- FALSE



## --------------------------------------------------------------------------------------------------------------
# load("../data_src/dataAll.RData")
load("../data_and_R_src/dataAll.RData")
complete = data
# the same filter as in nature.Rmd
my = filter(complete, cas_sec >= 600, zakl_vyzkum == "Ano")
# which gives 878 respondents


## --------------------------------------------------------------------------------------------------------------
vars.rm <- c("poradi", "ID", "datum", "cas_sec")
my <- my[,!names(my) %in% vars.rm]


## --------------------------------------------------------------------------------------------------------------
rep.where.vars <- c("rep_Ne","rep_Mainstream","rep_Casopisy","rep_Diskuse","rep_Vlastni")
my$rep_type <- apply(my[,rep.where.vars], 1, function(row) {
  non_na_cols <- names(row)[!is.na(row)]
  if(length(non_na_cols) == 0) {
    return(NA)  # All values are NA
  } else if(length(non_na_cols) == 1) {
    return(non_na_cols[1])  # Return the column name
  } else {
    return(paste(non_na_cols, collapse = ", "))  # Multiple non-NA values (if this occurs)
  }
})

table(my$rep_type)
my <- my[,!names(my) %in% rep.where.vars]



## --------------------------------------------------------------------------------------------------------------
library(forcats)

# Create cleaned dataset
my_clean <- my

# Fix vek: Combine 18-24 with 25-34
my_clean$vek <- fct_collapse(my_clean$vek,
  "18–34" = c("18–24", "25–34"),
  "35–44" = "35–44",
  "45–54" = "45–54", 
  "55–64" = "55–64",
  "65 a více" = "65 a více"
)

# Fix kar_titul: Combine Bc. with Mgr./Ing.
my_clean$kar_titul <- fct_collapse(my_clean$kar_titul,
  "Bc./Mgr./Ing." = c("Bc.", "Mgr./Ing."),
  "CSc./Ph.D." = "CSc./Ph.D.",
  "Docent" = "Docent",
  "DrSc./DSc." = "DrSc./DSc.",
  "Profesor" = "Profesor"
)

# Fix pomer_veda: Combine 10% with 20%
my_clean$pomer_veda <- fct_collapse(my_clean$pomer_veda,
  "10–20%" = c("10%", "20%"),
  "30%" = "30%",
  "40%" = "40%",
  "50%" = "50%",
  "60%" = "60%",
  "70%" = "70%",
  "80%" = "80%",
  "90%" = "90%",
  "100%" = "100%"
)

# Fix pomer_zakladni: Combine 10% and 20%
my_clean$pomer_zakladni <- fct_collapse(my_clean$pomer_zakladni,
  "10–20%" = c("10%", "20%"),
  "30%" = "30%",
  "40%" = "40%",
  "50%" = "50%",
  "60%" = "60%",
  "70%" = "70%",
  "80%" = "80%",
  "90%" = "90%",
  "100%" = "100%"
)

# Fix obor_tlak: Combine "Rozhodně ne" with "Spíše ne"
my_clean$obor_tlak <- fct_collapse(my_clean$obor_tlak,
  "Ne (rozhodně/spíše)" = c("Rozhodně ne", "Spíše ne"),
  "Nevím" = "Nevím",
  "Spíše ano" = "Spíše ano",
  "Rozhodně ano" = "Rozhodně ano"
)

# Check the new distributions
# cat("=== After cleaning ===\n")
# for(var in c("vek", "kar_titul", "pomer_veda", "pomer_zakladni", "obor_tlak")) {
#   cat("\n", var, ":\n")
#   print(table(my_clean[[var]]))
# }

my <- my_clean

if (PLOT.MOSAIC.PLOTS){
## --------------------------------------------------------------------------------------------------------------
# Save current par settings
old_par <- par(no.readonly = TRUE)
# Adjust margins (bottom, left, top, right)
par(mar = c(2, 2, 4, 2))  # Increase top margin
dependent.var <- "krize_rep"


## --------------------------------------------------------------------------------------------------------------
var.names <- c("vek", "pomer_zakladni", "obor_tlak", "obor_dotovany", "kar_citace",
               "spec_hlavni", "kar_titul", "obor_medializ", "obor_rychly",
               "nerep_narust", "nerep_problem", "nerep_chyba", "nerep_veda",
               "nerep_valid", "nerep_neobj", "nerep_jaMuj", "nerep_jaCizi", "nerep_oniMuj")
eng.var.names <- c("Age group", "Proportion of Basic Research", "Extraordinary Pressure to Achieve Results",
                   "Heavily Subsidized Field", "Number of Citations", "Research Field", "Professional Degree", "Highly visible field","Rapidly Changing Field",
                   "Increasing Research Irreproducibility", "My Discipline-Specific Reproducibility Crisis", "Non-Replicable Results as Error Indicators",
                   "Irreproducible Results as Scientific Process", "Irreproducibility Rarely Invalidates Original Findings", "Irreproducibility Undermining Scientific Objectivity",
                   "I did not reproduce my result", "I did not reproduce a result of some else", "Someone did not reproduce my result")
for (i in 1:length(var.names)){
  var.name <- var.names[i]
  eng.var.name <- eng.var.names[i]
  fname <- paste(var.name,".pdf",sep="")
  pdf(file=fname)
    my.tab <- table(my[,c(var.name, dependent.var)])
    colnames(my.tab) <- c("Yes, significant crisis", 
                     "Yes, minor crisis", 
                     "I don't know", 
                     "No, there is no crisis")
    if (var.name=="obor_tlak"){
      rownames(my.tab) <- c("Definitely/Rather not", 
                   "I don't know", 
                   "Rather yes", 
                   "Definitely yes")
    }
    if (var.name=="obor_dotovany" | var.name=="obor_medializ" | var.name=="obor_rychly"){
      rownames(my.tab) <- c("Definitely not", 
                   "Rather not", 
                   "I don't know", 
                   "Rather yes", 
                   "Definitely yes")
    }
    if (var.name=="kar_citace"){
      rownames(my.tab) <- c("Up to 100", "Up to 500", "Up to 1000", "Up to 5000", "More than 5000")
    }
    if (is.element(var.name,c("nerep_narust", "nerep_problem", "nerep_chyba", "nerep_veda",
               "nerep_valid", "nerep_neobj"))){
      rownames(my.tab) <- c("Neutral", "Don't know", "Strongly disagree", "Strongly agree", "Somewhat disagree", "Somewhat agree")
      my.tab <- my.tab[c(3,5,2,1,6,4),]
    }
    if (var.name=="nerep_jaCizi" | var.name=="nerep_jaMuj" | var.name=="nerep_oniMuj"){
      rownames(my.tab) <- c("Yes", 
                   "No", 
                   "I don't do experiments",
                   "I don't remember")
      my.tab <- my.tab[c(1,4,2,3),]
    }
    mosaicplot(my.tab,col = c(4,6,7,8),main="", dir=c("h","v"), las=2, 
             xlab="Is there a replication crisis?", ylab=eng.var.name)
  dev.off()
}

# Restore original settings
par(old_par)


## ----echo=FALSE------------------------------------------------------------------------------------------------

# Save current par settings
old_par <- par(no.readonly = TRUE)
old_par$new <- NULL
# Adjust margins (bottom, left, top, right)
par(mar = c(2, 2, 4, 2))  # Increase top margin

var.name <- "obor_ekzaktnost"
eng.var.name <- "precision of the field"
var2.name <- "spec_hlavni"
eng.var2.name <- "main specialization"
fname <- paste(var.name,".pdf",sep="")
pdf(file=fname)
my.tab <- table(my[,c(var2.name, var.name)])
colnames(my.tab) <- c("less exact", 
                      "rather exact", 
                      "I cannot judge")
my.tab <-  my.tab[,c("less exact", "I cannot judge", "rather exact")]
my.tab <- my.tab[order(my.tab[,"rather exact"]/rowSums(my.tab[])),]
mosaicplot(my.tab, col = c(4,7,6), main="", dir=c("h","v"), las=2, xlab=eng.var.name, ylab=eng.var2.name)
dev.off()

# Restore original settings
# par(old_par)
on.exit(par(old_par))
}


