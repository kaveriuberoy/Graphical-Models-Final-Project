## Estimate one brain connectivity graph per subject from resting-state fMRI
## Each node is a brain region (ROI); an edge means the two regions' signals
## stay dependent even after conditioning on other regions.
##
## TWO STRUCTURE-LEARNING METHODS (both from the pcalg package)
##   1. PC algorithm  - constraint-based. 
##                       Output: a CPDAG (directed + undirected edges).
##   2. GES           - score-based. 
##                       Output: also a CPDAG.
##   Both assume: linear-Gaussian relations, NUCA, faithfulness, and independent (i.i.d.) samples.
##
##   graphs.rds - a list of adjacency matrices (one per subject per method), read in by 02_compare_networks.R

library(pcalg)       
library(data.table) 

data_dir <- "data"    

# Significance level for PC's conditional independence tests.
# Smaller alpha = an edge is removed more easily = sparser graph.
# 0.01 is the main analysis (strict, because with 160 ROIs PC runs a very large
# number of tests); 0.05 is run as a sensitivity check.
alpha_pc <- c(0.01, 0.05)

# Minimum number of time points a subject needs to be included
# Scan lengths in this sample are 102-149 for 7 subjects, then jump to 179-320.
# A cutoff of 175 sits in that gap: it drops subjects who kept less than half
# of a full 320 volume scan after motion scrubbing, and guarantees that every
# graph is learned from more time points n than variables (p = 160).
# With n < p the correlation matrix is singular and PC/GES break down.
min_n <- 175

# Fixed seed so anything random is reproducible.
set.seed(2026)

## 1. Phenotypes: who is ASD and who is a control
# The ABIDE phenotype file codes diagnosis in DX_GROUP: 1 = ASD, 2 = control.
# turn this into a readable label "ASD" / "NT" (neurotypical).
pheno <- read.csv(file.path(data_dir, "phenotypic_CMU.csv"))
pheno$group <- ifelse(pheno$DX_GROUP == 1, "ASD", "NT")

## 2. Read each subject's ROI time series 
# Every subject file starts with "CMU", exclude the phenotype file in case
# it also matches the pattern.
files <- list.files(data_dir, pattern = "^CMU", full.names = TRUE)
files <- files[!grepl("phenotypic", files)]

# Read one subject: rows = time points (one every 2 s), columns = ROIs.
read_subject <- function(f) {
  d <- as.matrix(fread(f, header = "auto")) 
  d <- d[, 1:160] # column 161 is a known bug: drop it
  storage.mode(d) <- "numeric"       
  d[complete.cases(d), ]        
}
X_list <- lapply(files, read_subject) 

ids <- as.integer(regmatches(basename(files), regexpr("[0-9]{5,7}", basename(files))))
names(X_list) <- ids

# Look up each subject's diagnosis by ID. Stop with error if any subject cant be matched
group <- pheno$group[match(ids, pheno$SUB_ID)]
stopifnot(!anyNA(group))

# Exclusion: drop subjects with fewer than min_n time points
n_obs <- sapply(X_list, nrow)    
keep <- n_obs >= min_n
cat("Excluded (too few time points):",
    paste0(ids[!keep], " (", n_obs[!keep], ", ", group[!keep], ")", collapse = "; "), "\n")
X_list <- X_list[keep]; ids <- ids[keep]; group <- group[keep]; n_obs <- n_obs[keep]

# Demographics table for the data section of the report: age, sex and
# full-scale IQ by group, plus how many subjects were on medication at the
# scan. If the groups differ on these, that is a possible confounder of any
# connectivity difference. 
# Wilcoxon test for age/IQ, Fisher's exact test for sex and medication
ph <- pheno[match(ids, pheno$SUB_ID), ]
demo <- data.frame(
  variable = c("n", "age (mean)", "female (n)", "FIQ (mean)", "on medication (n)"),
  ASD = c(sum(ph$group == "ASD"), mean(ph$AGE_AT_SCAN[ph$group == "ASD"]),
          sum(ph$SEX[ph$group == "ASD"] == 2), mean(ph$FIQ[ph$group == "ASD"]),
          sum(ph$CURRENT_MED_STATUS[ph$group == "ASD"] == 1)),
  NT  = c(sum(ph$group == "NT"), mean(ph$AGE_AT_SCAN[ph$group == "NT"]),
          sum(ph$SEX[ph$group == "NT"] == 2), mean(ph$FIQ[ph$group == "NT"]),
          sum(ph$CURRENT_MED_STATUS[ph$group == "NT"] == 1)),
  p_value = c(NA,
              wilcox.test(AGE_AT_SCAN ~ group, data = ph, exact = FALSE)$p.value,
              fisher.test(table(ph$group, ph$SEX))$p.value,
              wilcox.test(FIQ ~ group, data = ph, exact = FALSE)$p.value,
              fisher.test(table(ph$group, ph$CURRENT_MED_STATUS))$p.value))
dir.create("output", showWarnings = FALSE)
write.csv(demo, "output/demographics.csv", row.names = FALSE)
print(demo, digits = 3, row.names = FALSE)

cat("Subjects kept:", length(ids), " (ASD =", sum(group == "ASD"), ", NT =", sum(group == "NT"), ")\n")
cat("Time points per subject: min", min(n_obs), " max", max(n_obs), "\n")

# Subjects have different numbers of time points because preprocessing removed
# volumes with head motion. More time points = more statistical power = more
# edges detected. If we left this alone, two graphs could differ just because
# one scan was longer, so we keep only the first n_min time points for everyone
# (n_min = shortest remaining scan, 179 here).

n_min <- min(n_obs)
X_list <- lapply(X_list, function(X) X[1:n_min, ])
cat("Every subject truncated to", n_min, "time points\n")

# Standardize each ROI within each subject. PC's partial-
# correlation tests do not care about scale, but this keeps GES's numerical
# work stableish and puts all regions on the same footing.
X_list <- lapply(X_list, scale)

labels <- paste0("R", 1:160)

## 3. Structure learning 
# Every graph is stored as a 160 x 160 matrix of 0s and 1s:
#   A[i,j] = 1 and A[j,i] = 1  ->  undirected edge  i -- j
#   A[i,j] = 1 and A[j,i] = 0  ->  directed edge    i -> j
#   A[i,j] = 0 and A[j,i] = 0  ->  no edge

# PC for one subject
fit_pc <- function(X, alpha) {
  suffStat <- list(C = cor(X), n = nrow(X))
  fit <- pc(suffStat,
            indepTest = gaussCItest, # Fisher-z test of partial correlation = 0
            alpha = alpha,            
            labels = labels,
            skel.method = "stable")  # "stable" = result does not depend on the order the ROIs appear in the data
  A <- as(fit@graph, "matrix")         
  (A != 0) * 1                   
}

# GES for one subject
fit_ges <- function(X) {
  # The score is the Gaussian log-likelihood minus a penalty per edge.
  # The default penalty, lambda = log(n)/2, makes this the BIC, which is a
  # standard, consistent choice and means i dont have to tune a penalty.
  score <- new("GaussL0penObsScore", X)
  fit <- ges(score)                    
  A <- as(fit$essgraph, "matrix")      
  (A != 0) * 1                       
}

# Run every method on every subject and store the results in one list:
#   graphs$PC_alpha0.01[[k]]  = PC graph (alpha 0.01) for subject k
#   graphs$PC_alpha0.05[[k]]  = PC graph (alpha 0.05) for subject k
#   graphs$GES_BIC[[k]]       = GES graph for subject k
graphs <- list()
for (a in alpha_pc) {
  nm <- paste0("PC_alpha", a)
  cat("Running", nm, "\n")
  graphs[[nm]] <- lapply(X_list, fit_pc, alpha = a)
}

# GES with 160 variables is much slower than PC, so print progress.
cat("Running GES (this is the slow step)\n")
graphs[["GES_BIC"]] <- lapply(seq_along(X_list), function(k) {
  cat("  subject", k, "of", length(X_list), "\n")
  fit_ges(X_list[[k]])
})

## 4. Save everything needed for the comparison 
saveRDS(list(graphs = graphs,# all estimated graphs
             ids    = ids, # subject IDs (same order)
             group  = group, # "ASD" / "NT" (same order)
             n_used = nrow(X_list[[1]]),# time points used per subject
             n_obs  = n_obs), # original time points per subject
        "graphs.rds")
cat("Saved graphs.rds\n")
