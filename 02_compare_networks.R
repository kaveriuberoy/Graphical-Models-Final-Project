## SCIENTIFIC QUESTION
## Is the difference between a random ASD subject's graph and a random NT
## subject's graph larger or smaller, on average, than the difference between
## two subjects from the same group?
##
## APPROACH
##   1. Measure how different every pair of subjects' graphs is (a distance).
##   2. Average the distances for between-group pairs (ASD vs NT) and for
##      within-group pairs (ASD vs ASD, NT vs NT).
##   3. Test statistic T = mean between-group distance - mean within-group distance.
##   4. Permutation test: if diagnosis has nothing to do with the graphs, then
##      shuffling the ASD/NT labels should give T values as extreme as the real
##      one. The p-value is the share of shuffles at least as extreme.

## Load results and settings 
res <- readRDS("graphs.rds")
group <- res$group             
n_sub <- length(group)        
B <- 5000                      
set.seed(2026)          
dir.create("output", showWarnings = FALSE)   

## 1. Two ways to measure the distance between two graphs

# Structural Hamming Distance (SHD) between two CPDAGs.
# For every pair of ROIs (i, j) look at the edge between them in graph A
# and graph B. If it differs in any way (present in one but not the other, or
# oriented differently), that pair counts as 1. SHD = total count.
shd <- function(A, B) {
  # TRUE where the (i,j) entry OR the (j,i) entry differs, i.e. the edge
  # between i and j is not the same in both graphs
  D <- (A != B) | (t(A) != t(B))
  sum(D[upper.tri(D)])# count each ROI pair once (upper triangle)
}

# Jaccard distance between the two skeletons (edges with direction ignored).
# Jaccard = 1 - (edges in both graphs) / (edges in at least one graph)
# 0 = identical skeletons, 1 = no edges in common.
# SHD grows whenever one graph simply has more edges, so it partly measures density. Jaccard looks at overlap instead.
jaccard <- function(A, B) {
  a <- (A + t(A))[upper.tri(A)] > 0   # TRUE if i and j are adjacent in A
  b <- (B + t(B))[upper.tri(B)] > 0   # TRUE if i and j are adjacent in B
  1 - sum(a & b) / sum(a | b)
}
# Build the full subject-by-subject distance matrix for one method,
# using either shd() or jaccard() as the distance function f.
dist_matrix <- function(G, f) {
  D <- matrix(0, n_sub, n_sub)
  for (i in 1:(n_sub - 1)) for (j in (i + 1):n_sub) {
    D[i, j] <- D[j, i] <- f(G[[i]], G[[j]])   # distance is symmetric
  }
  D
}

## 2. Test statistic and permutation test 

# T = mean(between-group distances) - mean(within-group distances)
#   T > 0 : ASD and NT graphs differ more than graphs within a group
#   T < 0 : ASD and NT graphs differ LESS than graphs within a group
#   T ~ 0 : no group structure
stat <- function(D, g) {
  same <- outer(g, g, "==")[upper.tri(D)]   # True for same-group pairs
  d <- D[upper.tri(D)]                
  mean(d[!same]) - mean(d[same])
}

# Shuffling the labels keeps the graphs and their distances
# fixed and only breaks any link between diagnosis and graph. This makes no
# assumption about the distribution of distances, and it correctly handles the
# fact that pairwise distances are not independent of each other (each subject
# appears in many pairs), which would make an ordinary ttest invalid.
perm_test <- function(D, g) {
  T_obs <- stat(D, g)                        
  T_null <- replicate(B, stat(D, sample(g)))  
  list(T_obs = T_obs, T_null = T_null,
       # Two-sided p-value (the question asks larger or smaller).
       # The +1s count the observed labelling as one of the permutations,
       # so the p-value can never be exactly 0.
       p = (1 + sum(abs(T_null) >= abs(T_obs))) / (B + 1))
}

# Mean distance for each kind of pair, reported in the results table so the
# reader can see where any difference comes from.
group_means <- function(D, g) {
  ut <- upper.tri(D)
  pair <- outer(g, g, paste)[ut] 
  d <- D[ut]
  c(within_ASD = mean(d[pair == "ASD ASD"]),
    within_NT  = mean(d[pair == "NT NT"]),
    between    = mean(d[pair %in% c("ASD NT", "NT ASD")]))
}

## 3. Run the analysis for every method x distance combination 
# Methods:   PC (alpha 0.01), PC (alpha 0.05), GES (BIC)
# Distances: SHD, Jaccard
# 6 permutation tests in total.
results <- list(); perms <- list(); Dmats <- list()
for (m in names(res$graphs)) for (dn in c("SHD", "Jaccard")) {
  D <- dist_matrix(res$graphs[[m]], if (dn == "SHD") shd else jaccard)
  pt <- perm_test(D, group)
  key <- paste(m, dn)                
  Dmats[[key]] <- D                  
  perms[[key]] <- pt
  results[[key]] <- data.frame(method = m, distance = dn,
                               t(group_means(D, group)),
                               T_obs = pt$T_obs, p_value = pt$p)
}
results <- do.call(rbind, results)   
print(results, digits = 3, row.names = FALSE)
write.csv(results, "output/permutation_results.csv", row.names = FALSE)

## 4. Check: do the groups differ in graph density?
# If ASD graphs simply had more (or fewer) edges, SHD would show a group
# difference even if the actual wiring pattern were the same. So we count
# the edges in each subject's graph and compare the groups with a Wilcoxon
# rank-sum test (non-parametric, suitable for 10 vs 10 subjects).
n_edges <- sapply(res$graphs, function(G)
  sapply(G, function(A) sum((A + t(A))[upper.tri(A)] > 0)))   # subjects x methods
dens <- do.call(rbind, lapply(colnames(n_edges), function(m) {
  w <- wilcox.test(n_edges[group == "ASD", m], n_edges[group == "NT", m], exact = FALSE)
  data.frame(method = m,
             mean_edges_ASD = mean(n_edges[group == "ASD", m]),
             mean_edges_NT  = mean(n_edges[group == "NT", m]),
             wilcox_p = w$p.value)
}))
print(dens, digits = 3, row.names = FALSE)
write.csv(dens, "output/edge_counts.csv", row.names = FALSE)

## 5. Check: how much do PC and GES agree for the same person? 
# Overlap = 1 - Jaccard distance between a subject's PC and GES skeletons.
# Low agreement means the conclusions may depend on the method chosen,
# which is worth discussing when comparing the two approaches.
agree <- sapply(1:n_sub, function(k) 1 - jaccard(res$graphs$PC_alpha0.01[[k]],
                                                 res$graphs$GES_BIC[[k]]))
cat("Mean PC(0.01)-GES skeleton overlap within subject:", round(mean(agree), 3), "\n")

## 6. Figures one page per method x distance
cols <- ifelse(group == "ASD", "firebrick", "steelblue")  
ord <- order(group) # sort subjects ASD first, then NT

pdf("output/figures.pdf", width = 10, height = 7)
for (key in names(Dmats)) {
  D <- Dmats[[key]]; pt <- perms[[key]]
  par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))   
  
  #     Distance matrix with subjects sorted by group. If the groups differ,
  #     the off-diagonal blocks should look darker (larger distance)
  #     than the diagonal (within-group) blocks. Black lines mark the split.
  image(D[ord, ord], axes = FALSE, col = hcl.colors(50, "YlOrRd", rev = TRUE),
        main = paste(key, "\ndistance matrix (ASD first, then NT)"))
  k <- sum(group == "ASD") / n_sub
  abline(h = k, v = k, lwd = 2)
  
  #     Classical multidimensional scaling: places subjects in 2D so that
  #     distances on the plot roughly match the graph distances. If the groups
  #     differ, red and blue points should form separate clouds.
  mds <- cmdscale(D, k = 2)
  plot(mds, col = cols, pch = 19, xlab = "MDS 1", ylab = "MDS 2", main = "MDS of graphs")
  legend("topright", c("ASD", "NT"), col = c("firebrick", "steelblue"), pch = 19)
  
  #     Permutation null distribution of T (grey) with the observed T (red).
  #     If the red line sits in the bulk of the histogram, the real labels
  #     look no different from random labels.
  hist(pt$T_null, breaks = 40, col = "grey85", border = "white",
       xlim = range(c(pt$T_null, pt$T_obs)),
       main = sprintf("Permutation null (p = %.3f)", pt$p),
       xlab = "mean between - mean within")
  abline(v = pt$T_obs, col = "red", lwd = 2)
}
dev.off()

## 7. Record package versions for reproducibility
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
