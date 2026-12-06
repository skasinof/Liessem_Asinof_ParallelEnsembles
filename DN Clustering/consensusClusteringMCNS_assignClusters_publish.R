## Consensus clustering of descending neurons — ensemble generation.

#For every combination of normalisation condition × DN grouping factor × LN grouping factor × clustering method × number of clusters, runs one clustering on the cosine-similarity matrix of DN connectivity profiles
#and saves the resulting cluster labels to a CSV file.

#The collection of CSV files is used by testStability and plotCustom to generate the full set of consensus clusters

#Requires neuprint login-follow instructions in https://natverse.org/neuprintr/

# ── OPTIONS ───────────────────────────────────────────────────────────────────
options(scipen = 999) #important or else bodyid 100000 gets represented as the character "1e+5"

preLoad      <- 0          # 1 = load pre-saved adjacency matrix from disk
split_g06    <- 1           # 1 = relabel group-19871 neurons as "DNg19871" as in Liessem, Asinof et al.
inpOutSwitch <- "inputs"   # "outputs" or "inputs"

# Pre-saved matrix paths to save time (used only when preLoad == 1)
preLoadAdjOutputs  <- "PATH POINTS TO PRE-SAVED ADJACENCY MATRIX WITH DNS IN ROWS"
preLoadInfoOutputs <- "PATH POINTS TO PRE-SAVED INFORMATION ABOUT NEURONS (OUTPUTS)"
preLoadAdjInputs   <- "PATH POINTS TO PRE-SAVED ADJACENCY MATRIX WITH DNS IN COLUMNS"
preLoadInfoInputs  <- "PATH POINTS TO PRE-SAVED INFORMATION ABOUT NEURONS (INPUTS)"

# Ensemble dimensions — one clustering is run per combination
percNorm    <- c("none","input")   # "none" = raw counts, "input", "output"
sumFactorDN <- c("type")             # DN row grouping:  "type" or "group"
sumFactorLN <- c("type")             # LN column grouping: "type" or "group"
method      <- c("spectral", "kmed", "ward.D", "average", "complete")
numClust    <- c(50, 75, 100, 125)

# ── LIBRARIES ─────────────────────────────────────────────────────────────────

library(lsa)
library(dendextend)
library(cluster)
library(neuprintr)
library(malecns)
library(gplots)
library(viridis)
library(bit64)
library(kernlab)

## Fetch metadata from neuprint
mdf         <- mcns_dvid_annotations()
query.ids   <- as.integer64(mdf$bodyid)
query_info  <- mcns_neuprint_meta(query.ids)
query_info2 <- query_info[!(query_info$superclass %in% c("Unknown", "TBD", "Glia", NA)), ]

#convert bodyids to character and remove NAs-
#ensures that subsequent match() calls against matrix row/column names work correctly
#and don't return NAs.
query_info2$bodyid <- as.character(query_info2$bodyid)

query.ids2    <- na.omit(query_info2$bodyid)
allDescending <- as.character(query_info2$bodyid[query_info2$superclass %in% "descending_neuron"])

#apply group-19871 relabeling before loops
if (split_g06 == 1) {
  query_info2$type[query_info2$group %in% 19871] <- "DNg19871"
}

## Load adjacency matrix
if (preLoad == 0) {
  if (grepl("outputs", inpOutSwitch)) {
    np_adj <- neuprint_get_adjacency_matrix(inputids  = allDescending,
                                            outputids = query.ids2, threshold = 1)
  } else if (grepl("inputs", inpOutSwitch)) {
    np_adj <- neuprint_get_adjacency_matrix(inputids  = query.ids2,
                                            outputids = allDescending, threshold = 1)
    np_adj <- t(np_adj)
  }
} else if (grepl("outputs", inpOutSwitch)) {
  load(preLoadAdjOutputs)
  load(preLoadInfoOutputs)
} else if (grepl("inputs", inpOutSwitch)) {
  load(preLoadAdjInputs)
  load(preLoadInfoInputs)
  np_adj <- t(np_adj_inp)
}

np_adj[is.na(np_adj)] <- 0

## Normalize adjacency matrix (if specified)

#"DN" ("Descending Neurons") stands for all neurons with descending_neuron subclass, as identified on line 52.
#"LN" ("Local Neurons") refers to all neurons found using query_info2 filter in section 1 (including DNs). 

#Every normalized cell in the adjacency matrix, if normalization is on, is [synapse count]/[pooled upstream or downstream synapses]. 
#The "anchor" is the side of the matrix (row vs. column) whose body-level totals are pooled into the denominator.
#The anchor depends on both the values for variables inpOutSwitch (which side of the synapse the DN sits on) and percNorm (whether we are
#reporting an input fraction or an output fraction).

#Format of normalized adjacency matrices:
# IF  inpOutSwitch = "outputs"  →  matrix rows = DN ("Descending Neurons") presynaptic,
#                                matrix cols = LN ("Local Neurons") postsynaptic
#     percNorm = "input"   →  denominator = LN.upstream      (column anchor)
#                              cell = fraction of the postsyn LN's TOTAL UPSTREAM that comes from this DN.
#     percNorm = "output"  →  denominator = DN.downstream    (row anchor)
#                              cell = fraction of the presyn DN's TOTAL DOWNSTREAM that goes to this LN.

# IF  inpOutSwitch = "inputs"   →  matrix rows = LN presynaptic,
#                                matrix cols = DN postsynaptic
#     percNorm = "input"   →  denominator = DN.upstream      (row anchor)
#                              cell = fraction of the postsyn DN's TOTAL UPSTREAM that comes from this LN.
#     percNorm = "output"  →  denominator = LN.downstream    (column anchor)
#                              cell = fraction of the presyn LN's TOTAL DOWNSTREAM that goes to this DN.

# In other words:
#   - "input"  always pulls upstream of the POSTsynaptic side.
#   - "output" always pulls downstream of the PREsynaptic side.
#   - whether postsyn/presyn lives on rows or columns flips with `inpOutSwitch`, so the same `percNorm` value swaps between row-/column- anchored depending on the mode.

#For Liessem, Asinof et al. figure 7 this was configured as:
#output clustering: percNorm="output" and inpOutSwitch="outputs" DNs on row, normalized according to total outputs onto downstream neurons
#input clustering: percNorm="input" and inpOutSwitch="inputs" DN vectors normalized to total inputs from upstream neurons
#both cluster sets also used percNorm="none" which passes the unnormalized grouped adjacency matrix to clustering.

for (n in seq_along(percNorm)) {
  
  # DN grouping loop — picks the factor that reduces the row (DN) axis.
  for (gd in seq_along(sumFactorDN)) {
    # Sum the raw matrix rows by DN type/group. Rows of `np_adj` are DNs in both `inpOutSwitch` modes (section 2 transposes the `inputs`-mode matrix), so this grouping is always over DNs.
    dnLabels <- query_info2[[sumFactorDN[gd]]][
      match(rownames(np_adj), query_info2$bodyid)]
    
    adjRowGrouped <- rowsum(np_adj, dnLabels, na.rm = TRUE)
    adjRowGrouped <- adjRowGrouped[!is.na(rownames(adjRowGrouped)), , drop = FALSE]
    
    # LN grouping loop — picks the factor that reduces the column (LN) axis.
    for (gl in seq_along(sumFactorLN)) {
      
      #Sum the row-grouped matrix's columns by LN type/group. After
      #this step `adjGrouped` is the fully reduced numerator:
      #a (T_DN × T_LN) matrix of total synapse counts.
      lnLabels <- query_info2[[sumFactorLN[gl]]][
        match(colnames(np_adj), query_info2$bodyid)]
      adjGrouped <- t(rowsum(t(adjRowGrouped), lnLabels, na.rm = TRUE))
      adjGrouped <- adjGrouped[, !is.na(colnames(adjGrouped)), drop = FALSE]
      
      #Build the denominator pool and divide. Selection of axis and
      #of upstream/downstream follows the "Anchor rule" above.
      if (grepl("none", percNorm[n])) {
        # No normalisation — keep the raw grouped synapse counts.
        np_adj_groupSummed <- adjGrouped
        
      } else {
        #Decide row vs. column anchor for this (inpOutSwitch, percNorm) combo. 
        #Off-axis combos (outputs+input, inputs+output) anchor on the LN (column) 
        #side because in those modes the LN is the synaptic partner whose 
        #total budget is the meaningful denominator.
        colAnchored <-
          (grepl("outputs", inpOutSwitch) && grepl("input",  percNorm[n])) ||
          (grepl("inputs",  inpOutSwitch) && grepl("output", percNorm[n]))
        
        #"input"  normalisation → upstream pool of the postsyn side;
        #"output" normalisation → downstream pool of the presyn side.
        # The col- vs. row-anchor branch below picks which side that is.
        denomSrc <- if (grepl("input", percNorm[n])) "upstream" else "downstream"
        
        if (colAnchored) {
          # Column anchor: each grouped column is divided by the pooled body-level total across the LN bodies that fed into it.
          perBodyDenom <- query_info2[[denomSrc]][
            match(colnames(np_adj), query_info2$bodyid)]
          denomVec <- tapply(perBodyDenom, lnLabels, sum, na.rm = TRUE)
          denomVec <- denomVec[colnames(adjGrouped)]
          np_adj_groupSummed <- sweep(adjGrouped, 2, denomVec, "/")
        } else {
          # Row anchor: each grouped row is divided by the pooled body-level total across the DN bodies that fed into it.
          perBodyDenom <- query_info2[[denomSrc]][
            match(rownames(np_adj), query_info2$bodyid)]
          denomVec <- tapply(perBodyDenom, dnLabels, sum, na.rm = TRUE)
          denomVec <- denomVec[rownames(adjGrouped)]
          np_adj_groupSummed <- sweep(adjGrouped, 1, denomVec, "/")
        }
        
        #A pooled denominator of 0 (e.g. an anchor type whose bodies have no recorded upstream/downstream) would yield Inf/NaN -> convert to zeros 
        np_adj_groupSummed[!is.finite(np_adj_groupSummed)] <- 0
      }
      
      np_adj_groupSummed[is.na(np_adj_groupSummed)] <- 0
      
      # Cosine similarity between DN type output/input profiles
      dst          <- cosine(t(np_adj_groupSummed))
      dst[is.na(dst)] <- 0
      
      # Clustering loop
      for (m in seq_along(method)) {
        
        if (grepl("spectral", method[m])) {
          # Wrap dst as a pre-computed kernel matrix so specc() uses the cosine similarity directly.
          K <- as.kernelMatrix(dst)
          for (c in seq_along(numClust)) {
            clustObj    <- specc(K, centers = numClust[c])
            clustLabels <- clustObj[1:nrow(dst)]
            write.csv(clustLabels,
                      paste("DN clustering labels_DN_", percNorm[n], "normalization",
                            sumFactorLN[gl], "grouping", method[m],
                            numClust[c], "clusters.csv", sep = "_"))
          }
          
        } else if (grepl("kmed", method[m])) {
          D_dist <- as.dist(1 - dst)
          for (c in seq_along(numClust)) {
            clustObj    <- pam(D_dist, k = numClust[c], diss = TRUE)
            clustLabels <- clustObj$clustering
            write.csv(clustLabels,
                      paste("DN clustering labels_DN_", percNorm[n], "normalization",
                            sumFactorLN[gl], "grouping", method[m],
                            numClust[c], "clusters.csv", sep = "_"))
          }
          
        } else { #all other techniques use some version of HC, use hclust function with method[m]
          # Hierarchical clustering (ward.D, average, complete)
          clustering <- hclust(as.dist(1 - dst), method = method[m])
          for (c in seq_along(numClust)) {
            clustLabels <- cutree(clustering, k = numClust[c])
            write.csv(clustLabels,
                      paste("DN clustering labels_DN_", percNorm[n], "normalization",
                            sumFactorLN[gl], "grouping", method[m],
                            numClust[c], "clusters.csv", sep = "_"))
          }
        }
      }
    }
  }
}

cat("Done. Cluster label CSVs written to working directory.\n")

