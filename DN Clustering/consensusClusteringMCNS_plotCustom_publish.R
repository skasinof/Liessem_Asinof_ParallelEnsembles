## Consensus clustering — final clustering and figure generation.
#
# Reads all cluster label CSVs, computes the consensus Hamming distance
# matrix, performs the final chosen clustering, and generates:
#   -consensus similarity heatmap with colored dendrogram
#   -VNC region output heatmap ordered by cluster (outputs mode only)
#   -for each annotation, distribution of those annotations across clusters/in order of heatmap
#   -DN-to-DN monosynaptic connectivity and ShREC effective connectivity heatmaps
#   -scatter plots comparing each clusters' average within- vs between-cluster connectivity

# OPTIONS
numClust   <- 57 #(final cluster counts used in manuscript: #inputs 78 #outputs 57)
clustStyle <- "average"   # "average", "complete", "ward.D", or "kmed" ("average" used in manuscript)
outInp     <- "outputs"    # "inputs" or "outputs"
split_g06  <- 1 #if DNs are typewise, splits DNg06 into DNg19871 type and DNg06 type as in the manuscript

# FILE PATHS
labelDir       <- "#PUT DIRECTORY FOR LABELS HERE"

# FILE PATHS FOR DN-DN ADJACENCY MATRICES
monoDNFile     <- "DIRECTORY TO READ MONOSYNAPTIC DN-DN CONNECTIVITY HEATMAP"
monoDNnormFile <- "DIRECTORY TO READ MONOSYNAPTIC (normalized) DN-DN CONNECTIVITY HEATMAP"

# LIBRARIES
library(neuprintr)
library(malecns)
library(dendextend)
library(gplots)
library(bit64)
library(cluster)
library(readr)
library(stringr)

# FETCH METADATA
mdf         <- mcns_dvid_annotations()
query.ids   <- as.integer64(mdf$bodyid)
query_info  <- mcns_neuprint_meta(query.ids)
query_info2 <- query_info[!(query_info$superclass %in% c("Unknown", "TBD", "Glia", NA)), ]

query_info2$bodyid <- as.character(query_info2$bodyid)

if (split_g06 == 1) {
  query_info2$type[query_info2$group %in% 19871] <- "DNg19871"
}

query.ids2    <- na.omit(query_info2$bodyid)
allDescending <- query_info2$bodyid[query_info2$superclass %in% "descending_neuron"]

# LOAD LABEL FILES, BUILD HAMMING DISTANCE MATRIX
path          <- paste0(labelDir, "DN ", outInp, "/")
allLabelFiles <- list.files(path)
initialize    <- read.csv(paste0(path, allLabelFiles[1]))

nDN       <- nrow(initialize)
nFiles    <- length(allLabelFiles)
allLabels <- matrix(NA, nDN, nFiles)
rownames(allLabels) <- initialize$X

for (i in seq_along(allLabelFiles)) {
  labelFile      <- read.csv(paste0(path, allLabelFiles[i]))
  allLabels[, i] <- labelFile$x
}

hammingDist <- matrix(0, nDN, nDN)
for (f in seq_len(nFiles))
  hammingDist <- hammingDist + outer(allLabels[, f], allLabels[, f], "!=")
hammingDist <- hammingDist / nFiles
rownames(hammingDist) <- rownames(allLabels)
colnames(hammingDist) <- rownames(allLabels)

#FINAL CLUSTERING
if (grepl("outputs", outInp)) {
  set.seed(99)
} else {
  set.seed(102)
} #set random seed consistently according to inputs or outputs

allColors <- sample(colors(), numClust, replace = FALSE)

D_dist <- as.dist(hammingDist)

  #Hierarchical clustering using specified method (average, complete, or ward.D)
  clustering <- hclust(D_dist, method = clustStyle)
  dendCopy   <- as.dendrogram(clustering)
  
  RV <- dendCopy %>%
    set("labels_col",       value = allColors, k = numClust) %>%
    set("branches_k_color", value = allColors, k = numClust) %>%
    set("branches_lwd", 3) %>%
    ladderize
  
  CV <- dendCopy %>%
    set("labels_col",       value = allColors, k = numClust) %>%
    set("branches_k_color", value = allColors, k = numClust) %>%
    set("branches_lwd", 3) %>%
    ladderize
  
  labels   <- CV %>% cutree(numClust)

  cvLabCol <- get_leaves_branches_col(CV)
  clustCol <- labels_colors(CV)
  if (grepl(outInp,"outputs")==1){
  
  #FORCE COLORS
  #landing cluster is blue
  p7lab=clustCol["DNp07"]
  clustCol[clustCol %in% p7lab] <- "#8ec6ea" 
  
  #takeoff cluster is yellow
  p2lab=clustCol["DNp02"]
  clustCol[clustCol %in% p2lab] <- "#efc490"
  
  a13lab=clustCol["DNa13"]
  clustCol[clustCol %in% a13lab] <- "#513d8a"
  
  p42lab=clustCol["DNp42"]
  clustCol[clustCol %in% p42lab] <- "#9d6493"
  
  g108lab=clustCol["DNg108"]
  clustCol[clustCol %in% g108lab] <- "#6d925f"
  }
  
  rOrder <- rownames(hammingDist)[order.dendrogram(CV)]
  
  pdf(paste("heatmap", "consensusClust", clustStyle, numClust, outInp, ".pdf", sep = "_"),
      height = 4000 / 72, width = 4000 / 72)
  heatmap.2(1 - hammingDist,
            Rowv = RV, Colv = CV, trace = "none",
            col  = rev(gray(seq(0, .99, .01))),
            RowSideColors = cvLabCol[order(order.dendrogram(CV))],
            ColSideColors = cvLabCol[order(order.dendrogram(CV))])
  dev.off()


#REGION OUTPUTS FOR EACH DN
if (grepl("outputs", outInp)) {
  
  dnROIout    <- neuprint_get_roiInfo(allDescending)
  dnROIoutVNC <- dnROIout[, c(
    "LegNp(T1)(R).downstream", "LegNp(T1)(L).downstream",
    "LegNp(T2)(R).downstream", "LegNp(T2)(L).downstream",
    "LegNp(T3)(R).downstream", "LegNp(T3)(L).downstream",
    "IntTct.downstream", "LTct.downstream",
    "NTct(UTct-T1)(L).downstream", "NTct(UTct-T1)(R).downstream",
    "WTct(UTct-T2)(L).downstream", "WTct(UTct-T2)(R).downstream",
    "HTct(UTct-T3)(L).downstream", "HTct(UTct-T3)(R).downstream",
    "ANm.downstream"
  )]
  
  combinedDnROI <- rowsum(dnROIoutVNC,
                          query_info2$type[match(allDescending, query_info2$bodyid)])
  combinedDnROI[is.na(combinedDnROI)] <- 0
  
  combinedDnROI_reduced <- matrix(0, nrow(combinedDnROI), 5)
  rownames(combinedDnROI_reduced) <- rownames(combinedDnROI)
  
  combinedDnROI_reduced[, 1] <- rowSums(combinedDnROI[, c(
    "LegNp(T1)(R).downstream", "LegNp(T1)(L).downstream",
    "LegNp(T2)(R).downstream", "LegNp(T2)(L).downstream",
    "LegNp(T3)(R).downstream", "LegNp(T3)(L).downstream")])
  combinedDnROI_reduced[, 2] <- combinedDnROI[, "IntTct.downstream"]
  combinedDnROI_reduced[, 3] <- combinedDnROI[, "LTct.downstream"]
  combinedDnROI_reduced[, 4] <- rowSums(combinedDnROI[, c(
    "NTct(UTct-T1)(L).downstream", "NTct(UTct-T1)(R).downstream",
    "WTct(UTct-T2)(L).downstream", "WTct(UTct-T2)(R).downstream",
    "HTct(UTct-T3)(L).downstream", "HTct(UTct-T3)(R).downstream")])
  combinedDnROI_reduced[, 5] <- combinedDnROI[, "ANm.downstream"]
  
  outputTotal <- matrix(NA, nrow(combinedDnROI), 1)
  for (i in seq_len(nrow(combinedDnROI))) {
    outputTotal[i] <- sum(
      query_info2$downstream[query_info2$type %in% rownames(combinedDnROI)[i]]
    )
  }
  
  combinedDnROI_reduced_norm <- combinedDnROI_reduced /
    matrix(rep(outputTotal, 5), ncol = 5)
  colnames(combinedDnROI_reduced_norm) <- c("Legs", "IntTect", "LowerTect",
                                            "UpperTect", "Abdomen")
  
  pdf(paste("heatmap region", numClust, clustStyle, outInp, ".pdf"),
      height = 4200 / 72, width = 800 / 72)
  heatmap.2(
    combinedDnROI_reduced_norm[match(rOrder, rownames(combinedDnROI_reduced_norm)), ],
    breaks = seq(0, .5, .005), trace = "none", Rowv = NA, Colv = NA,
    col    = rev(gray(seq(0, .99, .01))))
  dev.off()
}

#WRITE CLUSTER COLOR TABLE AND PLOT HISTOGRAM OF CLUSTER SIZES
writeColors <- data.frame(
  color   = clustCol[rownames(hammingDist)],
  dnType  = rownames(hammingDist),
  cluster = labels
)

write.csv(writeColors,
          paste("DN colors", numClust, "clusters", clustStyle, "clustering", outInp, ".csv",
                sep = "_"))

pdf(paste("histogram of DN counts", outInp, ".pdf", sep = "_"))
hist(tabulate(writeColors$cluster),
     breaks = seq(0, max(tabulate(writeColors$cluster)), 1),
     xlim = c(0, 40), ylim = c(0, 25),
     xlab = "Cluster size", main = "Distribution of cluster sizes")
dev.off()
# 

#DN-TO-DN CONNECTIVITY HEATMAPS

#plots DN-DN connectivity (adjacency matrices in the order of the clustering 
#established above, then computes inter/within-cluster connectivity measurements)

plotDNtoDN <- 1 #toggle plots
if (plotDNtoDN) {
  # ── Monosynaptic (raw synapse counts) ────────────────────────────────────────
  monoDN <- as.matrix(read_csv(monoDNFile, col_types = "n")[, -1])
  colnames(monoDN)[grepl("DNp51", colnames(monoDN))] <- "DNp51,DNpe019" #other code saves with this type by default
  rownames(monoDN) <- colnames(monoDN)

  pdf(paste("heatmap", "consensusClust", clustStyle, numClust, outInp,
            "directDNtoDN_unclipped.pdf", sep = "_"),
      height = 4000 / 72, width = 4000 / 72)
  heatmap.2(
    monoDN[match(rOrder, rownames(monoDN)), match(rOrder, colnames(monoDN))],
    trace  = "none",
    col    = colorRampPalette(c("blue", "white", "red"))(100),
    breaks = seq(-1800, 1800, 36), Rowv = NA, Colv = NA)
  dev.off()

  # ── Monosynaptic (output-normalised) with cluster boundary lines ──────────────
  monoDNnormOut <- as.matrix(read_csv(monoDNnormFile, col_types = "n")[, -1])
  colnames(monoDNnormOut)[grepl("DNp51", colnames(monoDNnormOut))] <- "DNp51,DNpe019"
  rownames(monoDNnormOut) <- colnames(monoDNnormOut)

  pdf(paste("heatmap", "consensusClust", clustStyle, numClust, outInp,
            "monoDNtoDN_outputNorm_lines.pdf", sep = "_"),
      height = 4000 / 72, width = 4000 / 72)
  heatmap.2(
    monoDNnormOut[match(rOrder, rownames(monoDNnormOut)),
                  match(rOrder, colnames(monoDNnormOut))],
    trace    = "none",
    col      = colorRampPalette(c("blue", "white", "red"))(100),
    breaks   = seq(-.00625, .00625, .000125),
    Rowv = NA, Colv = NA,
    colsep   = which(abs(diff(labels[rOrder])) > 0),
    rowsep   = which(abs(diff(labels[rOrder])) > 0),
    sepcolor = "black")
  dev.off()

  # ── Within- vs between-cluster connectivity statistics ────────────────────────
  #set diagonal to NA
  shrecDN_nodiag <- shrecDN
  diag(shrecDN_nodiag) <- NA

  monoDNnodiag <- monoDNnormOut
  diag(monoDNnodiag) <- NA

  #preallocate matrices
  within      <- matrix(NA, 1, max(labels))
  betweenTo   <- matrix(NA, 1, max(labels))
  betweenFrom <- matrix(NA, 1, max(labels))
  withinMono  <- matrix(NA, 1, max(labels))
  betweenMono <- matrix(NA, 1, max(labels))

  for (l in 1:max(labels)) {
    lInd     <- names(labels)[labels == l]
    not_lInd <- names(labels)[labels != l]

    within[l]      <- mean(shrecDN_nodiag[lInd, lInd],   na.rm = TRUE)
    betweenTo[l]   <- mean(shrecDN[lInd, not_lInd],       na.rm = TRUE)
    betweenFrom[l] <- mean(shrecDN[not_lInd, lInd],       na.rm = TRUE)
    withinMono[l]  <- mean(monoDNnodiag[lInd, lInd],      na.rm = TRUE)
    betweenMono[l] <- mean(monoDNnodiag[lInd, not_lInd],  na.rm = TRUE)
  }

  # ── Within vs between scatter plots ──────────────────────────────────────────
  clusterColors <- allColors[1:max(labels)]

  pdf(paste("within_vs_between_connectivity", numClust, clustStyle, outInp, ".pdf",
            sep = "_"))

  # Monosynaptic (output-normalised): within-cluster vs between-cluster
  plot(abs(100*as.vector(withinMono)),abs(100*as.vector(betweenMono)),
       pch  = 19, col = clusterColors,
       xlab = "Mean within-cluster connectivity (output-normalised)",
       ylab = "Mean between-cluster connectivity (output-normalised)",
       xlim=c(0,100*max(c(betweenMono,withinMono),na.rm = T)),
       ylim = c(0,100*max(c(betweenMono,withinMono),na.rm = T)),
       main = paste("Monosynaptic: within vs. between —", numClust, "clusters"))
  abline(0, 1, lty = 2, col = "grey50")

  dev.off()

}

