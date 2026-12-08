## Cosine similarity across DNs — scatter + 1D marginal plots

#generates panels such as Fig. 1B. Set up to work in maleCNS connectome (subclass "descending_neuron" to find DNs)

#Computes cosine similarity across DN types based on input or output connectivity, then plots: 
# 1. scatter of similarity to two chosen DNs, 
# 2. two 1D hashmark-based plots of frequency.

# options
comparisonDN  <- c("10425", "11513")   # body IDs of the two reference DNs (DNp10, DNp07)
grouping      <- "type"                # "group" or "type"
connectivity  <- "output"              # "output" or "input"
stopifnot(grouping     %in% c("group", "type"))
stopifnot(connectivity %in% c("output", "input"))

dnColors <- c("#000000","#000000","#000000","#000000",
              "#6a3d9a","#c51b7d","#ff7f00","#b2df8a","#33a02c","#fb9a99","#004529")
names(dnColors) <- as.character(c(
  10117, 11137, 10106, 10228,
  11513, 10425, 10280, 11223, 10090, 10065, 19871
))

# load libraries
library(neuprintr)
library(malecns)
library(lsa)

# fetch neuron data and adjacency matrix from neuPrint
  allNeurons <- neuprintr::neuprint_list2df(neuprintr::neuprint_fetch_custom(
    cypher = "MATCH (a:Neuron) WHERE (a.upstream > 5 OR a.downstream > 5) AND a.status IN ['Traced','Sensory Anchor','Soma Anchor','Anchor','Primary Anchor','Cervical Anchor'] RETURN a.bodyId AS bodyid, a.status AS status, a.class AS class, a.superclass AS superclass, a.subclass AS subclass, a.group AS group, a.type AS type, a.upstream AS upstream",
    timeout = 2000
  ))
  allInfo       <- mcns_body_annotations(allNeurons$bodyid)
  allDescending <- allInfo$bodyid[allInfo$superclass %in% "descending_neuron"]

  # fetch adjacency matrix: orientation depends on connectivity mode
  # output: rows = DNs (sources), cols = all neurons (targets)
  # input:  rows = all neurons (sources), cols = DNs (targets)
  if (connectivity == "output") {
    dnAdjMat <- neuprint_get_adjacency_matrix(
      inputids  = allDescending,
      outputids = allNeurons$bodyid
    )
  } else {
    dnAdjMat <- neuprint_get_adjacency_matrix(
      outputids = allDescending,
      inputids  = allNeurons$bodyid
    )
  } 

# convert body IDs in comparisonDN and dnColors to type or group labels
if (grouping == "type") {
  comparisonDN    <- allInfo$type[match(comparisonDN,        allInfo$group)]
  names(dnColors) <- allInfo$type[match(names(dnColors),     allInfo$group)]
}

# guard statement for case where comparison DN lookup fails
stopifnot(!any(is.na(comparisonDN)))

# save axis label colors before removing NA entries from dnColors
axisColors <- dnColors[comparisonDN]

# remove any dnColors entries where group->type lookup returned NA
dnColors <- dnColors[!is.na(names(dnColors))]

##  build groupwise row/col labels for the adjacency matrix
# output toggled: rows = DNs, cols = all_neurons
# input  toggled: rows = all_neurons, cols = DNs
if (connectivity == "output") {
  if (grouping == "group") {
    rowGrps <- allInfo$group[match(allDescending,     allInfo$bodyid)]
    colGrps <- allInfo$group[match(allNeurons$bodyid, allInfo$bodyid)]
  } else {
    rowGrps <- allInfo$type[match(allDescending,      allInfo$bodyid)]
    colGrps <- allInfo$type[match(allNeurons$bodyid,  allInfo$bodyid)]
  }
} else {
  if (grouping == "group") {
    rowGrps <- allInfo$group[match(allNeurons$bodyid, allInfo$bodyid)]
    colGrps <- allInfo$group[match(allDescending,     allInfo$bodyid)]
  } else {
    rowGrps <- allInfo$type[match(allNeurons$bodyid,  allInfo$bodyid)]
    colGrps <- allInfo$type[match(allDescending,      allInfo$bodyid)]
  }
}

# sum adjacency matrix by group/type 
dnAdjMatSummed <- rowsum(dnAdjMat, rowGrps)
dnAdjMatSummed <- t(rowsum(t(dnAdjMatSummed), colGrps))
dnAdjMatSummed <- dnAdjMatSummed[
  which(!is.na(rownames(dnAdjMatSummed))),
  which(!is.na(colnames(dnAdjMatSummed)))
]

## calculate cosine similarity matrix across all DN types
#   output: dnAdjMatSummed is DN_types x target_types  (transpose so DNs are columns)
#   input:  dnAdjMatSummed is source_types x DN_types  
if (connectivity == "output") {
  dst <- cosine(t(dnAdjMatSummed))
} else {
  dst <- cosine(dnAdjMatSummed)
}
dst[is.na(dst)] <- 0

#extract similarity rows for each comparison DN
stopifnot(all(comparisonDN %in% rownames(dst)))
dstReduced <- dst[comparisonDN, ]

#build per-point color vector (gray default; highlighted DNs use assigned color)
plotCol <- rep("#909090", ncol(dstReduced))
names(plotCol) <- colnames(dstReduced)
plotCol[names(dnColors)] <- dnColors

#build per-point size vector (highlighted DNs larger than background)
plotCex <- rep(0.8, ncol(dstReduced))
names(plotCex) <- colnames(dstReduced)
plotCex[names(dnColors)] <- 1.5

## plots
pdf(paste0("dnCossim_scatter_", connectivity, ".pdf"))
plot(dstReduced[1, ], dstReduced[2, ],
     col = plotCol, pch = 19, cex = plotCex,
     xlim = c(0, 1), ylim = c(0, 1),
     xlab = paste("Similarity to ", comparisonDN[1]), ylab = paste("Similarity to ", comparisonDN[2]))
dev.off()

pdf(paste0("dnCossim_marginal_x_", connectivity, ".pdf"))
plot(
  dstReduced[1, ], rep(1, ncol(dstReduced)),
  type = "h",
  col  = plotCol,
  xlim = c(0, 1),
  xlab = paste("Cosine Similarity to", comparisonDN[1]),
  ylab = "",
  yaxt = "n"
)
dev.off()

pdf(paste0("dnCossim_marginal_y_", connectivity, ".pdf"))
plot(
  dstReduced[2, ], rep(1, ncol(dstReduced)),
  type = "h",
  col  = plotCol,
  xlim = c(0, 1),
  xlab = paste("Cosine Similarity to", comparisonDN[2]),
  ylab = "",
  yaxt = "n"
)
dev.off()
