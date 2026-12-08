## DN synaptic output to downstream targets — barplots and heatmaps

#produces plots used for panels in Figures 2A,2C,2H,2J in Liessem, Asinof et al.

#For a chosen behavior (landing or takeoff), fetches all downstream partners of
#the DN set, filters to targets receiving strong input from ≥ minDNs DN groups, & outputs four PDFs:
#   1. Sum barplot (total synapses from all DN groups onto each target)
#   2. Heatmap (DN groups × downstream targets)
#   3. Count barplot (number of DN groups meeting synThresh onto each target)
#   4. CA-to-MN heatmap (synapses from each core assembly groups onto each MN subtype)

#first 3 plots share the same X axis

## options
behavior  <- "takeoff"   # "landing" or "takeoff"
synThresh <- 50          # min synapses from a DN group to count as strongly connected
minDNs    <- 2           # min DN groups meeting synThresh for a target to be included
cacheFile <- paste0("dnDownstream_cache_", behavior, ".rds")  # set to "" to disable

# neuron sets that are used to start plot (landing/takeoff DNs) or are precolored in plots (landing/takeoff core assembly)
landingDNgrps  <- c(11513, 10425, 10280, 11223, 10090, 10065, 19871)
landingDNcols  <- c("#6a3d9a","#c51b7d","#ff7f00","#b2df8a","#33a02c","#fb9a99","#004529")

takeoffDNgrps  <- c(10106, 10117, 10228, 11137, 10957, 27254)
takeoffDNcols  <- c("#82c780","#bf5d28","#3a6cb0","#fcc086","#ed1380","#bfafd4")

landingCAgrps  <- c(800073, 800383, 800898, 802944, 802751)
landingCAcols  <- c("#e32527","#b2202c","#4492c3","#93c4dd","#1d3460")

takeoffCAgrps  <- c(17522, 18714, 15550, 24133, 10274, 17757)
takeoffCAcols  <- c("#c53073","#cf5629","#4492c3","#b2202c","#1d3460","#e22728")

#check that options are selected correctly
stopifnot(behavior  %in% c("landing", "takeoff"))
stopifnot(synThresh > 0)
stopifnot(minDNs    >= 1)

## Load libraries
library(malecns)
library(ggplot2)
library(reshape2)

activeDNgrps <- if (behavior == "landing") landingDNgrps else takeoffDNgrps
activeDNcols <- if (behavior == "landing") landingDNcols else takeoffDNcols
activeCAgrps <- if (behavior == "landing") landingCAgrps else takeoffCAgrps
activeCAcols <- if (behavior == "landing") landingCAcols else takeoffCAcols

# fetch neuron metadata and adjacency matrices
  allNeurons <- neuprintr::neuprint_list2df(neuprintr::neuprint_fetch_custom(
    cypher  = "MATCH (a:Neuron) WHERE (a.upstream > 5 OR a.downstream > 5) AND a.status IN ['Traced','Sensory Anchor','Soma Anchor','Anchor','Primary Anchor','Cervical Anchor'] RETURN a.bodyId AS bodyid, a.status AS status, a.class AS class, a.superclass AS superclass, a.subclass AS subclass, a.group AS group, a.type AS type",
    timeout = 2000
  ))
  allInfo <- mcns_body_annotations(allNeurons$bodyid)

  dnBodyIds <- allNeurons$bodyid[allNeurons$group %in% activeDNgrps]
  caBodyIds <- allNeurons$bodyid[allNeurons$group %in% activeCAgrps]
  allMNs    <- allNeurons$bodyid[allNeurons$superclass %in% "vnc_motor"]
  stopifnot(length(dnBodyIds) > 0, length(caBodyIds) > 0, length(allMNs) > 0)

  # fetch all downstream partners of DN set, then keep only those with a known group
  dnDownstream  <- malecns::mcns_connection_table(dnBodyIds, partners = "outputs", threshold = 1)
  downstreamIds <- unique(dnDownstream$partner)
  downstreamIds <- downstreamIds[!is.na(allNeurons$group[match(downstreamIds, allNeurons$bodyid)])]

  dnAdjMat <- neuprintr::neuprint_get_adjacency_matrix(
    inputids  = dnBodyIds,
    outputids = downstreamIds,
    threshold = 1
  )
  caAdjMat <- neuprintr::neuprint_get_adjacency_matrix(
    inputids  = caBodyIds,
    outputids = allMNs,
    threshold = 1
  )

# key color vectors by group ID 
names(activeDNcols) <- as.character(activeDNgrps)
names(activeCAcols) <- as.character(activeCAgrps)

## aggregate adjacency matrix groupwise
rowGrps <- allNeurons$group[match(rownames(dnAdjMat), allNeurons$bodyid)]
colGrps <- allNeurons$group[match(colnames(dnAdjMat), allNeurons$bodyid)]

dnAdjGrouped <- rowsum(dnAdjMat, rowGrps)
dnAdjGrouped <- t(rowsum(t(dnAdjGrouped), colGrps))
dnAdjGrouped <- dnAdjGrouped[
  !is.na(rownames(dnAdjGrouped)),
  !is.na(colnames(dnAdjGrouped)),
  drop = FALSE
]

#filter downstream to only include groups that receirve ≥ synthresh synapses from ≥ minDNs DN types 
dnAdjSelect <- dnAdjGrouped[, colSums(dnAdjGrouped >= synThresh) >= minDNs, drop = FALSE]

#set names and order
dnRowLabels <- setNames(
  allNeurons$type[match(rownames(dnAdjSelect), allNeurons$group)],
  rownames(dnAdjSelect)
)

synOrder   <- order(colSums(dnAdjSelect))
colOrdered <- colnames(dnAdjSelect)[synOrder]

## make plots
fileStem <- paste("dnDownstream", behavior, Sys.Date(), sep = "_")

#sum barplot
sumVec <- colSums(dnAdjSelect)[synOrder]
dfSum  <- data.frame(
  target   = factor(names(sumVec), levels = colOrdered),
  synapses = as.numeric(sumVec)
)

pSum <- ggplot(dfSum, aes(x = target, y = synapses)) +
  geom_col(fill = "#707070") +
  labs(x = "", y = "\u03a3 synapses from DNs") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))

ggsave(paste0(fileStem, "_sumBarplot.pdf"), pSum,
       width  = max(4, 0.15 * ncol(dnAdjSelect) + 2),
       height = 4)

#heatmap
heatLong        <- reshape2::melt(dnAdjSelect[, synOrder, drop = FALSE],
                                  varnames = c("DN", "target"), value.name = "synapses")
heatLong$DN     <- factor(heatLong$DN,     levels = rev(rownames(dnAdjSelect)))
heatLong$target <- factor(heatLong$target, levels = colOrdered)

rowLabelCols <- activeDNcols[rev(rownames(dnAdjSelect))]

pHeat <- ggplot(heatLong, aes(x = target, y = DN, fill = synapses)) +
  geom_tile(colour = NA) +
  scale_fill_viridis_c(name = "Num.\nSynapses") +
  labs(x = "", y = "") +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.text.y  = element_text(colour = rowLabelCols, size = 8),
    panel.border = element_rect(colour = "black", fill = NA)
  )

ggsave(paste0(fileStem, "_heatmap.pdf"), pHeat,
       width  = max(4, 0.15 * ncol(dnAdjSelect) + 2),
       height = max(3, 0.40 * nrow(dnAdjSelect) + 2))

#barplot with DN input count
countVec <- colSums(dnAdjSelect >= synThresh)[synOrder]
dfCount  <- data.frame(
  target = factor(names(countVec), levels = colOrdered),
  nDNs   = as.numeric(countVec)
)

pCount <- ggplot(dfCount, aes(x = target, y = nDNs)) +
  geom_col(fill = "#707070") +
  scale_y_continuous(breaks = seq(0, length(activeDNgrps)),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = "", y = paste0("DN groups with \u2265", synThresh, " synapses")) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))

ggsave(paste0(fileStem, "_countBarplot.pdf"), pCount,
       width  = max(4, 0.15 * ncol(dnAdjSelect) + 2),
       height = 4)

#heatmap with CA -> MN outputs
caRowGrps  <- allNeurons$group[match(rownames(caAdjMat), allNeurons$bodyid)]
mnSubclass <- allNeurons$subclass[match(colnames(caAdjMat), allNeurons$bodyid)]

# keep only MN columns with a known subclass
keepMN    <- !is.na(mnSubclass)
caAdjFilt <- caAdjMat[, keepMN, drop = FALSE]
mnSubFilt <- mnSubclass[keepMN]

caAdjGrouped <- rowsum(caAdjFilt, caRowGrps)
caAdjGrouped <- t(rowsum(t(caAdjGrouped), mnSubFilt))
caAdjGrouped <- caAdjGrouped[!is.na(rownames(caAdjGrouped)), , drop = FALSE]

# CA group IDs stay as row names (unique); axis is relabeled to type names via
# scale_y_discrete, which tolerates repeated labels (two CA groups can share a type)
caRowOrder   <- rev(rownames(caAdjGrouped))

###commented text replaced by redundant block below
#the commented block sets rownames by type instead of group (colored by group either way)
#groups are usually more convenient due to shared types across both core assembly sets
# caTypeLabels <- setNames(
#   allNeurons$type[match(rownames(caAdjGrouped), allNeurons$group)],
#   rownames(caAdjGrouped)
# )

# caTypeLabels <- setNames(
#   rownames(caAdjGrouped),
#   rownames(caAdjGrouped)
# )

mnLong           <- reshape2::melt(caAdjGrouped,
                                   varnames = c("caGroup", "mnSubtype"), value.name = "synapses")
mnLong$caGroup   <- factor(mnLong$caGroup,   levels = caRowOrder)
mnLong$mnSubtype <- factor(mnLong$mnSubtype, levels = colnames(caAdjGrouped))

rowLabelColsCA <- activeCAcols[caRowOrder]

pCA <- ggplot(mnLong, aes(x = mnSubtype, y = caGroup, fill = synapses)) +
  geom_tile(colour = NA) +
  scale_fill_viridis_c(name = "Num.\nSynapses") +
  labs(x = "MN subtype", y = "") +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y  = element_text(colour = rowLabelColsCA, size = 8),
    panel.border = element_rect(colour = "black", fill = NA)
  )

ggsave(paste0(fileStem, "_caToMN.pdf"), pCA,
       width  = max(4, 0.30 * ncol(caAdjGrouped) + 2),
       height = max(3, 0.40 * nrow(caAdjGrouped) + 2))
