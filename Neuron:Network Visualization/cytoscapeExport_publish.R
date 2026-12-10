## Generate network diagram in cytoscape
#Takes a set of body IDs (and/or named presets), builds a type- or group-aggregated
#adjacency matrix, converts to igraph, and exports to Cytoscape via RCy3.

# Cytoscape must be open or you'll hit an error at the end!

#presets set by "includeThese" variable are appended to seedBodyids without replacing those values
#multiple presets can be combined, e.g. includeThese <- c("landing_dn", "landing_ca")

#to include all MN IDs downstream of selected bodyids (including both seedBodyids and includeThese IDs) select "TRUE" for includeMNs. These will be grouped typewise.

# for example to make Fig. S2E, you would have seedBodyids empty, includeThese would have "landing_dn" and "landing_ca," and includeMNs would be set to TRUE

## Options 
seedBodyids=c() # body IDs to include (numeric; may be empty)
includeThese <- c() #c("takeoff_dn","takeoff_ca")  #c("landing_dn","landing_ca")

grouping     <- "group"                 # aggregate matrix (aside from MNs) by "type" or "group"
synThresh    <- 1                      # min synapse count for adjacency matrices and connection tables called from neuprint (bodyid-wise threshold)
includeMNs   <- TRUE                  # if TRUE, append mono/disynaptic vnc_motor neurons

# node color fallbacks (applied when no more specific rule matches)
seedColor  <- "#e29913"   # user-specified seed neurons (no preset or known-color match)
mnColor    <- "#898989"   # vnc_motor neurons
vpnColor   <- "#34938c"   # visual_projection neurons
otherColor <- "#d3d3d3"   # everything else

# manual color overrides — highest priority, override all color rules 
# keys are node labels (use type strings when grouping="type" and group IDs when grouping="group" EXCEPT MNs are always grouped by type)
knownNeuronColors <- c(
  # "DNp01" = "#000000"   # Giant Fiber as an example: uncomment/edit as needed
)

## predefined presets
#colors reflect labeling used throughout Liessem, Asinof et al. 
presetDefs <- list(
  landing_dn = list(
    groups = c(11513, 10425, 10280, 11223, 10090, 10065, 19871),
    colors = c("#6a3d9a", "#c51b7d", "#ff7f00", "#b2df8a", "#33a02c", "#fb9a99", "#004529")
  ),
  takeoff_dn = list(
    groups = c(10106, 10117, 10228, 11137, 10957, 27254),
    colors = c("#82c780", "#bf5d28", "#3a6cb0", "#fcc086", "#ed1380", "#bfafd4")
  ),
  landing_ca = list(
    groups = c(800073, 800383, 800898, 802944, 802751),
    colors = c("#e32527", "#b2202c", "#4492c3", "#93c4dd", "#1d3460")
  ),
  takeoff_ca = list(
    groups = c(17522, 18714, 15550, 24133, 10274, 17757),
    colors = c("#c53073", "#cf5629", "#4492c3", "#b2202c", "#1d3460", "#e22728")
  )
)

# stop script if grouping options aren't valid
stopifnot(grouping %in% c("type", "group"))
if (length(includeThese) > 0)
  stopifnot(all(includeThese %in% names(presetDefs)))

## load libraries
library(neuprintr)
library(malecns)
library(igraph)
library(RCy3)

## fetch neuron metadata from Neuprint
  allNeurons <- neuprintr::neuprint_list2df(neuprintr::neuprint_fetch_custom(
    cypher  = "MATCH (a:Neuron) WHERE (a.upstream > 5 OR a.downstream > 5) AND a.status IN ['Traced','Sensory Anchor','Soma Anchor','Anchor','Primary Anchor','Cervical Anchor'] RETURN a.bodyId AS bodyid, a.status AS status, a.class AS class, a.superclass AS superclass, a.subclass AS subclass, a.group AS group, a.type AS type",
    timeout = 2000
  ))
  allInfo <- mcns_body_annotations(allNeurons$bodyid)

# helper function to expand body IDs that all share the same type or group
expandByLabel <- function(bids, allInfo, grouping) {
  if (grouping == "type") {
    labels <- unique(allInfo$type[allInfo$bodyid %in% bids])
    labels  <- labels[!is.na(labels)]
    list(bodyids = allInfo$bodyid[allInfo$type  %in% labels], labels = labels)
  } else {
    labels <- unique(allInfo$group[allInfo$bodyid %in% bids])
    labels  <- labels[!is.na(labels)]
    list(bodyids = allInfo$bodyid[allInfo$group %in% labels],
         labels  = as.character(labels))
  }
}

# append selected presets to seed body IDs
originalSeedBodyids <- seedBodyids

if (length(includeThese) > 0) {
  allPresetGroups <- unlist(lapply(presetDefs[includeThese], `[[`, "groups"))
  presetBodyids   <- allInfo$bodyid[allInfo$group %in% allPresetGroups]
  seedBodyids     <- unique(c(seedBodyids, presetBodyids[!is.na(presetBodyids)]))
}

stopifnot(length(seedBodyids) > 0)

# expand to all body IDs sharing the same type/group as seeds
result       <- expandByLabel(seedBodyids, allInfo, grouping)
matchBodyids <- result$bodyids
seedLabels   <- result$labels

# labels from user-specified seeds only (used for seedColor fallback)
originalSeedLabels <- if (length(originalSeedBodyids) > 0)
  expandByLabel(originalSeedBodyids, allInfo, grouping)$labels else character(0)

#print number of IDs after expansion
cat("Seed labels found:", paste(seedLabels, collapse = ", "), "\n")
cat("Total body IDs after expansion:", length(matchBodyids), "\n")

#  append mono/disynaptic motor neurons downstream of bodyids (if specified)
#uses the same threshold specified at top for the adjacency matrix
if (includeMNs) {
  allMNbodyids <- allInfo$bodyid[allInfo$superclass %in% "vnc_motor"]

  monoCon      <- mcns_connection_table(matchBodyids, partners = "outputs",
                                        threshold = synThresh)
  monoPartners <- unique(monoCon$partner)
  monoMNs      <- monoPartners[monoPartners %in% allMNbodyids]

  intermediateIDs <- monoPartners[!monoPartners %in% allMNbodyids]
  intermediateIDs <- intermediateIDs[!is.na(intermediateIDs)]
  diMNs <- allMNbodyids[0]
  if (length(intermediateIDs) > 0) {
    diCon <- mcns_connection_table(intermediateIDs, partners = "outputs",
                                   threshold = synThresh)
    diMNs <- unique(diCon$partner[diCon$partner %in% allMNbodyids])
  }

  reachableMNs <- unique(c(monoMNs, diMNs))
  cat("Motor neurons reachable within 2 hops:", length(reachableMNs), "\n")

  seedBodyids  <- unique(c(seedBodyids, reachableMNs))
  result2      <- expandByLabel(seedBodyids, allInfo, grouping)
  matchBodyids <- result2$bodyids
  seedLabels   <- result2$labels
  cat("Updated total body IDs after adding MNs:", length(matchBodyids), "\n")
}

# fetch adjacency matrix
adjMat <- neuprint_get_adjacency_matrix(bodyids = matchBodyids,threshold = synThresh)
adjMat[is.na(adjMat)] <- 0

# aggregate by type or group 
mnBodyids_all <- allInfo$bodyid[allInfo$superclass %in% "vnc_motor"]
isMN_row      <- rownames(adjMat) %in% as.character(mnBodyids_all)
isMN_col      <- colnames(adjMat) %in% as.character(mnBodyids_all)

if (grouping == "type") {
  rowLabels <- allInfo$type[ match(rownames(adjMat), as.character(allInfo$bodyid))]
  colLabels <- allInfo$type[ match(colnames(adjMat), as.character(allInfo$bodyid))]
} else {
  rowLabels <- as.character(allInfo$group[match(rownames(adjMat), as.character(allInfo$bodyid))])
  colLabels <- as.character(allInfo$group[match(colnames(adjMat), as.character(allInfo$bodyid))])
  # Override: label MN body IDs by type instead of group
  rowLabels[isMN_row] <- allInfo$type[match(rownames(adjMat)[isMN_row], as.character(allInfo$bodyid))]
  colLabels[isMN_col] <- allInfo$type[match(colnames(adjMat)[isMN_col], as.character(allInfo$bodyid))]
}

keepRows  <- !is.na(rowLabels)
keepCols  <- !is.na(colLabels)
adjMat    <- adjMat[keepRows, keepCols, drop = FALSE]
rowLabels <- rowLabels[keepRows]
colLabels <- colLabels[keepCols]

adjMatGrouped <- rowsum(adjMat, rowLabels)
adjMatGrouped <- t(rowsum(t(adjMatGrouped), colLabels))

cat("Grouped adjacency matrix dimensions:", dim(adjMatGrouped), "\n")

## build igraph object 
neuronGraph <- igraph::graph_from_adjacency_matrix(
  adjmatrix = adjMatGrouped,
  mode      = "directed",
  weighted  = TRUE,
  diag      = FALSE
)

## assign node colors
#sorted by rule priority order if coloring rules overlap for a node

#fallback
nodeColors <- rep(otherColor, length(V(neuronGraph)))
names(nodeColors) <- V(neuronGraph)$name

#superclass-based colors (visual_projection, vnc_motor)
superclassColors <- c(visual_projection = vpnColor, vnc_motor = mnColor)
for (sc in names(superclassColors)) {
  # MNs are always labeled by type; other neurons follow the grouping option
  useType  <- (grouping == "type" || sc == "vnc_motor")
  scLabels <- if (useType) {
    unique(allInfo$type[allInfo$superclass %in% sc])
  } else {
    as.character(unique(allInfo$group[allInfo$superclass %in% sc]))
  }
  nodeColors[names(nodeColors) %in% scLabels] <- superclassColors[sc]
}

#user-specified seed neurons (non-preset body IDs only)
if (length(originalSeedLabels) > 0)
  nodeColors[names(nodeColors) %in% as.character(originalSeedLabels)] <- seedColor

#preset canonical colors — build a flat group→color map, then assign in one pass
allPresetGrps  <- unlist(lapply(presetDefs, `[[`, "groups"))
allPresetCols  <- setNames(unlist(lapply(presetDefs, `[[`, "colors")),
                            as.character(allPresetGrps))
if (grouping == "type") {
  # Build type→color via all unique type-group pairs to avoid first-hit
  # ambiguity from match() when a type spans multiple groups
  typeGroupDf       <- unique(allInfo[, c("type", "group")])
  typeGroupDf       <- typeGroupDf[!is.na(typeGroupDf$type) & !is.na(typeGroupDf$group), ]
  typeGroupDf$color <- allPresetCols[as.character(typeGroupDf$group)]
  typeGroupDf       <- typeGroupDf[!is.na(typeGroupDf$color), ]
  typeGroupDf       <- typeGroupDf[!duplicated(typeGroupDf$type), ]
  typeColorMap      <- setNames(typeGroupDf$color, typeGroupDf$type)
  groupColor        <- typeColorMap[names(nodeColors)]
} else {
  groupColor <- allPresetCols[names(nodeColors)]
}
hasPresetColor <- !is.na(groupColor)
nodeColors[hasPresetColor] <- groupColor[hasPresetColor]

#  manual overrides (highest priority)
if (length(knownNeuronColors) > 0) {
  knownMatch <- knownNeuronColors[names(nodeColors)]
  nodeColors[!is.na(knownMatch)] <- knownMatch[!is.na(knownMatch)]
}

V(neuronGraph)$color     <- nodeColors
V(neuronGraph)$textColor <- "#404040"
V(neuronGraph)$height    <- 10
V(neuronGraph)$width     <- 10

# assign edge colors based on source node 
topBottom <- ends(neuronGraph, E(neuronGraph))
E(neuronGraph)$sourceColor <- nodeColors[match(topBottom[, 1], names(nodeColors))]

## export to cytoscape
RCy3::createNetworkFromIgraph(igraph = neuronGraph)
