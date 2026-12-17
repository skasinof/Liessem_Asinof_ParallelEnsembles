## ShREC: effective mono- and disynaptic connectivity from DNs to motor neurons
#Estimates disynaptic influence of a chosen DN set onto all motor neurons (or a subclass of MNs).
#Briefly, adds direct connections to indirect connections, the latter are scaled using a logistic activation function. 
#all connections have their sign assigned by NT type

# Outputs:
#   heatmap_total  — total effective connectivity (direct + diE + diI)
#   heatmap_E      — disynaptic excitatory component only  (diE)
#   heatmap_I      — disynaptic inhibitory component only  (diI)
#   barplot_sum    — colSums of mat_total across all DNs, one bar per heatmap column (direct+diE+diI)
#   barplot_Ecount — number of DN types with E > ecThresh, per heatmap column (#diE>thresh)
#   barplot_Icount — number of DN types with I < -ecThresh, per heatmap column (#diI<-thresh)

##Options
behavior              <- "landing"  # "landing", "takeoff", or "custom"
customDNgrps          <- c()        # group IDs to use when behavior = "custom"
mnSubset              <- "leg"      # "all"  = all vnc_motor neurons
                                    # "leg"  = fl, ml, hl subclasses only
                                    # "wing" = wm subclass only
                                    # or a character vector of subclass names

mnGrouping            <- "subclass_type"     # "type"          = group MNs by type only
                                    # "subclass_type"  = group MNs by subclass_type
filterUntypedMNs      <- TRUE      # if TRUE, exclude MN types matching MN[a-z]{2}[0-9]{2}--this excludes MNs that have not been appropriately typed yet
minThresh             <- 10         # (synapses)- lower bound of logistic transform for synaptic intermediates. values below this=0
maxThresh             <- 50         # (synapses)- upper bound of logistic transform for synaptic intermediates. values above this=1
synThresh             <- 1          # when pulling adjacency matrices, this is the minimum # of synapses requested
ecThresh              <- 0.004      # shrec threshold for count barplots
normalizeByInputTotal <- TRUE       # divide matrices by total upstream count of each MN
behaviorStr           <- if (identical(behavior, "custom")) {
                          paste0("custom-", paste(sort(customDNgrps), collapse = "."))
                        } else { behavior }

# predefined DN sets
landingDNgrps <- c(11513, 10425, 10280, 11223, 10090, 10065, 19871)
takeoffDNgrps <- c(10106, 10117, 10228, 11137, 10957, 27254)

#check options are input correctly
stopifnot(behavior %in% c("landing", "takeoff", "custom"))
if (identical(behavior, "custom")) stopifnot(length(customDNgrps) > 0)
stopifnot(mnGrouping %in% c("type", "subclass_type"))

# load libraries
library(neuprintr)
library(malecns)
library(ggplot2)

# pick active DN set
activeDNgrps <- switch(behavior,
  landing = landingDNgrps,
  takeoff = takeoffDNgrps,
  custom  = customDNgrps
)

## logistic activation function
# Maps synapse count x onto [0,1] via a sigmoid passing through p_low at lower and p_high at upper.  Used to weight intermediate neuron contributions.
logisticActivation <- function(x, lower, upper, pLow = 0.01, pHigh = 0.99) {
  k     <- (qlogis(pHigh) - qlogis(pLow)) / (upper - lower)
  theta <- upper - qlogis(pHigh) / k
  1 / (1 + exp(-k * (x - theta)))
}

#fetch neuron metadata and adjacency matrix
  allNeurons <- neuprintr::neuprint_list2df(neuprintr::neuprint_fetch_custom(
    cypher  = "MATCH (a:Neuron) WHERE (a.upstream > 5 OR a.downstream > 5) AND a.status IN ['Traced','Sensory Anchor','Soma Anchor','Anchor','Primary Anchor','Cervical Anchor'] RETURN a.bodyId AS bodyid, a.status AS status, a.class AS class, a.superclass AS superclass, a.subclass AS subclass, a.group AS group, a.type AS type, a.upstream AS upstream",
    timeout = 2000
  ))
  allInfo <- mcns_body_annotations(allNeurons$bodyid)

#resolve DN input body IDs/MN output body IDs based on preferences
  inputIDs <- allInfo$bodyid[allInfo$group %in% activeDNgrps]
  inputIDs <- inputIDs[!is.na(inputIDs)]
  stopifnot(length(inputIDs) > 0)

  allMNs <- allInfo$bodyid[allInfo$superclass %in% "vnc_motor"]
  if (identical(mnSubset, "all")) {
    outputIDs <- allMNs
  } else {
    subclassFilter <- if (identical(mnSubset, "leg"))  c("fl", "ml", "hl") else
                      if (identical(mnSubset, "wing")) c("wm")              else mnSubset
    mnSubclass     <- allInfo$subclass[match(allMNs, allInfo$bodyid)]
    outputIDs      <- allMNs[mnSubclass %in% subclassFilter]
  }
  # sort by subclass, then sort by type
  sortKey   <- order(allInfo$subclass[match(outputIDs, allInfo$bodyid)],
                     allInfo$type[    match(outputIDs, allInfo$bodyid)])
  outputIDs <- outputIDs[sortKey]
  stopifnot(length(outputIDs) > 0)

  # fetch downstream partners of the DN set
  cat("Fetching downstream partners...\n")
  allConnTable  <- malecns::mcns_connection_table(inputIDs, partners = "outputs",
                                                  threshold = synThresh)
  allDownstream <- unique(allConnTable$partner[!is.na(allConnTable$partner)])

  # download one adjacency matrix covering inputs, hop-1 partners, and MN outputs that can be referenced later
  cat("Building full adjacency matrix...\n")
  allRelevant <- unique(c(inputIDs, allDownstream, outputIDs))
  fullAdjMat  <- neuprintr::neuprint_get_adjacency_matrix(bodyids   = allRelevant,
                                                          threshold = synThresh)
  fullAdjMat[is.na(fullAdjMat)] <- 0

# if filterUntypedMNs option is true, remove MNs with names formatted "MNxxDD"
if (filterUntypedMNs) {
  mnTypeForFilter <- allInfo$type[match(outputIDs, allInfo$bodyid)]
  keepOut         <- is.na(mnTypeForFilter) | !grepl("^MN[a-z]{2}[0-9]{2}$", mnTypeForFilter)
  outputIDs       <- outputIDs[keepOut]
}

#figure out labels
inputLabels <- as.character(unique(allInfo$group[allInfo$bodyid %in% inputIDs])) #switch to type labels: unique(allInfo$type[allInfo$bodyid %in% inputIDs])
inputLabels <- inputLabels[!is.na(inputLabels)]

if (identical(mnGrouping, "type")) {
  outputLabels <- allInfo$type[match(outputIDs, allInfo$bodyid)]
  validOut     <- !is.na(outputLabels)
} else {
  mnSubclassVec <- allInfo$subclass[match(outputIDs, allInfo$bodyid)]
  mnTypeVec     <- allInfo$type[    match(outputIDs, allInfo$bodyid)]
  validOut      <- !is.na(mnSubclassVec) & !is.na(mnTypeVec)
  outputLabels  <- paste(mnSubclassVec, mnTypeVec, sep = "_")
}
outputIDs       <- outputIDs[validOut]
outputLabels    <- outputLabels[validOut]
uniqueOutLabels <- unique(outputLabels)   

# upstream counts for shrec normalization
outputUpstream                    <- allNeurons$upstream[match(outputIDs, allNeurons$bodyid)]
outputUpstream[is.na(outputUpstream)] <- 0
normCounts                        <- rowsum(outputUpstream, outputLabels)

# preload shrec matrices
nIn  <- length(inputLabels)
nOut <- length(uniqueOutLabels)

matDirect <- matrix(0, nIn, nOut, dimnames = list(inputLabels, uniqueOutLabels))
matDiE    <- matrix(0, nIn, nOut, dimnames = list(inputLabels, uniqueOutLabels))
matDiI    <- matrix(0, nIn, nOut, dimnames = list(inputLabels, uniqueOutLabels))

#pre-compute constants for logistic transform...means function at top isn't necessary in this version.
#this speeds up script. 
#Can still use logistic transform function at the top for calculating influence of synaptic intermediates
la_k     <- (qlogis(0.99) - qlogis(0.01)) / (maxThresh - minThresh)
la_theta <- maxThresh - qlogis(0.99) / la_k

## ShREC calculation
for (i in seq_along(inputLabels)) {

  cat("Processing input", i, "/", nIn, ":", inputLabels[i], "\n")

  startNeurons <- allInfo$bodyid[allInfo$group %in% inputLabels[i] &
                                   allInfo$bodyid %in% inputIDs]
  startNeurons <- startNeurons[!is.na(startNeurons)]
  if (length(startNeurons) == 0) next

  # DN neurotransmitter: unknown -> skip; inhibitory -> negate direct and skip disynaptic
  dnNT <- allInfo$consensus_nt[match(startNeurons[1], as.character(allInfo$bodyid))]
  if (!dnNT %in% c("acetylcholine", "gaba", "glutamate")) next

  # monosynaptic: source->MN outputs
  monoToOutput   <- fullAdjMat[as.character(startNeurons), as.character(outputIDs), drop = FALSE]
  directSums     <- colSums(monoToOutput, na.rm = TRUE)
  matDirect[i, ] <- rowsum(directSums, outputLabels)[uniqueOutLabels, ]
  if (dnNT %in% c("gaba", "glutamate")) {
    matDirect[i, ] <- -matDirect[i, ]
    next
  }

  # hop-1 downstream partners of this DN type
  downstreamOfStart <- unique(allConnTable$partner[allConnTable$bodyid %in% startNeurons])
  downstreamOfStart <- downstreamOfStart[!is.na(downstreamOfStart)]
  if (length(downstreamOfStart) == 0) next

  # synapse counts from source to each intermediate
  monoFull            <- fullAdjMat[as.character(startNeurons),
                                    as.character(downstreamOfStart), drop = FALSE]
  inputToIntermediate <- colSums(monoFull, na.rm = TRUE)

  # exclude the source neurons themselves from the intermediate pool
  nextHopIDs          <- names(inputToIntermediate)[
    !names(inputToIntermediate) %in% as.character(startNeurons)]
  if (length(nextHopIDs) == 0) next

  inputToIntermediate <- inputToIntermediate[nextHopIDs]

  # logistic activation weight; zero out intermediates below minThresh
  activationWeights <- 1 / (1 + exp(-la_k * (inputToIntermediate - la_theta)))
  activationWeights[inputToIntermediate < minThresh] <- 0

  # NT sign: +1 excitatory, -1 inhibitory, 0 unknown
  nextHopNT  <- allInfo$consensus_nt[match(nextHopIDs, as.character(allInfo$bodyid))]
  round1Sign <- rep(0, length(nextHopIDs))
  round1Sign[nextHopNT %in% "acetylcholine"]        <-  1
  round1Sign[nextHopNT %in% c("gaba", "glutamate")] <- -1

  signedWeights <- activationWeights * round1Sign

  # drop intermediates with zero signed weight (unknown NT or below threshold)
  activeInds    <- signedWeights != 0
  nextHopIDs    <- nextHopIDs[activeInds]
  signedWeights <- signedWeights[activeInds]
  round1Sign    <- round1Sign[activeInds]
  if (length(nextHopIDs) == 0) next

  # disynaptic: intermediates -> MN outputs, weighted and signed
  diAdjMat         <- fullAdjMat[nextHopIDs, as.character(outputIDs), drop = FALSE]
  diAdjMatWeighted <- sweep(diAdjMat, 1, signedWeights, "*")

  excitatoryRows <- which(round1Sign ==  1)
  if (length(excitatoryRows) > 0) {
    eMat        <- diAdjMatWeighted[excitatoryRows, , drop = FALSE]
    matDiE[i, ] <- rowsum(colSums(eMat, na.rm = TRUE), outputLabels)[uniqueOutLabels, ]
  }

  inhibitoryRows <- which(round1Sign == -1)
  if (length(inhibitoryRows) > 0) {
    iMat        <- diAdjMatWeighted[inhibitoryRows, , drop = FALSE]
    matDiI[i, ] <- rowsum(colSums(iMat, na.rm = TRUE), outputLabels)[uniqueOutLabels, ]
  }
}

#combine and normalise
matTotal <- matDirect + matDiE + matDiI

if (normalizeByInputTotal) {
  normVec   <- as.numeric(normCounts[uniqueOutLabels, ])
  normMat   <- matrix(normVec, nrow = nIn, ncol = nOut, byrow = TRUE)
  normMat[normMat == 0] <- NA
  matDirect <- matDirect / normMat
  matDiE    <- matDiE    / normMat
  matDiI    <- matDiI    / normMat
  matTotal  <- matTotal  / normMat
}

# reorder MN columns by total EC summed across DN types
# All heatmap and bar plots share this column order.
sumPerMN        <- colSums(matTotal, na.rm = TRUE)
mnOrder         <- names(sort(sumPerMN, decreasing = FALSE))
uniqueOutLabels <- mnOrder
matDirect       <- matDirect[, mnOrder, drop = FALSE]
matDiE          <- matDiE[,    mnOrder, drop = FALSE]
matDiI          <- matDiI[,    mnOrder, drop = FALSE]
matTotal        <- matTotal[,  mnOrder, drop = FALSE]
sumPerMN        <- sumPerMN[mnOrder]

# output filename
fileStem <- paste("shrec", behavior, mnGrouping, Sys.Date(), sep = "_")

# function to make diverging blue–white–red heatmap
makeHeatmap <- function(mat, plotTitle) {
  maxAbs <- max(abs(mat), na.rm = TRUE)
  if (!is.finite(maxAbs) || maxAbs == 0) maxAbs <- 1
  dfLong        <- data.frame(
    dnType = rep(rownames(mat), times = ncol(mat)),
    mnType = rep(colnames(mat), each  = nrow(mat)),
    value  = as.vector(mat)
  )
  dfLong$dnType <- factor(dfLong$dnType, levels = rev(inputLabels))
  dfLong$mnType <- factor(dfLong$mnType, levels = uniqueOutLabels)

  ggplot(dfLong, aes(x = mnType, y = dnType, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = "#4d9de0", mid = "white", high = "#e21f26",
                         midpoint = 0, limits = c(-.025, .025), #used .025 as limits in Fig. 3, can set to maxAbs as well
                         oob = scales::squish,
                         name = "EC", na.value = "grey80") +
    labs(title = plotTitle, x = NULL, y = NULL) +
    theme_classic() +
    theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 6),
          axis.text.y  = element_text(size = 8),
          panel.border = element_rect(colour = "black", fill = NA))
}

# functino to make barplot
makeMNbarplot <- function(vec, plotTitle, fillCol = "#707070") {
  df <- data.frame(
    mnType = factor(names(vec), levels = names(vec)),
    value  = as.numeric(vec)
  )
  ggplot(df, aes(x = mnType, y = value)) +
    geom_col(fill = fillCol) +
    labs(x = NULL, y = "value", title = plotTitle) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))
}

## make the heatmaps
pHeatTotal <- makeHeatmap(matTotal, "Total effective connectivity")
pHeatE     <- makeHeatmap(matDiE+matDirect,   "Total excitatory component")
pHeatI     <- makeHeatmap(matDiI,   "Disynaptic inhibitory component")

plotW <- max(4, 0.12 * nOut + 2)
plotH <- max(3, 0.40 * nIn  + 2)
ggsave(paste0(fileStem, "_heatmap_total.pdf"), pHeatTotal, width = plotW, height = plotH)
ggsave(paste0(fileStem, "_heatmap_E.pdf"),     pHeatE,     width = plotW, height = plotH)
ggsave(paste0(fileStem, "_heatmap_I.pdf"),     pHeatI,     width = plotW, height = plotH)

# make barplots
pBarSum  <- makeMNbarplot(sumPerMN, "Total EC summed across DN types")
ggsave(paste0(fileStem, "_barplot_sum.pdf"), pBarSum,
       width = plotW, height = 4)

eCountPerMN <- colSums(matTotal > ecThresh, na.rm = TRUE)[uniqueOutLabels]
pBarEcount  <- makeMNbarplot(eCountPerMN,
               paste0("DN types with E > ", ecThresh, " per MN"),
               fillCol = "#e21f26")
ggsave(paste0(fileStem, "_barplot_Ecount.pdf"), pBarEcount,
       width = plotW, height = 4)

iCountPerMN <- colSums(matTotal < -ecThresh, na.rm = TRUE)[uniqueOutLabels]
pBarIcount  <- makeMNbarplot(iCountPerMN,
               paste0("DN types with I < -", ecThresh, " per MN"),
               fillCol = "#4d9de0")
ggsave(paste0(fileStem, "_barplot_Icount.pdf"), pBarIcount,
       width = plotW, height = 4)
