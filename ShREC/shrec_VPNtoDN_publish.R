## ShREC: effective connectivity from VPNs to landing and takeoff DN ensembles

# Calculates effective mono- and disynaptic connectivity from all unique VPN types onto landing DNs 

# Per-behavior outputs (landing and takeoff):
#   shrec_vpnToDN_{date}_{behavior}_heatmap.pdf   — VPN × DN grayscale heatmap
#   shrec_vpnToDN_{date}_{behavior}_barplot.pdf   — mean EC for each VPN across DNs, descending

# Cross-comparison outputs:
#   shrec_vpnToDN_{date}_scatter_mean.pdf         — mean EC landing vs takeoff (like Fig. 4N)
#   shrec_vpnToDN_{date}_scatter_fraction.pdf     — fraction DNs > ecThresh (like Fig. S4-3B)
#   shrec_vpnToDN_{date}_{vpnType}_lines.pdf      — per-VPN EC profile across DNs (like Fig. 4N inset/S4-3C)

## options
vpnToggle             <- "all"     # "all" VPNs or "columnar" (LC/LPC/LPLC/LLPC types only)
AchVPNonly            <- TRUE     # if TRUE, restrict VPN inputs to bodies with consensus_nt == "acetylcholine"
minThresh             <- 10        # logistic lower bound: synapse count → ~0 activation
maxThresh             <- 50        # logistic upper bound: synapse count → ~1 activation
normalizeByInputTotal <- TRUE      # divide EC values by each DN type's total upstream count
ecThresh              <- 0.004     # threshold for fraction-exceeding scatter plot

# VPN types to plot as individual line profiles across all DNs
plotTypes <- c("LLPC2", "LPLC4", "LC4", "LC9", "LPLC2", "OCG02b", "LPLC1", "LLPC3")

#load libraries
library(neuprintr)
library(malecns)
library(ggplot2)
library(gplots)

#DN presets
landingDNgrps  <- c(11513, 10425, 10280, 11223, 10065)#, 10090, 19871) #with last two commented out, this is panel 4F; with last two included it makes S4-3A. All versions of other panels in the paper require all landing IDs.
takeoffDNgrps  <- c(10106, 10117, 10228, 11137, 10957, 27254)

# canonical column orders used in heatmaps and line plots
landingDNorder <- c("DNp07", "DNp10", "DNp47", "DNg79", "DNb05", "aSP22", "DNg06")
takeoffDNorder <- c("DNp02", "DNp11", "DNp04", "DNp06", "DNp69", "DNg01_c")

# landing DN dot colors for per-VPN line plots; takeoff DNs shown in black
landingDNcolors <- c(
  DNp07 = "#6c4398", DNp10 = "#c41c7d", DNp47 = "#ef7e22",
  DNg79 = "#b9da96", DNb05 = "#f49698", aSP22 = "#349d47",
  DNg06 = "#064328"
)

## logistic activation function

# Maps synapse count x onto [0,1] via a sigmoid passing through pLow at lower and pHigh at upper.  
# current version of the script uses pre-computed constants la_k and la_theta within the loop for performance
# can return to older version of the script by calling this function on any intermediate adjacency matrix
logisticActivation <- function(x, lower, upper, pLow = 0.01, pHigh = 0.99) {
  k     <- (qlogis(pHigh) - qlogis(pLow)) / (upper - lower)
  theta <- upper - qlogis(pHigh) / k
  1 / (1 + exp(-k * (x - theta)))
}

## Fetch data

cat("Fetching neuron metadata...\n")
allNeurons <- neuprintr::neuprint_list2df(
  neuprintr::neuprint_fetch_custom(
    cypher  = "MATCH (a:Neuron) WHERE (a.upstream > 5 OR a.downstream > 5) AND a.status IN ['Traced','Sensory Anchor','Soma Anchor','Anchor','Primary Anchor','Cervical Anchor'] RETURN a.bodyId AS bodyid, a.status AS status, a.class AS class, a.superclass AS superclass, a.subclass AS subclass, a.group AS group,a.type AS type, a.upstream AS upstream",
    timeout = 2000
  )
)
allInfo <- mcns_body_annotations(allNeurons$bodyid)

# landing DN target neurons
landingEndNeurons <- allInfo$bodyid[allInfo$group %in% landingDNgrps]
landingEndNeurons <- landingEndNeurons[!is.na(landingEndNeurons)]
landingTypeVec    <- allInfo$type[match(landingEndNeurons, allInfo$bodyid)]
landingTypeVec[landingTypeVec %in% "DNg01_unclear"] <- "DNg01_c"
validL                 <- !is.na(landingTypeVec)
landingEndNeurons      <- landingEndNeurons[validL]
landingTypeVec         <- landingTypeVec[validL]
landingEndInputCounts  <- allNeurons$upstream[match(landingEndNeurons, allNeurons$bodyid)]
landingDNtypes         <- sort(unique(landingTypeVec))

# takeoff DN target neurons
takeoffEndNeurons <- allInfo$bodyid[allInfo$group %in% takeoffDNgrps]
takeoffEndNeurons <- takeoffEndNeurons[!is.na(takeoffEndNeurons)]
takeoffTypeVec    <- allInfo$type[match(takeoffEndNeurons, allInfo$bodyid)]
takeoffTypeVec[takeoffTypeVec %in% "DNg01_unclear"] <- "DNg01_c"
validT                 <- !is.na(takeoffTypeVec)
takeoffEndNeurons      <- takeoffEndNeurons[validT]
takeoffTypeVec         <- takeoffTypeVec[validT]
takeoffEndInputCounts  <- allNeurons$upstream[match(takeoffEndNeurons, allNeurons$bodyid)]
takeoffDNtypes         <- sort(unique(takeoffTypeVec))

#VPN type list
if (grepl("columnar", vpnToggle)) {
  vpnBodyIds <- allInfo$bodyid[grepl("LC\\d", allInfo$type) | grepl("LPLC\\d", allInfo$type) | grepl("LLPC\\d", allInfo$type)| grepl("LPC\\d", allInfo$type)]
} else {
  vpnBodyIds <- allInfo$bodyid[allInfo$superclass %in% "visual_projection"]
}

# optional NT filter: restrict to cholinergic VPN bodies only
if (AchVPNonly) {
  vpnNT      <- allInfo$consensus_nt[match(vpnBodyIds, allInfo$bodyid)]
  vpnBodyIds <- vpnBodyIds[!is.na(vpnNT) & vpnNT == "acetylcholine"]
  cat("AchVPNonly filter: retained", length(vpnBodyIds), "cholinergic VPN bodies\n")
}

allLCsUnique <- unique(allInfo$type[allInfo$bodyid %in% vpnBodyIds])
allLCsUnique <- allLCsUnique[!is.na(allLCsUnique) & !grepl("unclear", allLCsUnique)]

# pre-loop downstream fetch, intersect with vpnBodyIds so non-Ach members of mixed-NT types aren't pulled in
allStartNeurons <- intersect(allInfo$bodyid[allInfo$type %in% allLCsUnique], vpnBodyIds)
allStartNeurons <- allStartNeurons[!is.na(allStartNeurons)]
cat("Fetching downstream partners for all VPN neurons...\n")
allConnTable <- malecns::mcns_connection_table(allStartNeurons, partners = "outputs",
                                               threshold = 1)

## loop calculating ShREC

nLC           <- length(allLCsUnique)
nLandingDN    <- length(landingDNtypes)
nTakeoffDN    <- length(takeoffDNtypes)
allEndNeurons <- unique(c(as.character(landingEndNeurons),
                          as.character(takeoffEndNeurons)))

# pre-compute logistic slope and midpoint to avoid repeated qlogis calls
la_k     <- (qlogis(0.99) - qlogis(0.01)) / (maxThresh - minThresh)
la_theta <- maxThresh - qlogis(0.99) / la_k

# result matrices: rows = VPN types, columns = DN types
landingDirect        <- matrix(0, nLC, nLandingDN, dimnames = list(allLCsUnique, landingDNtypes))
landingNextHopE      <- matrix(0, nLC, nLandingDN, dimnames = list(allLCsUnique, landingDNtypes))
landingNextHopI      <- matrix(0, nLC, nLandingDN, dimnames = list(allLCsUnique, landingDNtypes))
landingNextHopSummed <- matrix(0, nLC, nLandingDN, dimnames = list(allLCsUnique, landingDNtypes))
takeoffDirect        <- matrix(0, nLC, nTakeoffDN, dimnames = list(allLCsUnique, takeoffDNtypes))
takeoffNextHopE      <- matrix(0, nLC, nTakeoffDN, dimnames = list(allLCsUnique, takeoffDNtypes))
takeoffNextHopI      <- matrix(0, nLC, nTakeoffDN, dimnames = list(allLCsUnique, takeoffDNtypes))
takeoffNextHopSummed <- matrix(0, nLC, nTakeoffDN, dimnames = list(allLCsUnique, takeoffDNtypes))

for (l in seq_along(allLCsUnique)) {
  
  cat("Processing VPN type", l, "/", nLC, ":", allLCsUnique[l], "\n")
  
  startNeurons <- intersect(allInfo$bodyid[allInfo$type %in% allLCsUnique[l]], vpnBodyIds)
  startNeurons <- startNeurons[!is.na(startNeurons)]
  if (length(startNeurons) == 0) next
  
  downstreamOfStart <- unique(allConnTable$partner[allConnTable$bodyid %in% startNeurons])
  downstreamOfStart <- downstreamOfStart[!is.na(downstreamOfStart)]
  if (length(downstreamOfStart) == 0) next
  
  # hop 1: VPN neurons -> DNs
  loopTargets <- unique(c(as.character(downstreamOfStart), allEndNeurons))
  monoAll     <- neuprint_get_adjacency_matrix(inputids  = startNeurons,
                                               outputids = loopTargets,
                                               threshold = 1)
  monoAll[is.na(monoAll)] <- 0
  
  # guarantee column coverage for end neurons (neuprint omits columns with no connections)
  missingEnd <- setdiff(allEndNeurons, colnames(monoAll))
  if (length(missingEnd) > 0) {
    monoAll <- cbind(monoAll,
                     matrix(0, nrow = nrow(monoAll), ncol = length(missingEnd),
                            dimnames = list(rownames(monoAll), missingEnd)))
  }
  
  monoToLanding <- monoAll[, as.character(landingEndNeurons), drop = FALSE]
  monoToTakeoff <- monoAll[, as.character(takeoffEndNeurons), drop = FALSE]
  monoFull      <- monoAll[, as.character(downstreamOfStart), drop = FALSE]
  
  # monosynaptic contributions, summed and aggregated by DN type
  landingDirect[l, ] <- rowsum(colSums(monoToLanding), landingTypeVec)[landingDNtypes, ]
  takeoffDirect[l, ] <- rowsum(colSums(monoToTakeoff), takeoffTypeVec)[takeoffDNtypes, ]
  
  # activation weights for synaptic intermediates
  inputToIntermediate <- colSums(monoFull)
  nextHopIDs <- names(inputToIntermediate)[
    !names(inputToIntermediate) %in% as.character(startNeurons)
  ]
  if (length(nextHopIDs) == 0) next
  inputToIntermediate <- inputToIntermediate[nextHopIDs]
  
  scaleFactor <- 1 / (1 + exp(-la_k * (inputToIntermediate - la_theta)))
  scaleFactor[inputToIntermediate < minThresh] <- 0
  
  # NT sign: +1 excitatory, -1 inhibitory, 0 unknown/below threshold
  nextHopNT  <- allInfo$consensus_nt[match(nextHopIDs, as.character(allInfo$bodyid))]
  round1Sign <- rep(0, length(nextHopIDs))
  round1Sign[nextHopNT %in% "acetylcholine"]        <-  1
  round1Sign[nextHopNT %in% c("gaba", "glutamate")] <- -1
  
  signedWeights <- scaleFactor * round1Sign
  activeInds    <- signedWeights != 0
  nextHopIDs    <- nextHopIDs[activeInds]
  signedWeights <- signedWeights[activeInds]
  round1Sign    <- round1Sign[activeInds]
  if (length(nextHopIDs) == 0) next
  
  # hop 2: intermediates -> DNs
  diAdjMat <- neuprint_get_adjacency_matrix(inputids  = nextHopIDs,
                                            outputids = unique(allEndNeurons),
                                            threshold = 1)
  diAdjMat[is.na(diAdjMat)] <- 0
  
  missingDi <- setdiff(allEndNeurons, colnames(diAdjMat))
  if (length(missingDi) > 0) {
    diAdjMat <- cbind(diAdjMat,
                      matrix(0, nrow = nrow(diAdjMat), ncol = length(missingDi),
                             dimnames = list(rownames(diAdjMat), missingDi)))
  }
  
  diWeighted  <- sweep(diAdjMat, 1, signedWeights, "*")
  diToLanding <- diWeighted[, as.character(landingEndNeurons), drop = FALSE]
  diToTakeoff <- diWeighted[, as.character(takeoffEndNeurons), drop = FALSE]
  
  # signed disynaptic sums for each behavior
  landingNextHopSummed[l, ] <- rowsum(colSums(diToLanding, na.rm = TRUE),
                                      landingTypeVec)[landingDNtypes, ]
  takeoffNextHopSummed[l, ] <- rowsum(colSums(diToTakeoff, na.rm = TRUE),
                                      takeoffTypeVec)[takeoffDNtypes, ]
  
  eRows <- which(round1Sign ==  1)
  iRows <- which(round1Sign == -1)
  
  if (length(eRows) > 0) {
    landingNextHopE[l, ] <- rowsum(colSums(diToLanding[eRows, , drop = FALSE], na.rm = TRUE),
                                   landingTypeVec)[landingDNtypes, ]
    takeoffNextHopE[l, ] <- rowsum(colSums(diToTakeoff[eRows, , drop = FALSE], na.rm = TRUE),
                                   takeoffTypeVec)[takeoffDNtypes, ]
  }
  if (length(iRows) > 0) {
    landingNextHopI[l, ] <- rowsum(colSums(diToLanding[iRows, , drop = FALSE], na.rm = TRUE),
                                   landingTypeVec)[landingDNtypes, ]
    takeoffNextHopI[l, ] <- rowsum(colSums(diToTakeoff[iRows, , drop = FALSE], na.rm = TRUE),
                                   takeoffTypeVec)[takeoffDNtypes, ]
  }
}

## compute totals

landingTotal <- landingDirect + landingNextHopSummed
takeoffTotal <- takeoffDirect + takeoffNextHopSummed

# intersect preserves landingDNorder sequence while dropping any type not present in the result (e.g. if a group ID maps to no typed neurons)
landingOrder <- intersect(landingDNorder, colnames(landingTotal))
takeoffOrder <- intersect(takeoffDNorder, colnames(takeoffTotal))

landingDirect        <- landingDirect[, landingOrder, drop = FALSE]
landingNextHopSummed <- landingNextHopSummed[, landingOrder, drop = FALSE]
landingNextHopE      <- landingNextHopE[, landingOrder, drop = FALSE]
landingNextHopI      <- landingNextHopI[, landingOrder, drop = FALSE]
landingTotal         <- landingTotal[, landingOrder, drop = FALSE]

takeoffDirect        <- takeoffDirect[, takeoffOrder, drop = FALSE]
takeoffNextHopSummed <- takeoffNextHopSummed[, takeoffOrder, drop = FALSE]
takeoffNextHopE      <- takeoffNextHopE[, takeoffOrder, drop = FALSE]
takeoffNextHopI      <- takeoffNextHopI[, takeoffOrder, drop = FALSE]
takeoffTotal         <- takeoffTotal[, takeoffOrder, drop = FALSE]

# Normalize data

if (normalizeByInputTotal) {
  
  # rowsum sums upstream counts by DN type; [landingOrder,] reorders to canonical sequence; matrix() repeats that row nLC times to form the divisor matrix
  normLandingVec <- as.numeric(rowsum(landingEndInputCounts,
                                      landingTypeVec)[landingOrder, ])
  normLanding    <- matrix(normLandingVec, nrow = nLC, ncol = length(landingOrder),
                           byrow = TRUE)
  normLanding[normLanding == 0] <- NA
  
  landingDirect        <- landingDirect        / normLanding
  landingNextHopSummed <- landingNextHopSummed / normLanding
  landingNextHopE      <- landingNextHopE      / normLanding
  landingNextHopI      <- landingNextHopI      / normLanding
  landingTotal         <- landingTotal         / normLanding
  
  normTakeoffVec <- as.numeric(rowsum(takeoffEndInputCounts,
                                      takeoffTypeVec)[takeoffOrder, ])
  normTakeoff    <- matrix(normTakeoffVec, nrow = nLC, ncol = length(takeoffOrder),
                           byrow = TRUE)
  normTakeoff[normTakeoff == 0] <- NA
  
  takeoffDirect        <- takeoffDirect        / normTakeoff
  takeoffNextHopSummed <- takeoffNextHopSummed / normTakeoff
  takeoffNextHopE      <- takeoffNextHopE      / normTakeoff
  takeoffNextHopI      <- takeoffNextHopI      / normTakeoff
  takeoffTotal         <- takeoffTotal         / normTakeoff
}

## make plots
# Rows ordered by descending mean EC; all VPN types shown.

fileStem <- paste0("shrec_vpnToDN_", Sys.Date())

makeBehaviorPlots <- function(totalMat, behaviorName) {
  
  # order rows by descending mean EC
  meanEC   <- rowMeans(totalMat, na.rm = TRUE)
  rowOrder <- order(meanEC, decreasing = TRUE)
  plotMat  <- totalMat[rowOrder, , drop = FALSE]
  vpnOrder <- rownames(plotMat)
  
  maxVal <- max(plotMat, na.rm = TRUE)
  if (!is.finite(maxVal) || maxVal == 0) maxVal <- 1
  legBreaks <- seq(0, maxVal, length.out = 101)
  
  # grayscale heatmap: white = low EC, black = high EC
  plotH <- max(4, 0.12 * length(vpnOrder) + 2)
  plotW <- max(3, 0.5  * ncol(plotMat) + 2)
  
  pdf(paste0(fileStem, "_", behaviorName, "_heatmap.pdf"),
      height = plotH, width = plotW)
  heatmap.2(plotMat,
            trace      = "none",
            Rowv       = NA,
            Colv       = NA,
            dendrogram = "none",
            col        = rev(gray(seq(0, 0.99, 0.01))),
            breaks     = legBreaks,
            margins    = c(8, 8),
            main       = paste0("VPN \u2192 ", behaviorName, " DN  (ShREC)"))
  dev.off()
  
  # horizontal barplot: mean EC per VPN in the same descending order
  dfBar <- data.frame(
    vpnType = factor(vpnOrder, levels = rev(vpnOrder)),
    meanEC  = rowMeans(plotMat, na.rm = TRUE)
  )
  pBar <- ggplot(dfBar, aes(x = meanEC, y = vpnType)) +
    geom_col(fill = "#707070") +
    labs(x = "Mean effective connectivity", y = NULL,
         title = paste0("Mean VPN \u2192 ", behaviorName, " DN EC")) +
    theme_classic() +
    theme(axis.text.y = element_text(size = 5))
  ggsave(paste0(fileStem, "_", behaviorName, "_barplot.pdf"), pBar,
         width = 5, height = plotH)
}

makeBehaviorPlots(landingTotal, "landing")
makeBehaviorPlots(takeoffTotal, "takeoff")

## Cross-comparison plots
#scatter: Each point is one VPN type; x = mean EC onto landing DNs, y = onto takeoff DNs.

landingMean <- setNames(rowMeans(landingTotal, na.rm = TRUE), allLCsUnique)
takeoffMean <- setNames(rowMeans(takeoffTotal, na.rm = TRUE), allLCsUnique)

dfMean <- na.omit(data.frame(
  landing = landingMean,
  takeoff = takeoffMean[names(landingMean)]
))
pMean <- ggplot(dfMean, aes(x = landing, y = takeoff)) +
  geom_point(shape = 19, size = 1, colour = "#707070") +
  labs(x = "Mean EC onto landing DNs",
       y = "Mean EC onto takeoff DNs") +
  theme_classic()
ggsave(paste0(fileStem, "_scatter_mean.pdf"), pMean, width = 5, height = 5)

# thresholded scatter: # x = fraction of landing DN types with EC > ecThresh for that VPN;
# y = same fraction for takeoff DNs.  Matches fractionupstream_Landing_v_takeoff.pdf.

landingFrac <- setNames(
  rowSums(landingTotal >= ecThresh, na.rm = TRUE) / ncol(landingTotal),
  allLCsUnique
)
takeoffFrac <- setNames(
  rowSums(takeoffTotal >= ecThresh, na.rm = TRUE) / ncol(takeoffTotal),
  allLCsUnique
)

dfFrac <- na.omit(data.frame(
  landing = landingFrac,
  takeoff = takeoffFrac[names(landingFrac)]
))
pFrac <- ggplot(dfFrac, aes(x = landing, y = takeoff)) +
  geom_point(shape = 19, size = 0.75, colour = "#707070",
             position = position_jitter(width = 0.01, height = 0.01)) +
  xlim(-0.01, 1.05) + ylim(-0.01, 1.05) +
  labs(x = paste0("Fraction of landing DNs > ", ecThresh),
       y = paste0("Fraction of takeoff DNs > ", ecThresh)) +
  theme_classic()
ggsave(paste0(fileStem, "_scatter_fraction.pdf"), pFrac, width = 5, height = 5)

## individual examples
#One PDF per VPN type listed in plotTypes.
#x-axis: landing DNs (colored) then takeoff DNs (black), connected by a line.
#Matches *landing v takeoff_singleVPN.pdf references.

dotColorVec <- c(
  setNames(rep("#000000", length(takeoffOrder)), takeoffOrder),
  landingDNcolors[landingOrder]
)
dotColorVec[is.na(dotColorVec)] <- "#000000"

for (vpnType in plotTypes) {
  
  if (!vpnType %in% rownames(landingTotal)) {
    cat("Skipping line plot for", vpnType, "— not found in result matrices\n")
    next
  }
  
  landingVals <- landingTotal[vpnType, landingOrder]
  takeoffVals <- takeoffTotal[vpnType, takeoffOrder]
  allVals     <- c(landingVals, takeoffVals)
  dnLabels    <- names(allVals)
  
  dfLine <- data.frame(
    x      = seq_along(allVals),
    value  = as.numeric(allVals),
    dnType = factor(dnLabels, levels = dnLabels),
    color  = dotColorVec[dnLabels]
  )
  dfLine$color[is.na(dfLine$color)] <- "#000000"
  
  pLine <- ggplot(dfLine, aes(x = x, y = value)) +
    geom_line(colour = "black") +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.3) +
    geom_point(aes(colour = I(color)), shape = 19, size = 2) +
    scale_x_continuous(breaks = seq_along(allVals), labels = dnLabels) +
    labs(title = vpnType, x = NULL, y = "Effective connectivity") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
  
  ggsave(paste0(fileStem, "_", vpnType, "_lines.pdf"), pLine, width = 8, height = 3)
}
