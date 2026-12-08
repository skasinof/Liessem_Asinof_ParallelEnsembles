## VPN and ROI inputs to descending neurons
# Produces two stacked barplots per DN type (normalized to total input budget):
#   1. roiInputs — fraction of total input from each specified brain ROI
#   2. vpnInputs — fraction from columnar VPNs (LC/LPLC), non-columnar VPNs,
#                  and neurons that are downstream of any visual_projection neuron

## options
dnBodyIds     <- c()              # body IDs to include (numeric; may be empty)
includePreset <- "landing_dn"     # append a preset: "landing_dn"/"takeoff_dn"/""
                                  # (set to "" for free-form dnBodyIds only)
#ROIs for roiInputs plot
targetROIs    <- c("PLP(R)", "PVLP(R)",
  "AMMC(R)","SAD","WED(R)","AL(R)","GNG","ICL(R)","IB","SCL(R)",
  "SPS(R)","GOR(R)","EPA(R)","VES(R)","SMP(R)","SIP(R)")

synThresh     <- 1                # min synapses for DN input connections
vpnSynThresh  <- 5                # min synapses from VPN to qualify as VPN-downstream
roiDenom      <- "targetROIs"     # ROI-plot normalization denominator:
                                  #"all"=all primary .upstream columns
                                  #"targetROIs"=only targetROIs (+ bilateral mirrors)
#total upstream synapses would be a severe undercount since many synapses are not associated with an ROI.
#"all" uses ROI-assigned synapses as a more realistic denominator.

#Figure 4B in paper uses targetROIs listed above, landing_dn preset, synThresh=1, vpnSynThresh=5, and roiDenom="targetROIs"

stopifnot(roiDenom %in% c("all", "targetROIs"))

# ── predefined presets ────────────────────────────────────────────────────────
presetDefs <- list(
  landing_dn = list(groups = c(11513, 10425, 10280, 11223, 10090, 10065, 19871)),
  takeoff_dn = list(groups = c(10106, 10117, 10228, 11137, 10957, 27254))
)

# ── libraries ─────────────────────────────────────────────────────────────────
library(neuprintr)
library(malecns)
library(ggplot2)
library(dplyr)
library(tidyr)

if (str_length(includePreset[1])>0){
  usePreset=1
}

  allNeurons <- neuprintr::neuprint_list2df(neuprintr::neuprint_fetch_custom(
    cypher  = "MATCH (a:Neuron) WHERE (a.upstream > 5 OR a.downstream > 5) AND a.status IN ['Traced','Sensory Anchor','Soma Anchor','Anchor','Primary Anchor','Cervical Anchor'] RETURN a.bodyId AS bodyid, a.status AS status, a.class AS class, a.superclass AS superclass, a.subclass AS subclass, a.group AS group, a.type AS type, a.upstream AS upstream",
    timeout = 2000
  ))
  allInfo <- mcns_body_annotations(allNeurons$bodyid)

  # expand preset body IDs and merge with any user-specified IDs
  if (usePreset) {
    presetBodyIds <- allInfo$bodyid[allInfo$group %in% presetDefs[[includePreset]]$groups]
    dnBodyIds     <- unique(c(dnBodyIds, presetBodyIds[!is.na(presetBodyIds)]))
  }
  stopifnot(length(dnBodyIds) > 0)

  # batch fetch all upstream inputs to DN set
  cat("Fetching DN input connections...\n")
  dnInputs <- malecns::mcns_connection_table(dnBodyIds, partners = "inputs",
                                             threshold = synThresh)

  # batch fetch all outputs from visual_projection neurons (for downstream classification)
  cat("Fetching VPN output connections...\n")
  allVPNids  <- allInfo$bodyid[allInfo$superclass %in% "visual_projection"]
  vpnOutputs <- malecns::mcns_connection_table(allVPNids, partners = "outputs",
                                               threshold = vpnSynThresh)

  # fetch ROI synapse counts for all DN body IDs
  cat("Fetching ROI info...\n")
  roiInfo <- neuprintr::neuprint_get_roiInfo(dnBodyIds)

stopifnot(length(dnBodyIds) > 0)

#DN type labels and per-type total upstream counts
dnType    <- allInfo$type[match(as.character(dnBodyIds), as.character(allInfo$bodyid))]
validDN   <- !is.na(dnType)
dnBodyIds <- dnBodyIds[validDN]
dnType    <- dnType[validDN]

#compute total upstream inputs, another possible normalization value (under counts)
dnUpstream <- allNeurons$upstream[match(as.character(dnBodyIds), as.character(allNeurons$bodyid))]
dnUpstream[is.na(dnUpstream)] <- 0
totalUpstreamByType <- tapply(dnUpstream, dnType, sum)

#DN type order
if (usePreset) {
  presetGroups <- presetDefs[[includePreset]]$groups
  grpOfDN      <- allInfo$group[match(as.character(dnBodyIds), as.character(allInfo$bodyid))]
  dnTypeOrder  <- unique(dnType[order(match(grpOfDN, presetGroups))])
} else {
  dnTypeOrder <- unique(dnType)
}

# primary (non-super) ROIs — used both to filter the denominator (so super-regions
# don't double-count their children) and to restrict mirror lookups below
primaryROIs <- neuprintr::neuprint_ROIs(superLevel = FALSE)

# bilateral pooling: collapse each targetROI with its (R)/(L) mirror into a single
# column labeled by the base ROI name, so DN groups with members on both sides
# contribute equally. Midline ROIs (no (R)/(L) suffix) stay as-is.
baseROI     <- function(roi) sub("\\([RL]\\)$", "", roi)
targetBases <- unique(vapply(targetROIs, baseROI, character(1)))
poolCols    <- lapply(targetBases, function(base) {
  candidates <- intersect(paste0(base, c("", "(R)", "(L)")), primaryROIs)
  intersect(paste0(candidates, ".upstream"), colnames(roiInfo))
})
names(poolCols) <- targetBases
poolCols  <- poolCols[lengths(poolCols) > 0]
foundROIs <- names(poolCols)
if (length(foundROIs) == 0) stop("None of targetROIs found in roiInfo; check targetROIs spelling.")

# if ROIDenom is "all" denominator uses every primary .upstream column (both hemispheres)
allUpstreamCols <- intersect(paste0(primaryROIs, ".upstream"), colnames(roiInfo))

roiRowIdx <- match(as.character(dnBodyIds), as.character(roiInfo$bodyid))

# numerator: per-DN matrix of pooled (R)+(L) synapse counts per base ROI
roiMat <- do.call(cbind, lapply(poolCols, function(cols) {
  m <- as.matrix(roiInfo[roiRowIdx, cols, drop = FALSE])
  m[is.na(m)] <- 0
  rowSums(m)
}))
rownames(roiMat) <- as.character(dnBodyIds)
colnames(roiMat) <- foundROIs

# denominator: sum across every primary .upstream column per DN body, then by type
roiAllMat <- as.matrix(roiInfo[roiRowIdx, allUpstreamCols, drop = FALSE])
roiAllMat[is.na(roiAllMat)] <- 0
totalRoiUpstreamByType <- tapply(rowSums(roiAllMat), dnType, sum)

# sum targetROI synapse counts by DN type, then normalize by chosen denominator
roiByType   <- rowsum(roiMat, dnType)
denomByType <- switch(roiDenom,
  all        = as.numeric(totalRoiUpstreamByType[rownames(roiByType)]),
  targetROIs = rowSums(roiByType)
)
roiNorm <- sweep(roiByType, 1, denomByType, "/")

dfROI         <- as.data.frame(roiNorm)
dfROI$dnType  <- rownames(dfROI)
dfROILong     <- pivot_longer(dfROI, cols = all_of(foundROIs),
                               names_to = "roi", values_to = "fraction")
dfROILong$dnType <- factor(dfROILong$dnType, levels = dnTypeOrder)
dfROILong$roi    <- factor(dfROILong$roi,    levels = foundROIs)

# helper function to make stacked fraction barplot and save it to PDF
fractionBarplot <- function(dfLong, xVar, fillVar, palette, legendName, outFile) {
  p <- ggplot(dfLong, aes(x = .data[[xVar]], y = fraction, fill = .data[[fillVar]])) +
    geom_bar(stat = "identity", width = 0.8) +
    scale_fill_manual(values = palette, name = legendName) +
    labs(y = "Fraction of total input", x = NULL) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(outFile, p, width = 5, height = 4)
}

roiPalette        <-  c("#014636","#016c59",
                                    "#3690c0","#67a9cf","#a6bddb",
                                    "#fe9929",
                                    "#800026",
                                    "#fccde5","#fa95b5","#c51b8a",
                                    "#fc9272","#ef3b2c","#cb181d","#a50f15",
                                    "#9e98c8","#54278f")

names(roiPalette) <- foundROIs

fractionBarplot(dfROILong, "dnType", "roi", roiPalette, "ROI",
                paste0("vpn_dn_roiInputs_", Sys.Date(), ".pdf"))

# classify VPN-downstream body IDs
vpnDownstreamIDs <- as.character(unique(vpnOutputs$partner[!is.na(vpnOutputs$partner)]))

## VPN category plot

# look up superclass and type for each upstream partner (single index reused for both)
partnerIdx        <- match(as.character(dnInputs$partner), as.character(allInfo$bodyid))
partnerSuperclass <- allInfo$superclass[partnerIdx]
partnerType       <- allInfo$type[partnerIdx]

isVPN         <- !is.na(partnerSuperclass) & partnerSuperclass == "visual_projection"
isColumnar    <- isVPN & !is.na(partnerType) & grepl("LC|LPLC|LLPC", partnerType)
isNonColumnar <- isVPN & !isColumnar
isVPNdown     <- !isColumnar & !isNonColumnar &
                 as.character(dnInputs$partner) %in% vpnDownstreamIDs

dnInputs$vpnCategory <- NA_character_
dnInputs$vpnCategory[isColumnar]    <- "Columnar VPN"
dnInputs$vpnCategory[isNonColumnar] <- "Non-columnar VPN"
dnInputs$vpnCategory[isVPNdown]     <- "VPN-downstream"

# keep only VPN-related rows and add DN type
dnInputsVPN          <- dnInputs[!is.na(dnInputs$vpnCategory), ]
dnInputsVPN$dnType   <- allInfo$type[match(as.character(dnInputsVPN$bodyid),
                                            as.character(allInfo$bodyid))]
dnInputsVPN          <- dnInputsVPN[!is.na(dnInputsVPN$dnType), ]

# aggregate weight by DN type × VPN category, then normalize by total upstream synapses
vpnAgg <- dnInputsVPN %>%
  group_by(dnType, vpnCategory) %>%
  summarise(totalWeight = sum(weight, na.rm = TRUE), .groups = "drop")

vpnAgg$fraction   <- vpnAgg$totalWeight /
  as.numeric(totalUpstreamByType[vpnAgg$dnType])
vpnAgg$dnType     <- factor(vpnAgg$dnType,      levels = dnTypeOrder)
vpnAgg$vpnCategory <- factor(vpnAgg$vpnCategory,
                              levels = c("Columnar VPN", "Non-columnar VPN", "VPN-downstream"))

vpnColors <- c("Columnar VPN"     = "#1d665c",
               "Non-columnar VPN" = "#52a79c",
               "VPN-downstream"   = "#aad9d3")

fractionBarplot(vpnAgg, "dnType", "vpnCategory", vpnColors, NULL,
                paste0("vpn_dn_vpnInputs_", Sys.Date(), ".pdf"))
