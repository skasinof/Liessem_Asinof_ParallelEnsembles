## Plot neuron meshes — 2D projections (ggplot) or 3D renders (rgl/X11)
# Produces panels such as Fig. 1C

#Input: a list of body IDs. Plots one panel per body (or per group if groupExpand = TRUE) plus a merged panel showing all neurons together.
#can also specify a neuronSet to pre-populate the inputIDs field. inputIDs are NOT additive to neuronSet; need to select "custom" for neuronSet to use inputIds. Otherwise 
#will be overwritten.

#3D plots use rgl, which might have additional system requirements. For example: this might not function on newer macOS systems due to broken opengl support in xquartz

## Options
inputIds     <-c(18714, 15550, 24133)   #17522,  10274, 17757    #,     # body IDs to plot
neuronSet    <- "custom"
# "landing_dn","takeoff_dn","landing_assembly","takeoff_assembly","custom"
groupExpand  <- FALSE         # TRUE = expand each body to all neurons sharing its group
renderMode   <- "2d"          # "2d" or "3d" #ggplot or rgl, respectively
viewPlane    <- "ventral"     # "front","ventral","lateral","dorsal" #perspective of viewer to rendering
customColors <- c("#cf5629", "#AC41F2", "#7e1416")  #"#c63073",  "#4C2CBF", "#f05132"  #      # provide hex colors, positionally matched to inputIds (custom mode only)

## predefined neuron sets (group IDs/colors). These will be autoexpanded into all bodyids that share the group.
landing_dnNeurons <- c(11513, 10425, 10280, 11223, 10090, 10065, 19871)
landing_dnColors  <- setNames(
  c("#6a3d9a","#c51b7d","#ff7f00","#b2df8a","#33a02c","#fb9a99","#004529"),
  landing_dnNeurons
)

takeoff_dnNeurons <- c(10106, 10117, 10228, 11137, 10957, 27254)
takeoff_dnColors  <- setNames(
  c("#82c780", "#bf5d28", "#3a6cb0", "#fcc086", "#ed1380", "#bfafd4"),
  takeoff_dnNeurons
)

landing_assemblyNeurons <- c(800073, 800383, 800898, 802944, 802751)
landing_assemblyColors  <- setNames(
  c("#e32527", "#b2202c", "#4492c3", "#93c4dd", "#1d3460"),
  landing_assemblyNeurons
)

takeoff_assemblyNeurons <- c(17522, 18714, 15550, 24133, 10274, 17757)
takeoff_assemblyColors  <- setNames(
  c("#c63073", "#cf5629", "#AC41F2", "#7e1416", "#4C2CBF", "#f05132"),
  takeoff_assemblyNeurons
)

## Libraries to load
library(neuprintr)
library(nat)
library(malecns)
library(nat.ggplot)
library(ggplot2)
library(patchwork)
library(rgl)

#fetch data
  allNeurons <- neuprintr::neuprint_list2df(neuprintr::neuprint_fetch_custom(
    cypher  = "MATCH (a:Neuron) WHERE (a.upstream > 5 OR a.downstream > 5) AND a.status IN ['Traced','Sensory Anchor','Soma Anchor','Anchor','Primary Anchor','Cervical Anchor'] RETURN a.bodyId AS bodyid, a.status AS status, a.class AS class, a.superclass AS superclass, a.subclass AS subclass, a.group AS group, a.type AS type",
    timeout = 2000
  ))

# expand preset groups into all bodyIDs that share the group
if (neuronSet != "custom") {
  presetGroups <- switch(neuronSet,
    landing_dn       = landing_dnNeurons,
    takeoff_dn       = takeoff_dnNeurons,
    landing_assembly = landing_assemblyNeurons,
    takeoff_assembly = takeoff_assemblyNeurons
  )
  inputIds <- allNeurons$bodyid[allNeurons$group %in% presetGroups]
  if (length(inputIds) == 0) {
    stop("No body IDs matched preset '", neuronSet, "' — check that preset group IDs exist in allNeurons.")
  }
}

# pick the active presets
presetColors <- switch(neuronSet,
  landing_dn       = landing_dnColors,
  takeoff_dn       = takeoff_dnColors,
  landing_assembly = landing_assemblyColors,
  takeoff_assembly = takeoff_assemblyColors,
  custom           = NULL
)

## assign colors
inputGroups <- allNeurons$group[match(inputIds, allNeurons$bodyid)]

if (neuronSet == "custom") {
  resolvedColors <- setNames(customColors, as.character(inputIds))
} else {
  resolvedColors <- setNames(
    presetColors[as.character(inputGroups)],
    as.character(inputIds)
  )
  # warn and substitute gray for any body IDs not found in the preset
  if (any(is.na(resolvedColors))) {
    warning("Some inputIds did not map to a known group in the '", neuronSet, "' preset; check inputIds.")
    resolvedColors[is.na(resolvedColors)] <- "#999999"
  }
}

## build neuron lists
# groupExpand = FALSE -> panel contains one bodyid matching the inputId
# groupExpand = TRUE ->  panel contains all bodyids matching the group ID 
if (!groupExpand) {
  panelIds    <- as.list(as.character(inputIds))
  panelColors <- as.character(resolvedColors)
  panelLabels <- allNeurons$type[match(inputIds, allNeurons$bodyid)]
  panelLabels[is.na(panelLabels)] <- "unknown"
} else {
  uniqueGroups <- unique(inputGroups[!is.na(inputGroups)])
  panelIds     <- lapply(uniqueGroups, function(grp) {
    as.character(allNeurons$bodyid[allNeurons$group %in% grp])
  })
  if (neuronSet == "custom") {
    # map each inputId's group to its assigned custom color
    groupColorMap <- setNames(customColors, as.character(inputGroups))
    panelColors   <- as.character(groupColorMap[as.character(uniqueGroups)])
  } else {
    panelColors  <- as.character(presetColors[as.character(uniqueGroups)])
  }
  panelColors[is.na(panelColors)] <- "#999999"
  # label each group panel by the type name of its first member
  panelLabels  <- allNeurons$type[match(sapply(panelIds, `[[`, 1), allNeurons$bodyid)]
  panelLabels[is.na(panelLabels)] <- "unknown"
}

stopifnot(all(lengths(panelIds) > 0))

## load meshes
nList          <- unique(unlist(panelIds))
selectedMeshes <- read_mcns_meshes(nList)
cnsMesh        <- malecns.surf
vncMesh        <- malecnsvnc.surf

## define view matrices
ventralMat   <- rbind(c( 1, 0, 0, 0), c(0,  0,-1, 0), c(0, 1,  0, 0), c(0, 0, 0, 1))
# frontViewMat <- rbind(c( 1, 0, 0, 0), c(0, -1, 0, 0), c(0, 0, -1, 0), c(0, 0, 0, 1))
frontViewMat <- rbind(c( 1, 0, 0, 0), c(0, -.9659, -.2588, 0), c(0, .2588, -.9659, 0), c(0, 0, 0, 1)) # preferred front view

lateralMat   <- rbind(c( 0, 0, 1, 0), c(0,  1, 0, 0), c(-1, 0, 0, 0), c(0, 0, 0, 1))
dorsalMat    <- rbind(c( 1, 0, 0, 0), c(0,  1, 0, 0), c(0, 0,  1, 0), c(0, 0, 0, 1))

viewMat <- list(front=frontViewMat, ventral=ventralMat,
                lateral=lateralMat, dorsal=dorsalMat)[[viewPlane]]

fileStem <- paste(neuronSet, renderMode, viewPlane, Sys.Date(), sep="_") #prefix for saving files

#2D rendering
if (renderMode == "2d") {

  makePanelPlot <- function(bodyIds, color, label) {
    meshSubset <- selectedMeshes[as.character(bodyIds)]
    panelCols  <- setNames(rep(color, length(bodyIds)), as.character(bodyIds))
    nat.ggplot::gganat +
      nat.ggplot::geom_neuron(vncMesh,    rotation_matrix=viewMat, cols=c("grey90","grey60"), alpha=0.07) +
      nat.ggplot::geom_neuron(cnsMesh,    rotation_matrix=viewMat, cols=c("grey90","grey60"), alpha=0.07) +
      nat.ggplot::geom_neuron(meshSubset, rotation_matrix=viewMat, cols=panelCols) +
      ggtitle(label) +
      theme(plot.title=element_text(color=color, hjust=0.5, face="bold", size=10))
  }

  individualPlots <- mapply(makePanelPlot, panelIds, panelColors, panelLabels, SIMPLIFY=FALSE)

  # merge panel: all bodies in their assigned colors
  allCols   <- setNames(
    unlist(mapply(rep, unname(panelColors), lengths(panelIds))),
    as.character(unlist(panelIds))
  )
  mergePlot <- nat.ggplot::gganat +
    nat.ggplot::geom_neuron(vncMesh,        rotation_matrix=viewMat, cols=c("grey90","grey60"), alpha=0.07) +
    nat.ggplot::geom_neuron(cnsMesh,        rotation_matrix=viewMat, cols=c("grey90","grey60"), alpha=0.07) +
    nat.ggplot::geom_neuron(selectedMeshes, rotation_matrix=viewMat, cols=allCols) +
    ggtitle("Merge") +
    theme(plot.title=element_text(hjust=0.5, face="bold", size=10))

  finalPlot <- wrap_plots(c(individualPlots, list(mergePlot)), nrow=1)
  ggsave(
    paste0(fileStem, ".png"),
    finalPlot,
    width  = 2.5 * (length(panelIds) + 1),
    height = 6,
    dpi    = 300,
    bg     = "white"
  )

#3D rendering
} else if (renderMode == "3d") {

  windowRect <- c(1792L, 45L, 2445L, 1079L)

  # one snapshot per panel
  for (i in seq_along(panelIds)) {
    bodyIds    <- panelIds[[i]]
    color      <- panelColors[[i]]
    label      <- panelLabels[[i]]
    meshSubset <- selectedMeshes[bodyIds]

    open3d(userMatrix=viewMat, zoom=0.85, windowRect=windowRect, FOV=0)
    plot3d(cnsMesh,    col="grey", alpha=0.07, depth_mask=FALSE)
    plot3d(vncMesh,    col="grey", alpha=0.07, depth_mask=FALSE)
    par3d(ignoreExtent=TRUE)
    plot3d(meshSubset, col=color, lit=TRUE, depth_test="always", add=TRUE)
    rgl.snapshot(paste0(fileStem, "_panel", i, "_", label, ".png"))
    close3d()
  }

  # merge snapshot: all bodies at once
  open3d(userMatrix=viewMat, zoom=0.85, windowRect=windowRect, FOV=0)
  plot3d(cnsMesh, col="grey", alpha=0.07, depth_mask=FALSE)
  plot3d(vncMesh, col="grey", alpha=0.07, depth_mask=FALSE)
  par3d(ignoreExtent=TRUE)
  for (i in seq_along(panelIds)) {
    meshSubset <- selectedMeshes[panelIds[[i]]]
    plot3d(meshSubset, col=panelColors[[i]], lit=TRUE, depth_test="always", add=TRUE)
  }
  rgl.snapshot(paste0(fileStem, "_merge.png"))
  close3d()
}
