#Makes a sankey/chord diagram that compares input cluster assignment to output cluster assignment

#Load libraries
library(circlize)

#specify input and output cluster CSVs
inpCol=read.csv('PATH_TO_INPUT_CSV')
outCol=read.csv('PATH_TO_OUTPUT_CSV')

filtThresh=1 #number of DNs needed in cluster for filtered plot

#assumes label CSVs saved by plotting script. Contains dnType, cluster assignment, and a cluster color assignment
labels_inputs=inpCol$cluster
labels_outputs=outCol$cluster

inputColors=matrix(NA,max(inpCol$cluster),1)
outputColors=matrix(NA,max(outCol$cluster),1)
for (i in 1:max(labels_inputs)){
  ind_i=which(inpCol$cluster==i)
  inputColors[i]=unique(inpCol$color[ind_i])
}
for (i in 1:max(labels_outputs)){
  out_i=which(outCol$cluster==i)
  outputColors[i]=unique(outCol$color[out_i])
}

## Make Sankey
shared=matrix(NA,nrow=max(inpCol$cluster),ncol=max(outCol$cluster))
for (i in 1:max(labels_inputs)){
  for (j in 1:max(labels_outputs)){
    ind_i=inpCol$X[which(inpCol$cluster==i)]
    ind_o=outCol$X[which(outCol$cluster==j)]
    shared[i,j] <- length(intersect(ind_i,ind_o))
  }
}
sharedInds=which(shared>0,arr.ind = T)

sharedVal=matrix(NA,nrow(sharedInds),1)
for (i in 1:nrow(sharedInds)){
  sharedVal[i] <- shared[sharedInds[i,1],sharedInds[i,2]]
}

sharedDF=data.frame(paste("InpClust",sharedInds[,1],sep="_"),paste("OutClust",sharedInds[,2],sep="_"),sharedVal)
colnames(sharedDF) <- c("InpClust","OutClust","NumShared")

sharedTable=with(sharedDF,table(InpClust,OutClust))

colnames(shared) <- paste("output", as.character(1:ncol(shared)))
rownames(shared) <- paste("input",as.character(1:nrow(shared)))
circos.clear()
pdf("Chord Diagram_all.pdf",height=1200/72,width=1200/72)
chordDiagram(shared,annotationTrack = "grid",grid.col=c(inputColors,outputColors),preAllocateTracks = 1)
dev.off()

names(inputColors) <- paste("input",as.character(seq(1,length(inputColors),1)))
names(outputColors) <- paste("output",as.character(seq(1,length(outputColors),1)))

shared_filtered=shared
shared_filtered[shared_filtered<=filtThresh]=0
shared_filtered <- shared_filtered[rowSums(shared_filtered)>0,]
shared_filtered <- shared_filtered[,colSums(shared_filtered)>0]

inputColorsFilt <- inputColors[rownames(shared_filtered)]
outputColorsFilt <- outputColors[colnames(shared_filtered)]

circos.clear()
pdf("Chord Diagram_filtered.pdf",height=1200/72,width=1200/72)
chordDiagram(shared_filtered,annotationTrack = "grid",grid.col=c(inputColorsFilt,outputColorsFilt),preAllocateTracks = 1)
dev.off()
