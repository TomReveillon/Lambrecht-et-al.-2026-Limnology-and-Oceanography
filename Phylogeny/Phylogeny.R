setwd("~/Activité Professionnelle/LIMNO Konstanz (2019-2023)/Collaborations/Chapter 1 Richard - genotypes Trait Variation/Phylogeny")

rm(list=ls())

library(ape)
library(Biostrings)
library(car)
library(cowplot)
library(data.table)
library(DECIPHER)
library(DescTools)
library(deSolve)
library(dplyr)
library(foreach)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(ggtree)
library(grid)
library(gridExtra)
library(lattice)
library(lme4)
library(lmtest)
library(magrittr)
library(merTools)
library(nlme)
library(phangorn)
library(phytools)
library(plyr)
library(plotly)
library(propagate)
library(qpcR)
library(reshape2)
library(rstatix)
library(sangerseqR)
library(scales)
library(tools)

########################################################
########################################################
##### PHYLOGENY OF ALGAE IN DIFFERENT ENVIRONMENTS #####
########################################################
########################################################

# Import the dataset
Tree=read.tree("Data_PT.tre")

# Remove unwanted clade
Tree2=reroot(Tree, node.number=256)

# Select genotypes
Tips=c(grep("Isolate",Tree2$tip.label), grep("bilatus",Tree2$tip.label), grep("dorsoventralis",Tree2$tip.label), which(Tree2$tip.label=="Chlamydomonas_klinobasis"), grep("noctigama",Tree2$tip.label), grep("oblonga",Tree2$tip.label), grep("11-18a",Tree2$tip.label), grep("11-31c",Tree2$tip.label), grep("11-32b",Tree2$tip.label))

# Subset the tree
Tree3=keep.tip(Tree2,Tips)

# Group the isolates
CladeB=c("Isolate_32","Isolate_33","Isolate_34","Isolate_35","Isolate_36","Isolate_37","Isolate_38","Isolate_40","Isolate_42","Isolate_43","Isolate_44","Isolate_45","Isolate_46","Isolate_47","Isolate_48","Isolate_49","Isolate_50","Isolate_51","Isolate_53","Isolate_54","Isolate_57","Isolate_58")
CladeN=c("Isolate_2","Isolate_3","Isolate_4","Isolate_5","Isolate_7","Isolate_8","Isolate_9","Isolate_10","Isolate_11","Isolate_13","Isolate_14","Isolate_15","Isolate_16","Isolate_17","Isolate_18","Isolate_19","Isolate_20","Isolate_23","Isolate_24","Isolate_25","Isolate_26","Isolate_27","Isolate_28","Isolate_29")
CladeO=grep("Isolate", Tree3$tip.label, value=T)
CladeO=setdiff(CladeO, c(CladeB,CladeN))
Other=Tree3$tip.label[!grepl("Isolate", Tree3$tip.label)]

# Rename isolates
CladeN2=paste0("Isolate ", seq_along(CladeN))
CladeB2=paste0("Isolate ", length(CladeN)+seq_along(CladeB))
CladeO2=paste0("Isolate ", length(CladeN)+length(CladeB)+seq_along(CladeO))
Other2=sub("BEA(\\d{4})", "BEA \\1", Other2)
Other2=gsub("Chlamydomonas", "C.", Other)
Other2=gsub("_[^_]+\\.1$", "", Other2)
Other2=gsub("_", " ", Other2)
Other2=gsub("/", ".", Other2)


# Rename isolates in the tree
Tree3$tip.label[match(CladeN, Tree3$tip.label)]=CladeN2
Tree3$tip.label[match(CladeB, Tree3$tip.label)]=CladeB2
Tree3$tip.label[match(CladeO, Tree3$tip.label)]=CladeO2
Tree3$tip.label[match(Other, Tree3$tip.label)]=Other2

# Attribute colors
Color=rep("black", length(Tree3$tip.label))
Color[Tree3$tip.label%in%CladeN2]="dodgerblue3"
Color[Tree3$tip.label%in%CladeB2]="firebrick3"

# Convert the tree
Tree4=data.frame(label=Tree3$tip.label, Group="Other")

# Assign groups
Tree4$Group[Tree4$label %in% CladeN2]="CladeN"
Tree4$Group[Tree4$label %in% CladeB2]="CladeB"
Tree4$Group[Tree4$label %in% CladeO2]="CladeO"

tiff('Phylogenetic Tree.tiff', units="in", width=8, height=12, res=1000)
ggtree(Tree3, layout="rectangular", size=0.5) %<+% Tree4 +
  geom_tiplab(aes(color=Group), size=5, offset=0.001) +
  xlab(expression('Genetic distance'~'('*substitutions~site^-1*')')) +
  theme(axis.text.y=element_blank()) +  
  theme(axis.text.x=element_text(face="plain", colour="black", size=18)) +
  theme(axis.title.y=element_blank()) +
  theme(axis.title.x=element_text(face="plain", colour="black", size=18)) +
  scale_x_continuous(labels=function(x) sprintf("%.2f", x), breaks=seq(0,0.12,by=0.04), limits=c(0,0.12)) +
  theme(axis.line=element_line(colour="black")) + theme(panel.background=element_blank()) +
  theme(axis.line.x.bottom=element_line(colour="black")) +
  theme(axis.ticks.x.bottom=element_line(colour="black")) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank()) +
  scale_color_manual(values=c("CladeN"="dodgerblue3", "CladeB"="firebrick3", "CladeO"="black", "Other"="black")) +
  theme(axis.line=element_line(colour="black")) + theme(panel.background=element_blank()) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank()) +
  theme(plot.margin=unit(c(5.5,5.5,5.5,5.5),"pt")) +
  theme(legend.position="none")
dev.off()
