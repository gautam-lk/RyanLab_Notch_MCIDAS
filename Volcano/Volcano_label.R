#https://biocorecrg.github.io/CRG_RIntroduction/volcano-plots.html

library("ggplot2")
library(ggrepel)
setwd("C:/Users/lgautam/Downloads/Reanalyze/ReLabelled/Volcano")

## MCI_Volcano #

# The basic scatter plot: x is "log2FoldChange", y is "pvalue"
read.csv("MCI.csv")
de <- read.csv("MCI.csv")
de2 <- na.omit(de)
ggplot(data=de2, aes(x=log2FoldChange, y=pvalue)) + geom_point()
# Convert directly in the aes()
p <- ggplot(data=de2, aes(x=log2FoldChange, y=-log10(pvalue))) + geom_point()
# Add more simple "theme"
p <- ggplot(data=de2, aes(x=log2FoldChange, y=-log10(pvalue))) + geom_point() + theme_minimal()
# Add vertical lines for log2FoldChange thresholds, and one horizontal line for the p-value threshold 
p2 <- p + geom_vline(xintercept=c(-2.0, 2.0), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red")

# The significantly differentially expressed genes are the ones found in the upper-left and upper-right corners.
# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2FoldChange respectively positive or negative)

# add a column of NAs
de2$diffexpressed <- "NO"
# if log2Foldchange > 1.5 and pvalue < 0.05, set as "UP" 
de2$diffexpressed[de2$log2FoldChange > 1.5 & de2$pvalue < 0.05] <- "UP"
# if log2Foldchange < -2.0 and pvalue < 0.05, set as "DOWN"
de2$diffexpressed[de2$log2FoldChange < -1.5 & de2$pvalue < 0.05] <- "DOWN"

# Re-plot but this time color the points with "diffexpressed"
p <- ggplot(data=de2, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed)) + geom_point() + theme_minimal()

# Add lines as before...
p2 <- p + geom_vline(xintercept=c(-1.5, 1.5), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red")

## Change point color 

# 1. by default, it is assigned to the categories in an alphabetical order):
p3 <- p2 + scale_color_manual(values=c("blue", "black", "red"))

# 2. to automate a bit: ceate a named vector: the values are the colors to be used, the names are the categories they will be assigned to:
mycolors <- c("blue", "red", "black")
names(mycolors) <- c("DOWN", "UP", "NO")
p3 <- p2 + scale_colour_manual(values = mycolors)

# Now write down the name of genes beside the points...
# Create a new column "delabel" to de, that will contain the name of genes differentially expressed (NA in case they are not)

ggplot(data=de2, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed, label=NA)) + 
  geom_point() + 
  theme_minimal() +
  geom_text()
# Finally, we can organize the labels nicely using the "ggrepel" package and the geom_text_repel() function
# load library
# plot adding up all layers we have seen so far
ggplot(data=de2, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed, label=NA)) +
  geom_point() + 
  theme_minimal() +
  geom_text_repel() +
  scale_color_manual(values=c("blue", "black", "red")) +
  geom_vline(xintercept=c(-1.5, 1.5), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red") +  
  geom_text_repel(data=head(de2, 20), aes(label=Gene))  #adding text for the top 20 genes

  
ggsave(filename="MCI_Volcano_label.tiff", 
       width = 20, 
       height = 20, 
       units = "cm")
write.csv(de2, "de2_MCI.csv")

## DGE_Notchi CTRL_all_Volcano ##

# The basic scatter plot: x is "log2FoldChange", y is "pvalue"
read.csv("NOTCHi.csv")
de3 <- read.csv("NOTCHi.csv")
de4 <- na.omit(de3)
ggplot(data=de4, aes(x=log2FoldChange, y=pvalue)) + geom_point()
# Convert directly in the aes()
p <- ggplot(data=de4, aes(x=log2FoldChange, y=-log10(pvalue))) + geom_point()
# Add more simple "theme"
p <- ggplot(data=de4, aes(x=log2FoldChange, y=-log10(pvalue))) + geom_point() + theme_minimal()
# Add vertical lines for log2FoldChange thresholds, and one horizontal line for the p-value threshold 
p2 <- p + geom_vline(xintercept=c(-2.0, 2.0), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red")

# The significantly differentially expressed genes are the ones found in the upper-left and upper-right corners.
# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2FoldChange respectively positive or negative)

# add a column of NAs
de4$diffexpressed <- "NO"
# if log2Foldchange > 1.5 and pvalue < 0.05, set as "UP" 
de4$diffexpressed[de4$log2FoldChange > 1.5 & de4$pvalue < 0.05] <- "UP"
# if log2Foldchange < -2.0 and pvalue < 0.05, set as "DOWN"
de4$diffexpressed[de4$log2FoldChange < -1.5 & de4$pvalue < 0.05] <- "DOWN"

# Re-plot but this time color the points with "diffexpressed"
p <- ggplot(data=de4, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed)) + geom_point() + theme_minimal()

# Add lines as before...
p2 <- p + geom_vline(xintercept=c(-1.5, 1.5), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red")

## Change point color 

# 1. by default, it is assigned to the categories in an alphabetical order):
p3 <- p2 + scale_color_manual(values=c("blue", "black", "red"))

# 2. to automate a bit: ceate a named vector: the values are the colors to be used, the names are the categories they will be assigned to:
mycolors <- c("blue", "red", "black")
names(mycolors) <- c("DOWN", "UP", "NO")
p3 <- p2 + scale_colour_manual(values = mycolors)

# Now write down the name of genes beside the points...
# Create a new column "delabel" to de, that will contain the name of genes differentially expressed (NA in case they are not)

ggplot(data=de4, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed, label=NA)) + 
  geom_point() + 
  theme_minimal() +
  geom_text()
# Finally, we can organize the labels nicely using the "ggrepel" package and the geom_text_repel() function
# load library
# plot adding up all layers we have seen so far
ggplot(data=de4, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed, label=NA)) +
  geom_point() + 
  theme_minimal() +
  geom_text_repel() +
  scale_color_manual(values=c("blue", "black", "red")) +
  geom_vline(xintercept=c(-1.5, 1.5), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red") +
  geom_text_repel(data=head(de2, 20), aes(label=Gene))  #adding text for the top 20 genes

ggsave(filename="NOTCHi_Volcano_label.tiff", 
       width = 20, 
       height = 20, 
       units = "cm")
write.csv(de4, "de4_NOTCH.csv")


## DGE_MCI_Notchi CTRL_all_Volcano ##

# The basic scatter plot: x is "log2FoldChange", y is "pvalue"
read.csv("MCI_NOTCHi.csv")
de5 <- read.csv("MCI_NOTCHi.csv")
de6 <- na.omit(de5)
ggplot(data=de6, aes(x=log2FoldChange, y=pvalue)) + geom_point()
# Convert directly in the aes()
p <- ggplot(data=de6, aes(x=log2FoldChange, y=-log10(pvalue))) + geom_point()
# Add more simple "theme"
p <- ggplot(data=de6, aes(x=log2FoldChange, y=-log10(pvalue))) + geom_point() + theme_minimal()
# Add vertical lines for log2FoldChange thresholds, and one horizontal line for the p-value threshold 
p2 <- p + geom_vline(xintercept=c(-2.0, 2.0), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red")

# The significantly differentially expressed genes are the ones found in the upper-left and upper-right corners.
# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2FoldChange respectively positive or negative)

# add a column of NAs
de6$diffexpressed <- "NO"
# if log2Foldchange > 1.5 and pvalue < 0.05, set as "UP" 
de6$diffexpressed[de6$log2FoldChange > 1.5 & de6$pvalue < 0.05] <- "UP"
# if log2Foldchange < -2.0 and pvalue < 0.05, set as "DOWN"
de6$diffexpressed[de6$log2FoldChange < -1.5 & de6$pvalue < 0.05] <- "DOWN"

# Re-plot but this time color the points with "diffexpressed"
p <- ggplot(data=de6, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed)) + geom_point() + theme_minimal()

# Add lines as before...
p2 <- p + geom_vline(xintercept=c(-1.5, 1.5), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red")

## Change point color 

# 1. by default, it is assigned to the categories in an alphabetical order):
p3 <- p2 + scale_color_manual(values=c("blue", "black", "red"))

# 2. to automate a bit: ceate a named vector: the values are the colors to be used, the names are the categories they will be assigned to:
mycolors <- c("blue", "red", "black")
names(mycolors) <- c("DOWN", "UP", "NO")
p3 <- p2 + scale_colour_manual(values = mycolors)

# Now write down the name of genes beside the points...
# Create a new column "delabel" to de, that will contain the name of genes differentially expressed (NA in case they are not)

ggplot(data=de6, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed, label=NA)) + 
  geom_point() + 
  theme_minimal() +
  geom_text()
# Finally, we can organize the labels nicely using the "ggrepel" package and the geom_text_repel() function
# load library
# plot adding up all layers we have seen so far
ggplot(data=de6, aes(x=log2FoldChange, y=-log10(pvalue), col=diffexpressed, label=NA)) +
  geom_point() + 
  theme_minimal() +
  geom_text_repel() +
  scale_color_manual(values=c("blue", "black", "red")) +
  geom_vline(xintercept=c(-1.5, 1.5), col="red") +
  geom_hline(yintercept=-log10(0.05), col="red")

ggsave(filename="MCI_NOTCHi_Volcano_label.tiff", 
       width = 20, 
       height = 20, 
       units = "cm")
write.csv(de6, "de6_MCI_NOTCHi.csv")

