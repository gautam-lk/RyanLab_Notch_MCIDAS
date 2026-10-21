# Convenience functions
SaveFigure <- function(plots, name, type = "png", width, height, res){
  if(type == "png") {
    png(paste0(results_path, name, ".", type),
        width = width, height = height, units = "in", res = 300)
  } else {
    pdf(paste0(results_path, name, ".", type),
        width = width, height = height)
  }
  print(plots)
  dev.off()
}

getwd()
library(pheatmap)
library(grid)
library(ggplot2)
library(matrixStats)
library(tidyverse)
data <-read.csv('Filtered_rLogNormalised_Counts.csv')
dim(data)
head(data)
data1 <- as.matrix(data[,-1])
rownames(data1) <- data[,1]
pheatmap(data1)
pheatmap(log2(data1 +1), scale = 'row')
pheatmap(log2(data1 +1), scale = 'row', row_names = FALSE)
#my_plot <- pheatmap(log2(data1 +1), scale = 'row', row.names = F, show_rownames = F, treeheight_row = 50)

# create a data frame for column annotation
sample_group <- data.frame(sample = rep(c("Control","MCI_NOTCHi", "NOTCHi", "MCI" ), c(3, 3, 3, 3)))
row.names(sample_group) <- colnames(data1)

#Cut the heatmap to pieces
my_plot <- pheatmap(log2(data1 +1), scale = 'row', cluster_cols = FALSE, cluster_rows = TRUE, row.names = T, show_rownames = F, show_colnames = F, treeheight_row = 50, treeheight_col = 100, annotation_col = sample_group, cutree_rows = 6, cutree_cols =  )


#cut the rows in clusters
hm <- my_plot
df_row_cluster = data.frame(cluster = cutree(hm$tree_row, k = 6))
write.csv(df_row_cluster, 'clusters_all_by_row_scale_cluster_4jan.csv')

#cut tree with matrix details of each clusters

hm.clust <- cbind(data1, 
                      cluster = cutree(hm$tree_row, 
                                       k = 6))
write.csv(hm.clust, 'clusters_sample_info.csv')

plot_dims <- get_plot_dims(my_plot)

# cluster_data1 <- my_plot@tree_row
#View(kk2)
#df <- as.data.frame(KEGG_New)
#kk2@result <- df




out <- pheatmap(data1, 
                show_rownames=F, cluster_cols=T, cluster_rows=T, scale="row",
                cex=1, clustering_distance_rows="euclidean", cex=1,
                clustering_distance_cols="euclidean", clustering_method="complete", border_color=FALSE,
                annotation_col=metadata,
                annotation_row=metadata_gene)

##pheatmap_AIO_01_Jan4_2.R
