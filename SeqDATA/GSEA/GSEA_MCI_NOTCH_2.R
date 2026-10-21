setwd("C:/Users/lgautam/Downloads/Reanalyze/ReLabelled/GSEA/MCI_NOTCH")

setwd("C:/Users/lgautam/Downloads/Reanalyze/ReLabelled/GSEA/MCI_NOTCH")
library(clusterProfiler)
library(enrichplot)
# we use ggplot2 to add x axis labels (ex: ridgeplot)
library(ggplot2)
library(DOSE)
library(pathview)

#Set path for saving data
results_path <- "C:/Users/lgautam/Downloads/Reanalyze/ReLabelled/GSEA/MCI_NOTCH/results/"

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


# SET THE DESIRED ORGANISM HERE
library("org.Hs.eg.db", character.only = TRUE)
library("org.Hs.eg.db")
# Input DATA
getwd()
# reading in data from deseq2
df = read.csv("MCI_NOTCHi.csv", header=TRUE)


# we want the log2 fold change 
original_gene_list <- df$log2FoldChange

# name the vector
names(original_gene_list) <- df$X

# omit any NA values 
gene_list<-na.omit(original_gene_list)

# sort the list in decreasing order (required for clusterProfiler)
gene_list = sort(gene_list, decreasing = TRUE)


# Find keytypes
# keytypes(org.Hs.eg.db)

#warnings()
## Gene Set Enrichment
# Params:

gse <- gseGO(geneList=gene_list, 
             ont ="ALL", 
             keyType = "SYMBOL", 
             nPerm = 10000, 
             minGSSize = 3, 
             maxGSSize = 800, 
             pvalueCutoff = 0.05, 
             verbose = TRUE, 
             OrgDb = org.Hs.eg.db, 
             pAdjustMethod = "none")
dim(gse)
##Output
write.csv(gse, paste0("results/GSEA_MCI_NOTCH.csv"), row.names = TRUE)

warning()

##Dotplot

require(DOSE)
dotplot(gse, showCategory=10, split=".sign") + facet_grid(.~.sign)
Plot1 <- dotplot(gse, showCategory=10, split=".sign") + facet_grid(.~.sign)
SaveFigure(Plot1, "Dot_plot", width = 12, height = 8)
#Encrichment Map:

plot2 <- emapplot(gse, showCategory = 10)
SaveFigure(Plot2, "emap_plot", width = 12, height = 8)

#Category Netplot:

# categorySize can be either 'pvalue' or 'geneNum'
Plot3 <- cnetplot(gse, categorySize="pvalue", foldChange=gene_list, showCategory = 10)
SaveFigure(Plot3, "cnet_plot", width = 12, height = 8)

# Ridgeplot:
Plot4 <- ridgeplot(gse) + labs(x = "enrichment distribution")
SaveFigure(Plot4, "ridge_plot", width = 8, height = 16)

# GSEA Plot:

# Use the `Gene Set` param for the index in the title, and as the value for geneSetId
gseaplot(gse, by = "all", title = gse$Description[1], geneSetID = 1)
Plot5 <- gseaplot(gse, by = "all", title = gse$Description[1], geneSetID = 1)
SaveFigure(Plot5, "GSE_all_plot", width = 12, height = 6)


#enrichplot offers several functions specific to GSEA output, 
#especially in regard to visualizing the running score and preranked list (gseaplot() and gseaplot2()). 
#gseaplot2() allows us to visualize several enriched gene sets at once.

enrichplot::gseaplot2(gse, geneSetID = c(1:5))
Plot5a <- enrichplot::gseaplot2(gse, geneSetID = c(1:5))
SaveFigure(Plot5a, "GSE_5in1_plot", width = 12, height = 12)
##Test

# PubMed trend of enriched terms
# Plots the number/proportion of publications trend based on the query result from PubMed Central.
# terms <- gse$Description[1:3]
# pmcplot(terms, 2010:2018, proportion=FALSE)


######SPeccific GO


BP_gse <- gseGO(geneList=gene_list, 
             ont ="BP", 
             keyType = "SYMBOL", 
             nPerm = 10000, 
             minGSSize = 3, 
             maxGSSize = 800, 
             pvalueCutoff = 0.05, 
             verbose = TRUE, 
             OrgDb = org.Hs.eg.db, 
             pAdjustMethod = "none")
dim(BP_gse)
##Output
write.csv(gse, paste0("results/BP_GSEA_MCI_NOTCH.csv"), row.names = TRUE)

warning()

##Dotplot

require(DOSE)
dotplot(BP_gse, showCategory=10, split=".sign") + facet_grid(.~.sign)
BP_Plot1 <- dotplot(gse, showCategory=10, split=".sign") + facet_grid(.~.sign)
SaveFigure(BP_Plot1, "BP_Dot_plot", width = 12, height = 8)
#Encrichment Map:

BP_plot2 <- emapplot(BP_gse, showCategory = 10)
SaveFigure(BP_Plot2, "BP_emap_plot", width = 12, height = 8)

#Category Netplot:

# categorySize can be either 'pvalue' or 'geneNum'
BP_Plot3 <- cnetplot(BP_gse, categorySize="pvalue", foldChange=gene_list, showCategory = 4)
SaveFigure(BP_Plot3, "BP_cnet_plot", width = 12, height = 8)

# Ridgeplot:
BP_Plot4 <- ridgeplot(BP_gse) + labs(x = "enrichment distribution")
SaveFigure(BP_Plot4, "BP_ridge_plot", width = 8, height = 16)



# GSEA Plot:

# Use the `Gene Set` param for the index in the title, and as the value for geneSetId
gseaplot(BP_gse, by = "all", title = BP_gse$Description[1], geneSetID = 1)
BP_Plot5 <- gseaplot(BP_gse, by = "all", title = BP_gse$Description[1], geneSetID = 1)
SaveFigure(BP_Plot5, "BP_GSE_all_plot", width = 12, height = 6)


#enrichplot offers several functions specific to GSEA output, 
#especially in regard to visualizing the running score and preranked list (gseaplot() and gseaplot2()). 
#gseaplot2() allows us to visualize several enriched gene sets at once.

enrichplot::gseaplot2(BP_gse, geneSetID = c(1:5))
BP_Plot5a <- enrichplot::gseaplot2(BP_gse, geneSetID = c(1:5))
SaveFigure(BP_Plot5a, "BP_GSE_5in1_plot", width = 12, height = 12)
##Test

# PubMed trend of enriched terms
# Plots the number/proportion of publications trend based on the query result from PubMed Central.
# terms <- gse$Description[1:3]
# pmcplot(terms, 2010:2018, proportion=FALSE)


### KEGG Gene Set Enrichment Analysis

# Convert gene IDs for gseKEGG function
# We will lose some genes here because not all IDs will be converted
ids<-bitr(names(original_gene_list), fromType = "SYMBOL", toType = "ENTREZID", OrgDb="org.Hs.eg.db")
# remove duplicate IDS (here I use "SYMBOL", but it should be whatever was selected as keyType)
dedup_ids = ids[!duplicated(ids[c("SYMBOL")]),]

# Create a new dataframe df2 which has only the genes which were successfully mapped using the bitr function above
df2 = df[df$X %in% dedup_ids$SYMBOL,]

# Create a new column in df2 with the corresponding ENTREZ IDs
df2$Y = dedup_ids$ENTREZID

# Create a vector of the gene unuiverse
kegg_gene_list <- df2$log2FoldChange

# Name vector with ENTREZ ids
names(kegg_gene_list) <- df2$Y

# omit any NA values 
kegg_gene_list<-na.omit(kegg_gene_list)

# sort the list in decreasing order (required for clusterProfiler)
kegg_gene_list = sort(kegg_gene_list, decreasing = TRUE)

kegg_gene_list = sort(kegg_gene_list, decreasing = TRUE)
### Create gseKEGG object
# organism KEGG Organism Code: The full list is here: https://www.genome.jp/kegg/catalog/org_list.html (need the 3 letter code).
kegg_organism = "hsa"
kk2 <- gseKEGG(geneList     = kegg_gene_list,
               organism     = kegg_organism,
               nPerm        = 10000,
               minGSSize    = 3,
               maxGSSize    = 800,
               pvalueCutoff = 0.05,
               pAdjustMethod = "none",
               keyType       = "ncbi-geneid")


##Output
write.csv(kk2, paste0("results/GSEA_KEGG_MCI_NOTCH.csv"), row.names = TRUE)
## Output
# View(kk2)

dotplot(kk2, showCategory = 30, title = "Enriched Pathways" , split=".sign") + facet_grid(.~.sign)
Plot8 <- dotplot(kk2, showCategory = 30, title = "Enriched Pathways" , split=".sign") + facet_grid(.~.sign)
SaveFigure(Plot8, "KEGG_Dotplot", width = 8, height = 15)


emapplot(kk2)

## Category Netplot:
# categorySize can be either 'pvalue' or 'geneNum'
cnetplot(kk2, categorySize="pvalue", foldChange=gene_list)
Plot9 <- cnetplot(kk2, categorySize="pvalue", foldChange=gene_list)
SaveFigure(Plot9, "KEGG_Cnet_", width = 8, height = 12)


ridgeplot(kk2) + labs(x = "enrichment distribution")
Plot10 <- ridgeplot(kk2) + labs(x = "enrichment distribution")
SaveFigure(Plot10, "KEGG_Ridge", width = 8, height = 12)

# Use the `Gene Set` param for the index in the title, and as the value for geneSetId
gseaplot(kk2, by = "all", title = kk2$Description[1], geneSetID = 1)
Plot11 <- gseaplot(kk2, by = "all", title = kk2$Description[1], geneSetID = 1)
SaveFigure(Plot11, "KEGG_GSEA", width = 8, height = 12)

# Use the `Gene Set` param for the index in the title, and as the value for geneSetId
gseaplot(kk2, by = "all", title = kk2$Description[1], geneSetID = 1)
Plot11_1 <- gseaplot(kk2, by = "all", title = kk2$Description[1], geneSetID = 1)
SaveFigure(Plot11_1, "KEGG_GSEA_1", width = 8, height = 8)

# Specific pathway

gseaplot(kk2, by = "all", title = kk2$Description[10], geneSetID = 10)
Plot11_2 <- gseaplot(kk2, by = "all", title = kk2$Description[10], geneSetID = 10)
SaveFigure(Plot11_2, "KEGG_GSEA_2", width = 8, height = 8)

# Pathview 
library(pathview)


#hsa04151
# Produce the native KEGG plot (PNG)
hsa04151 <- pathview(gene.data=kegg_gene_list, pathway.id="hsa04151", species = kegg_organism)

# Produce a different plot (PDF) (not displayed here)
hsa04151 <- pathview(gene.data=kegg_gene_list, pathway.id="hsa04151", species = kegg_organism, kegg.native = F)

knitr::include_graphics("hsa04151.pathview.png")


## https://learn.gencore.bio.nyu.edu/rna-seq-analysis/gene-set-enrichment-analysis/


##
##S4 data experiment

#s4data <- kk2@result
#View(kk2)
#df <- as.data.frame(KEGG_New)
#kk2@result <- df
