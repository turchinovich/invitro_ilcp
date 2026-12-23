#if you are in RStudio
paste0(dirname(rstudioapi::getSourceEditorContext()$path), "/..") |> setwd()
#else
#wd_path <- "~/where_you_keep_stuff/invitro_ilcp"
#setwd(wd_path)

library(Seurat)
library(ggplot2)
library(destiny)
library(tradeSeq)
library(BiocParallel)


dirs <- list.dirs("CR_out", recursive = F)

s_list <- lapply(X = dirs, FUN = \(x) {
  sample_name <- basename(x) |> gsub(pattern = "_SI.+", replacement = "", x = _)
  h5_path <- paste0(x, "/outs/filtered_feature_bc_matrix.h5")
  CreateSeuratObject(counts = Read10X_h5(h5_path), project = sample_name)
})

s <- merge(s_list[[1]], s_list[2:7])

#VlnPlot(object = s, features = "nCount_RNA", y.max = 30000)

s <- subset(x = s, subset = nCount_RNA > 1500 & nCount_RNA < 15000)
s <- JoinLayers(s)
s <- NormalizeData(s)
s <- FindVariableFeatures(object = s, selection.method = "vst")
s <- ScaleData(s)
s <- RunPCA(s)
s <- RunUMAP(object = s, dims = 1:15, n.epochs = 500)
s <- FindNeighbors(s, reduction = "pca", dims = 1:15)
s <- FindClusters(s)

sce <- as.SingleCellExperiment(s)
sce <- scDblFinder::scDblFinder(sce, samples="orig.ident")
s <- AddMetaData(object = s, metadata = sce@colData[, 8:11] |> as.data.frame())
s.genes <- c("Mcm5", "Pcna", "Tyms", "Fen1", "Mcm2", "Mcm4", "Rrm1", "Ung", "Gins2", "Mcm6", "Cdca7", "Dtl", "Prim1", "Uhrf1", "Mlf1ip", "Hells", "Rfc2", "Rpa2", "Nasp", "Rad51ap1", "Gmnn", "Wdr76", "Slbp", "Ccne2", "Ubr7", "Pold3", "Msh2", "Atad2", "Rad51", "Rrm2", "Cdc45", "Cdc6", "Exo1", "Tipin", "Dscc1", "Blm", "Casp8ap2", "Usp1", "Clspn", "Pola1", "Chaf1b", "Brip1", "E2f8")
g2m.genes <- c("Hmgb2", "Cdk1", "Nusap1", "Ube2c", "Birc5", "Tpx2", "Top2a", "Ndc80", "Cks2", "Nuf2", "Cks1b", "Mki67", "Tmpo", "Cenpf", "Tacc3", "Fam64a", "Smc4", "Ccnb2", "Ckap2l", "Ckap2", "Aurkb", "Bub1", "Kif11", "Anp32e", "Tubb4b", "Gtse1", "Kif20b", "Hjurp", "Cdca3", "Hn1", "Cdc20", "Ttk", "Cdc25c", "Kif2c", "Rangap1", "Ncapd2", "Dlgap5", "Cdca2", "Cdca8", "Ect2", "Kif23", "Hmmr", "Aurka", "Psrc1", "Anln", "Lbr", "Ckap5", "Cenpe", "Ctcf", "Nek2", "G2e3", "Gas2l3", "Cbx5", "Cenpa")
s <- CellCycleScoring(object = s, s.features = s.genes, g2m.features = g2m.genes, set.ident = F, assay = "RNA")
s[["perc_mt"]] <- PercentageFeatureSet(object = s, pattern = "^mt-")
s[["perc_rb"]] <- PercentageFeatureSet(object = s, pattern = "Rp[sl]")

#QC faff, etc
#DimPlot(s, label = T)
#FeatureScatter(s, feature1 = "nCount_RNA", "nFeature_RNA", split.by = "orig.ident")
#FeatureScatter(s, feature1 = "nCount_RNA", "perc_mt", split.by = "orig.ident")
#FeatureScatter(s, feature1 = "nFeature_RNA", "perc_mt", split.by = "orig.ident")
#FeatureScatter(s, feature1 = "perc_mt", "perc_rb", split.by = "orig.ident", group.by = "sample_name")
#FeatureScatter(s, feature1 = "nCount_RNA", "perc_mt", split.by = "seurat_clusters")
#FeatureScatter(s, feature1 = "nCount_RNA", "scDblFinder.score", split.by = "seurat_clusters")

#high mt read% in specific cell types, probably more biology-related
#FeaturePlot(s, c("perc_mt", "Cd34"), order = T)+DimPlot(s, group.by = "orig.ident", shuffle = T) 

#FeatureScatter(s, feature1 = "perc_mt", "perc_rb", split.by = "orig.ident", group.by = "sample_name")
#hist(s$perc_rb/s$perc_mt, breaks = 100, xlim = c(0, 20))

s <- subset(s, !(seurat_clusters %in% c(10, 16, 22, 23, 24, 25)) & perc_mt < 30) #discards OP9, odd B cells and some dodgy clusters

#SSTranfsform gives essentially the same results. we are sticking with the conventional log-transformed pipeline as it is more intuitive.

s <- FindVariableFeatures(s, nfeatures = 2000)
s[["delta_cc"]] <- s$S.Score-s$G2M.Score
#VariableFeaturePlot(s)
s <- ScaleData(s, vars.to.regress = c("nCount_RNA", "delta_cc"))
s <- RunPCA(s, npcs = 50)

# n PC selection faff
# s <- JackStraw(object = s, dims = 100)
# s <- ScoreJackStraw(s, dims = 1:100)
# JackStrawPlot(s, dims = 1:100)
# s@reductions$pca@jackstraw@overall.p.values |> plot(log = "y")
# ElbowPlot(s, ndims = 50)+ylim(c(0, NA))
# 
# nclust <- lapply(X = seq(1, 100, by = 3), FUN = function(x) {
#   seurat <- FindNeighbors(s, dims = 1:x, )
#   seurat <- FindClusters(seurat, resolution = 0.8)
#   return(c(x, seurat$seurat_clusters |> levels() |> length()))
# })
# nclust |> as.data.frame() |> t() |> plot(ylim = c(15, 25))
# 
# PCAtools::chooseMarchenkoPastur(.dim = c(2000, 23650), var.explained = s@reductions$pca@stdev^2, noise = 1)
# horn <- PCAtools::parallelPCA(mat = s@assays$RNA$scale.data, max.rank = 50, 
#                               BSPARAM=BiocSingular::IrlbaParam(), 
#                               BPPARAM = BiocParallel::MulticoreParam(10)
#                               )
# 
# PCAtools::chooseGavishDonoho(.dim = c(2000, 23650), var.explained = s@reductions$pca@stdev^2, noise = 1)

s <- RunUMAP(object = s, dims = 1:25, n.epochs = 500)
s <- FindNeighbors(object = s, dims = 1:25)
s <- FindClusters(s) #we don't care so much about clustering resolution here

s$stroma <- gsub("_\\w", "", s$orig.ident)

suffix <- gsub("\\w+_", "", s$orig.ident)
#weeks <- list("A" = "3w", "B" = "2w", "C" = "1w", "D" = "0w")
weeks <- as.list(3:0)
names(weeks) <- LETTERS[1:4]
s$timepoint <- weeks[suffix] |> unlist() |> unname()

s$sample_name <- paste0(s$stroma, "_", s$timepoint, "w")

s$dataset <- "GT"

set.seed(1)
dm <- DiffusionMap(data = s@reductions$pca@cell.embeddings[, 1:25], verbose = T, n_pcs = NA)
s[["dm"]] <- CreateDimReducObject(embeddings = dm@eigenvectors, key = "dm")
#pt <- DPT(dm, w_width = 0.2)


#destiny tip, branch detection do not work well here. On top, calculation of DPT distance matrix by as.matrix(DPT) is slow, 
#computationally inefficient and runs out of memory on a 256 Gb workstation
source("R/dpt_helper.R")

dptm <- calcDPT(dm = dm, nDC = 5) #can be faster but works ok
tips <- findTips(dptm, 2000) |> which() #works well, see for yourself

plot(dm@eigenvectors[,1:2], pch = 20)
points(dm@eigenvectors[tips,1:2], pch = 20, cex = 2, col = "red")

# library(plotly)
# plot_ly(data = as.data.frame(dm@eigenvectors),
#         x = ~DC1, y = ~DC2, z = ~DC3,
#         color = tips,
#         colors = c("grey", "red"),
#         alpha = 0.75,
#         size = 0.1
# )


smp <- sample(seq_len(ncol(s)), size = 1000)
class::knn(train = dm@eigenvectors[smp, 1:3], test = dm@eigenvectors[tips, 1:3], cl = s$orig.ident[smp])

#tip that belong t the OP9D not OP9 or CTRL
ilcTip <- tips[class::knn(train = dm@eigenvectors[smp, 1:3], test = dm@eigenvectors[tips, 1:3], cl = s$orig.ident[smp]) |> grep(pattern = "OP9D", x = _)]

ilcBranches <- findBranchesFromTip2(tip = ilcTip, tips = tips, dpt = dptm, w_width = 0.05)
#all_branches <- lapply(which(tips), \(x) findBranchesFromTip2(tip = x, tips = which(tips), dpt = dptm, w_width = 0.05))

#we can identify all branching points starting from the tip. we can't make any assumptions based on PT distance alone
#it should be the closest to the most undifferentiated sample (CTRL_D)
bp <- sapply(ilcBranches$branches, \(x) x$brPoint)

#using destiny-based code we can identify all branches that can ILCp tip
ggplot(data = dm@eigenvectors |> as.data.frame(), aes(x = DC1, y = DC2)) +
  geom_point(aes(colour = s$orig.ident), size = 0.2, alpha = 0.1)+
  geom_point(data = \(x) x[ilcTip,], color = "black")+
  geom_point(data = \(x) x[ilcTip,], color = "blue", shape = 1, size = 5)+
  geom_point(data = \(x) x[bp, ], color = "red", shape = as.factor(names(bp)))+
  geom_point(data = \(x) x[names(bp) |> as.numeric(),], color = "black", shape = as.factor(names(bp)) )+
  theme_minimal()

medoidsDM <- aggregate(dm@eigenvectors |> as.data.frame(), by = list(id = s$orig.ident |> as.factor()), median)
row.names(medoidsDM) <- medoidsDM$id
medoidsDM <- medoidsDM[,-1]

rootToMedoid <- distMV(m = dm@eigenvectors[bp, 1:5], v = medoidsDM[1,1:5])

ilcpRoot <- bp[rootToMedoid |> which.min()]

ggplot(data = dm@eigenvectors |> as.data.frame(), aes(x = DC1, y = DC2)) +
  geom_point(aes(colour = s$orig.ident), size = 0.2, alpha = 0.3)+
  geom_point(data = \(x) x[ilcTip,], color = "black")+
  geom_point(data = \(x) x[ilcTip,], color = "blue", shape = 1, size = 5)+
  geom_point(data = \(x) x[bp, ], color = "red", shape = as.factor(names(bp)))+
  geom_point(data = \(x) x[names(bp) |> as.numeric(),], color = "black", shape = as.factor(names(bp)) )+
  geom_point(data = medoidsDM[1, 1:2], color = "green")+
  geom_point(data = \(x) x[ilcpRoot,], color = "green", shape = 1, size = 5)+
  theme_minimal()

ilcBranch <- dptm[ilcTip, ] <= dptm[ilcTip, ilcpRoot] 

#plot(dm@eigenvectors[,1:2], col = ilcBranch+1, pch = 20)

plotly::plot_ly(data = as.data.frame(dm@eigenvectors),
        x = ~DC1, y = ~DC2, z = ~DC3,
        #color = ilcBranch,
        color = s$scDblFinder.class,
        #color = dptm[12723, ] < dptm[12723,9827],
        #colors = c("#00007F", "blue", "#007FFF", "cyan", "#7FFF7F", "yellow", "#FF7F00", "red", "#7F0000"),
        colors = c("grey", "red"),
        alpha = 0.5,
        size = 0.1
)

#looks very ugly

#we can refine branch selection further
#we identified the the branching point closest to the most undifferentiated sample
#we know what tips of three branches that define that branching point
#we can further refine root point selection by identifying branching points for each of these branches 

tipsToGetRoots <- ilcBranches$tips[ilcBranches$tips$tip2 == names(ilcpRoot),] |> as.integer()
rootBranches <- lapply(seq_along(tipsToGetRoots), \(x) branchcut2(dpt_mat = dptm, tips = tipsToGetRoots, b = x, w_width = 0.05) )

ilcpRoots <- sapply(rootBranches, \(x) x$brPoint)

ilcpRootMean <- dm@eigenvectors[ilcpRoots, 1:3] |> apply(2, mean) 

ilcpRootNew <- distMV(m = dm@eigenvectors[, 1:3], v = ilcpRootMean) |> which.min() #the closest point to the mean of the three branching points

ggplot(data = dm@eigenvectors |> as.data.frame(), aes(x = DC1, y = DC2)) +
  geom_point(aes(colour = s$orig.ident), size = 0.2, alpha = 0.3)+
  geom_point(data = \(x) x[tipsToGetRoots, ], color = "black")+ #tips of branches used to identify root points
  geom_point(data = \(x) x[sapply(rootBranches, \(x) x$brPoint), ], color = "red")+ #root points
  geom_point(aes(x = ilcpRootMean[1], y = ilcpRootMean[2]),color = "green")+ #root points mean
  geom_point(data = \(x) x[ilcpRootNew, ], color = "blue") #nearest point to the mean

#ilcBranchInfo <- getSmthBranch(dpt = dptm, root = ilcpRootNew, tip = ilcTip, dm = s@reductions$dm@cell.embeddings[,1:5], nDCs = 5, span = 0.2, width = 60)
ilcBranchInfo <- getSmthBranch(dpt = dptm, root = ilcpRootNew, tip = ilcTip, dm = dm@eigenvectors, nDCs = 5, span = 0.3, width = 200,  family = "symmetric")
branchList <- lapply(tips, \(x) getSmthBranch(dpt = dptm, root = ilcpRootNew, tip = x, dm = dm@eigenvectors, nDCs = 5, span = 0.3, width = 200, family = "symmetric"))


ggplot(data = s@reductions$dm@cell.embeddings[,1:5] |> as.data.frame(), aes(x = dm_1, y = dm_2)) +
  geom_point(aes(colour = rownames(dptm) %in% ilcBranchInfo$ids), size = 0.2, alpha = 0.3, show.legend = F)+
  geom_point(data = \(x) x[tipsToGetRoots, ], color = "black")+
  geom_point(data = \(x) x[sapply(rootBranches, \(x) x$brPoint), ], color = "red")+
  geom_point(aes(x = ilcpRootMean[1], y = ilcpRootMean[2]),color = "green")+
  geom_point(data = \(x) x[ilcpRootNew, ], color = "blue")+
  geom_point(data = ilcBranchInfo$fit |> as.data.frame(), aes(x = DC1, y = DC2), colour = "magenta", size = 0.3)

s[["ilc_branch"]] <- colnames(s) %in% ilcBranchInfo$ids
DimPlot(s, group.by = "ilc_branch")

lapply(branchList, \(y) {
  plt <- ggplot(data = s@reductions$dm@cell.embeddings[,1:5] |> as.data.frame(), aes(x = dm_1, y = dm_2)) +
    geom_point(aes(colour = rownames(dptm) %in% y$ids), size = 0.2, alpha = 0.3, show.legend = F)+
    geom_point(data = \(x) x[tipsToGetRoots, ], color = "black")+
    geom_point(data = \(x) x[sapply(rootBranches, \(x) x$brPoint), ], color = "red")+
    geom_point(aes(x = ilcpRootMean[1], y = ilcpRootMean[2]),color = "green")+
    geom_point(data = \(x) x[ilcpRootNew, ], color = "blue")+
    geom_point(data = y$fit |> as.data.frame(), aes(x = DC1, y = DC2), colour = "magenta", size = 0.3)
  print(plt)
})


# branches <- sapply(branchList, \(x) colnames(s) %in% x$ids)
# colnames(branches) <- paste0("branch_", colnames(branches))

roughBr <- lapply(tips, \(x) findBranchesRough(dpt = dptm, root = ilcpRootNew, tip = x, dm = dm@eigenvectors, beta = 4))
branches <- sapply(roughBr, \(x) colnames(s) %in% x)
colnames(branches) <- paste0("branch_", colnames(branches))
branches[rowSums(branches) > 1, ] <- F
branches <- sweep(branches, 2, 1:5, "*")
branches <- rowSums(branches)

s <- AddMetaData(object = s, metadata = branches, col.name = "branches")
s[["pt"]] <- dptm[ilcpRootNew,]


s_ilc <-  subset(s, ilc_branch)
Y <- GetAssayData(object = s_ilc, layer = "counts")
Y <- Y[rowSums(Y) > 500, ]
Y <- Y[row.names(Y) %in% VariableFeatures(s_ilc), ]

tradeSeq::evaluateK(counts = Y, pseudotime = s_ilc$pt, cellWeights = rep(1, times = ncol(s_ilc)),
          k=3:10, nGenes = 100, verbose = FALSE, plot = TRUE)

ptGAM <- fitGAM(counts = Y, pseudotime = s_ilc$pt, cellWeights = rep(1, times = ncol(s_ilc)), 
                nknots = 9, parallel = T, BPPARAM = BiocParallel::MulticoreParam(workers = 7), sce=FALSE)


hitsPt <- associationTest(ptGAM)
fitP <- getSmootherPvalues(ptGAM)
hitsPt <- cbind(hitsPt, fitP = fitP[,1])

# hitsPtf <- subset(hitsPt, waldStat > 1300 & fitP <=0)
hitsPtf <- subset(hitsPt, waldStat > 1500 & fitP <=0)

hitsSE <- startVsEndTest(ptGAM)
hitsSE <- hitsSE[rownames(hitsPtf),]
hitsSE <- sort_by(hitsSE, ~logFClineage1)


msigdf <- msigdbr::msigdbr(species = "Mus musculus")
ilcSig <- msigdf$gene_symbol[msigdf$gs_name == "WP_DEVELOPMENT_AND_HETEROGENEITY_OF_THE_ILC_FAMILY"]
s <- AddModuleScore(object = s, features = list(ilcSigModule = ilcSig))
s$ilcSigModule <- s$Cluster1
s$Cluster1 <- NULL

saveRDS(s, "rds/s.RDS")
