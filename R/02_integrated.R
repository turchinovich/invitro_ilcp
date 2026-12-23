#integrations
#if you are in RStudio
paste0(dirname(rstudioapi::getSourceEditorContext()$path), "/../external/harley/") |> setwd()
#else
#wd_path <- "~/where_you_keep_stuff/invitro_ilcp"
#setwd(paste0(wd_path, "external/harley/"))

#Harley et al, NI 2019
#data is in GSE113766

library(Seurat)
library(GEOquery)
library(ggplot2)

s <- readRDS("../../rds/s.RDS")

geo <- getGEO("GSE113766")[[1]]
anno <- pData(geo)

anno <- anno[, c(1, 2, 39:43)]
colnames(anno) <- gsub(":ch1", "", colnames(anno))

dir.create("data/")

for (sup1 in anno$supplementary_file_1){
  download.file(url = sup1, destfile = paste0("data/", basename(sup1)))
}

for (sup2 in anno$supplementary_file_2){
  download.file(url = sup2, destfile = paste0("data/", basename(sup2)))
}

for (sup3 in anno$supplementary_file_3){
  download.file(url = sup3, destfile = paste0("data/", basename(sup3)))
}

files <- list.files(path = "data/", pattern = ".gz")

for (file in files){
  R.utils::gunzip(paste0("data/", file))
}

files <- list.files(path = "data/", full.names = T)

sb_list <- list()

for (gsm in anno$geo_accession) {
  bc <- grep(pattern = paste0(gsm, ".+_barcodes.tsv"), x = files, value = T)
  ft <- grep(pattern = paste0(gsm, ".+_genes.tsv"), x = files, value = T)
  m <- grep(pattern = paste0(gsm, ".+_matrix.mtx"), x = files, value = T)
  sb_list[[gsm]] <- CreateSeuratObject(counts = ReadMtx(mtx = m, cells = bc, features = ft),
                                      project = gsm)
}


sb <- merge(sb_list[[1]], sb_list[2:3])
sb <- JoinLayers(sb)

sb <- NormalizeData(sb)
sb <- FindVariableFeatures(sb, nfeatures = 2000)
sb <- ScaleData(sb)
#VariableFeaturePlot(sb)



s.genes <- c("Mcm5", "Pcna", "Tyms", "Fen1", "Mcm2", "Mcm4", "Rrm1", "Ung", "Gins2", "Mcm6", "Cdca7", "Dtl", "Prim1", "Uhrf1", "Mlf1ip", "Hells", "Rfc2", "Rpa2", "Nasp", "Rad51ap1", "Gmnn", "Wdr76", "Slbp", "Ccne2", "Ubr7", "Pold3", "Msh2", "Atad2", "Rad51", "Rrm2", "Cdc45", "Cdc6", "Exo1", "Tipin", "Dscc1", "Blm", "Casp8ap2", "Usp1", "Clspn", "Pola1", "Chaf1b", "Brip1", "E2f8")
g2m.genes <- c("Hmgb2", "Cdk1", "Nusap1", "Ube2c", "Birc5", "Tpx2", "Top2a", "Ndc80", "Cks2", "Nuf2", "Cks1b", "Mki67", "Tmpo", "Cenpf", "Tacc3", "Fam64a", "Smc4", "Ccnb2", "Ckap2l", "Ckap2", "Aurkb", "Bub1", "Kif11", "Anp32e", "Tubb4b", "Gtse1", "Kif20b", "Hjurp", "Cdca3", "Hn1", "Cdc20", "Ttk", "Cdc25c", "Kif2c", "Rangap1", "Ncapd2", "Dlgap5", "Cdca2", "Cdca8", "Ect2", "Kif23", "Hmmr", "Aurka", "Psrc1", "Anln", "Lbr", "Ckap5", "Cenpe", "Ctcf", "Nek2", "G2e3", "Gas2l3", "Cbx5", "Cenpa")
sb <- CellCycleScoring(object = sb, s.features = s.genes, g2m.features = g2m.genes, set.ident = F, assay = "RNA")
sb[["perc_mt"]] <- PercentageFeatureSet(object = sb, pattern = "^mt-")
sb[["perc_rb"]] <- PercentageFeatureSet(object = sb, pattern = "Rp[sl]")
sb[["delta_cc"]] <- sb$S.Score-sb$G2M.Score


#QC faff, etc
#DimPlot(sb,label = T)
#FeatureScatter(sb,feature1 = "nCount_RNA", "nFeature_RNA", split.by = "orig.ident")
#FeatureScatter(sb,feature1 = "nCount_RNA", "perc_mt", split.by = "orig.ident")
#FeatureScatter(sb,feature1 = "nFeature_RNA", "perc_mt", split.by = "orig.ident")
#FeatureScatter(sb,feature1 = "perc_mt", "perc_rb", split.by = "orig.ident", group.by = "sample_name")
#FeatureScatter(sb,feature1 = "nCount_RNA", "perc_mt", split.by = "seurat_clusters")
#FeatureScatter(sb,feature1 = "nCount_RNA", "scDblFinder.score", split.by = "seurat_clusters")

sb <- subset(sb, subset = nCount_RNA > 1500 & nCount_RNA < 15000 & perc_mt < 2 & perc_mt > 0.5)

sb <- RunPCA(sb)

ElbowPlot(sb, 50)
sb <- RunUMAP(sb, 1:15)
sb <- FindNeighbors(sb, dims = 1:15)
sb <- FindClusters(sb)
DimPlot(sb, label = T)


sb <- subset(sb, !(seurat_clusters %in% c(11,12)))

sb <- FindVariableFeatures(sb, nfeatures = 2000)
sb <- ScaleData(sb)
sb <- RunPCA(sb)

sb <- RunUMAP(sb, 1:15)
sb <- FindNeighbors(sb, dims = 1:15)
sb <- FindClusters(sb)
DimPlot(sb, label = T)
sb$dataset <- "AB"

anno$title <- gsub(".sc", "", anno$title)
sb$sample_name <- anno[sb$orig.ident, "title"]

s1 <- merge(s, subset(sb, sample_name == "ILCpro_WT"))
s1 <- subset(s1, features = intersect(rownames(s), rownames(sb)))

s1 <- FindVariableFeatures(s1, nfeatures = 2000)
s1 <- JoinLayers(s1)

s1 <- ScaleData(s1)


s1 <- RunPCA(s1)
ElbowPlot(s1, 50)
s1 <- RunUMAP(s1, dims = 1:15)
DimPlot(s1, group.by = "orig.ident", label = T)

pcai <- batchelor::reducedMNN(s1@reductions$pca@cell.embeddings, batch = interaction(s1$dataset, s1$Phase)) #regressing out CC phase is not necessary but get rids of some CC "loops" on UMAP
#pcai <- batchelor::reducedMNN(s1@reductions$pca@cell.embeddings, batch = s1$dataset)
pcai <- pcai$corrected[, pcai$corrected |> apply(2, sd) |> order(decreasing = T)]
colnames(pcai) <- paste0("iPC_", 1:50)
s1[["pcai"]] <- CreateDimReducObject(embeddings = pcai, key = "iPC_")

s1 <- RunUMAP(s1, dims = 1:15, reduction = "pcai")
DimPlot(s1, group.by = "dataset")

saveRDS(s1, "../../rds/s1.RDS")

s2 <- merge(s, subset(sb, sample_name %in% c("ILCpro_WT", "ALP")))

s2 <- subset(s2, features = intersect(rownames(s), rownames(sb)))
#s2 <- JoinLayers(s2)
s2 <- FindVariableFeatures(s2, nfeatures = 2000)
s2 <- JoinLayers(s2)

s2 <- ScaleData(s2)


s2 <- RunPCA(s2)
ElbowPlot(s2, 50)
s2 <- RunUMAP(s2, dims = 1:15)
DimPlot(s2, group.by = "orig.ident", label = T)

pcai <- batchelor::reducedMNN(s2@reductions$pca@cell.embeddings, batch = interaction(s2$dataset, s2$Phase)) #regressing out CC phase is not necessary but get rids of some CC "loops" on UMAP


pcai <- pcai$corrected[, pcai$corrected |> apply(2, sd) |> order(decreasing = T)]
colnames(pcai) <- paste0("iPC_", 1:50)
s2[["pcai"]] <- CreateDimReducObject(embeddings = pcai, key = "iPC_")

s2 <- RunUMAP(s2, dims = 1:15, reduction = "pcai")
DimPlot(s2, group.by = "sample_name", shuffle = T)


saveRDS(s2, "../../rds/s2.RDS")



s3 <- merge(subset(s, s$ilc_branch), subset(sb, sample_name %in% c("ILCpro_WT", "ILCpro_KO")))

s3 <- subset(s3, features = intersect(rownames(s), rownames(sb)))
#s3 <- JoinLayers(s3)
s3 <- FindVariableFeatures(s3, nfeatures = 2000)
s3 <- JoinLayers(s3)

s3 <- ScaleData(s3)


s3 <- RunPCA(s3)
ElbowPlot(s3, 50)
s3 <- RunUMAP(s3, dims = 1:15)
DimPlot(s3, group.by = "orig.ident", label = T)

pcai <- batchelor::reducedMNN(s3@reductions$pca@cell.embeddings, batch = interaction(s3$dataset, s3$Phase)) #regressing out CC phase is not necessary but get rids of some CC "loops" on UMAP

pcai <- pcai$corrected[, pcai$corrected |> apply(2, sd) |> order(decreasing = T)]
colnames(pcai) <- paste0("iPC_", 1:50)
s3[["pcai"]] <- CreateDimReducObject(embeddings = pcai, key = "iPC_")

s3 <- RunUMAP(s3, dims = 1:15, reduction = "pcai")
DimPlot(s3, group.by = "sample_name", shuffle = T)

pca_predictor <- Embeddings(s3, reduction = "pcai")[s3$dataset == "GT", 1:15] |> as.data.frame()
dpt <- s3$pt[s3$dataset == "GT"]
form <-  paste0("s(", colnames(pca_predictor), ")", collapse = " + ")
form <- paste0("dpt ~ ", form)

pt_model <- mgcv::gam(formula = as.formula(form), data = pca_predictor, family = "gaussian")

pca_test <- Embeddings(s3, reduction = "pcai")[s3$dataset == "AB", 1:15] |> as.data.frame()
pt_predict <- predict(object = pt_model, newdata = pca_test)
s3[["pt_combined"]] <- c(dpt, pt_predict)


saveRDS(s3, "../../rds/s3.RDS")

