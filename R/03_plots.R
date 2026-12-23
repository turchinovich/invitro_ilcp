#plots

#if you are in RStudio
paste0(dirname(rstudioapi::getSourceEditorContext()$path), "/../fig/") |> setwd()
#else
#wd_path <- "~/where_you_keep_stuff/invitro_ilcp"
#setwd(paste0(wd_path, "external/harley/"))


library(Seurat)
library(ggrastr)
library(ggplot2)
library(ggsankey)
library(patchwork)
library(grid)

source("../R/plotting_functions.R")

s <- readRDS("../rds/s.RDS")
s1 <- readRDS("../rds/s1.RDS")
s2 <- readRDS("../rds/s2.RDS")
s3 <- readRDS("../rds/s3.RDS")

FP_theme <- theme(#panel.grid.major = element_blank(),
                  #panel.grid.major = element_line(colour = "grey", linetype = "dotted", linewidth = 0.5),
                  panel.grid.major = element_line(colour = "grey90", linetype = "dotted" , linewidth = 0.5),
                  panel.grid.minor = element_blank(), 
                  panel.background = element_blank(), 
                  legend.position = "none", 
                  axis.title = element_blank(),
                  axis.text = element_text(size = 7),
                  #axis.text = element_blank(),
                  plot.title = element_text(size = 20, face = "bold.italic")
                  )

FeaturePlot(s, "Zbtb16", order = T, pt.size = 0.5, alpha = 0.4)+
  theme_minimal()+
  scale_colour_gradient(low = "grey80", high = "darkorchid4", limits = c(0, NA))+
  FP_theme

ilcpMarkers <- c("Itga4", "Zbtb16" ,"Pdcd1", "Tcf7", "Tox" ,"Thy1")

umaps <- lapply(ilcpMarkers, \(x) {
  plt <- FeaturePlot(s, x, order = T, pt.size = 0.5, alpha = 0.4)+
     theme_minimal()+
     scale_colour_gradient(low = "grey80", high = "darkorchid4", limits = c(0, NA))+
     FP_theme
  
  plt |> rasterise(dpi = 150, scale = 0.5)
})

pdf("fig1_genes.pdf", width = 8, height = 6)
wrap_plots(umaps, ncol = 3, guides = "collect") & theme(plot.title = element_text(size = 12, face = "bold.italic"), legend.position = "right", legend.ticks = element_blank(), legend.text = element_blank())
dev.off()

cols_list <- c("#7f7f7f",  "#D46D63", "#D53E4F", "#9E0142", "#66C2A5", "#3288BD", "#5E4FA2")
names(cols_list) <- s$sample_name |> as.factor() |> levels()
cols_list[["ILCpro_WT"]] <- "chartreuse4"
cols_list[["ILCpro_KO"]] <- "yellowgreen"
cols_list[["ALP"]] <- "chocolate1"
cols_list[["other"]] <- "grey70"


prettyNames <- gsub("D", "\u0394", names(cols_list)) |> gsub(pattern = "_", replacement = " ", x = _)
names(prettyNames) <- names(cols_list)
prettyNames["ILCpro_WT"] <- "Lin- Kit+ 2B4+ \n \u03B14\u03B27+ Tcf7-GFP+ Tcf7GFP/+"
prettyNames["ILCpro_KO"] <- "Lin- Kit+ 2B4+ \n \u03B14\u03B27+ Tcf7-GFP+ Tcf7GFP/GFP"

#DimPlot(s, group.by = "sample_name", shuffle = T) #ugly as always
#pdf("fig1_samples.pdf", width = 4, height = 4)
(DimPlot(s, group.by = "sample_name", shuffle = T, alpha = 0.5)+
  scale_color_manual(name = NULL, breaks = names(prettyNames), labels = prettyNames, values = cols_list, guide = guide_legend(override.aes = list(size = 8, fontface = "bold")), na.translate = F, drop = F)+
  theme_minimal()+
  FP_theme+theme(plot.title = element_blank(), legend.position = "right")) |> rasterise(dpi = 150, scale = 0.5)
ggsave("fig1_samples.pdf", width = 4, height = 3, device = cairo_pdf)
#dev.off()



s1$ilcs <- s1$sample_name
s1$ilcs[!(s1$sample_name %in% c("OP9D_1w", "OP9D_2w", "OP9D_3w", "ILCpro_KO", "ILCpro_WT"))] <- "other"

#pdf("fig2_samples.pdf", width = 5, height = 3)
fig2_samples <- (DimPlot(s1, reduction = "umap", group.by = "ilcs", shuffle = T, alpha = 0.5)+
  scale_color_manual(name = NULL, breaks = names(prettyNames), labels = prettyNames, values = cols_list, guide = guide_legend(override.aes = list(size = 8, fontface = "bold")), na.translate = F, drop = F)+
  theme_minimal()+
  FP_theme+theme(plot.title = element_blank(), legend.position = "right")) |> rasterise(dpi = 150, scale = 0.5)
fig2_samples
#dev.off()
ggsave("fig2_samples.pdf", width = 5, height = 3, device = cairo_pdf)


umaps_i <- lapply(ilcpMarkers, \(x) {
  plt <- FeaturePlot(s1, x, order = T, pt.size = 0.5, alpha = 0.4)+
    theme_minimal()+
    scale_colour_gradient(low = "grey80", high = "darkorchid4", limits = c(0, NA))+
    FP_theme
  
  plt |> rasterise(dpi = 150, scale = 0.5)
})

pdf("fig2_genes.pdf", width = 9, height = 6)
fig2_genes <- wrap_plots(umaps_i, ncol = 3, guides = "collect") & theme(plot.title = element_text(size = 12, face = "bold.italic"), legend.position = "right", legend.ticks = element_blank(), legend.text = element_blank())
fig2_genes
#ggsave("fig2_genes.pdf", width = 9, height = 6, device = cairo_pdf)
dev.off()


pdf("fig2_wp.pdf", width = 4, height = 3)
fig2_wp <- (FeaturePlot(s, "ilcSigModule", order = T, pt.size = 0.5, alpha = 0.4)+
  theme_minimal()+
  #scale_colour_gradient(low = "grey80", high = "darkorchid4")+
  scale_colour_viridis_c(option = "A")+
  ggtitle(label = "DEVELOPMENT AND HETEROGENEITY\nOF THE ILC FAMILY", subtitle = "module score")+
  FP_theme+theme(plot.title = element_text(size = 10), legend.position = "right")) |> rasterise(dpi = 150, scale = 0.5)
fig2_wp
dev.off()


(fig2_wp|fig2_samples) / fig2_genes
ggsave("fig2_comp.pdf", width = 12, height = 12, device = cairo_pdf)


#stacked bar graph for fig 2

tbl <- read.delim("../tsv/ad_tr_counts.tsv", header = T, sep = "\t")
colnames(tbl) <- c("file", "NK_ILC1", "ILC2", "ILC3", "total_DN", "sample")
tbl <- tbl[grep("si_ilcp", tbl$sample),]
tbl$other <- tbl$total_DN - rowSums(tbl[,2:4])

tblp <- tbl[, c(2,3,4,7)]/tbl$total_DN*100
tblp$sample <- tbl$sample
tblp <- reshape(data = tblp, direction = "long", idvar = "sample", varying = 1:4,times =  colnames(tblp)[1:4], v.names = "perc", timevar = "pop")
tblp$pop <- factor(tblp$pop, levels = c("NK_ILC1", "ILC2", "ILC3",  "other"))
d <- data.frame(perc = tapply(tblp$perc, INDEX = tblp$pop, FUN = "mean"),
                sd = tapply(tblp$perc, INDEX = tblp$pop, FUN = "sd"),
                pop = levels(tblp$pop) |> factor(levels = c("NK_ILC1", "ILC2", "ILC3",  "other"))
)

pts <- rev(tblp$perc) - rep(rev(d$perc), each = 5)+rep(cumsum(rev(d$perc)), each = 5)

histAdTr <- ggplot(data = d)+
  geom_bar(aes(x = "", y = perc, color = pop, fill = pop), alpha = 0.3 ,position = "stack", stat = "identity")+
  #geom_point(aes(y = d_eb$eb_means))+
  # geom_errorbar(data = d_sd, inherit.aes = F, aes(x = "", y = mean |> rev() |> cumsum(), 
  #                                                 ymax = mean |> rev() |> cumsum() + rev(ymax), 
  #                                                 ymin = mean |> rev() |> cumsum() + rev(ymin)), 
  #               width = 0.1)+
  ylab("% of CD3- CD19-")+xlab(NULL)+
  geom_jitter(data = data.frame(y= pts, pop = rev(tblp$pop)),aes(x = "", y = y, color = pop), size = 2, width = 0.15) +
  theme_minimal()+
  #scale_fill_discrete(name = NULL, guide = guide_legend(override.aes = list(size = 8, alpha = 1, face = "bold"))) +
  scale_fill_brewer(palette = "Set1", name = NULL, guide = guide_legend(override.aes = list(size = 8, alpha = 0.5, face = "bold")))+
  scale_color_brewer(palette = "Set1", guide = "none")+
  scale_y_continuous(breaks = seq(0, 10)*20 )+
  theme(panel.grid.major.x = element_blank(), axis.text.y = element_text(size = 9), axis.title.y = element_text(size = 10, face = "bold"))

histAdTr
ggsave("fig2_histAdTr.pdf", width = 3, height = 4, device = cairo_pdf)


#Figure 3


s2$ilcs <- s2$sample_name
s2$ilcs[!(s2$sample_name %in% c("OP9D_1w", "OP9D_2w", "OP9D_3w", "ILCpro_KO", "ILCpro_WT", "ALP"))] <- "other"
fig3_integ <- (DimPlot(s2, reduction = "umap", group.by = "sample_name", shuffle = T, alpha = 0.5)+
                   scale_color_manual(name = NULL, breaks = names(prettyNames), labels = prettyNames, values = cols_list, guide = guide_legend(override.aes = list(size = 8, fontface = "bold")), na.translate = F, drop = F)+
                   theme_minimal()+
                   FP_theme+theme(plot.title = element_blank(), legend.position = "right")) |> rasterise(dpi = 150, scale = 0.5)

ggsave(filename = "fig3_integ.pdf", plot = fig3_integ, width = 5, height = 3, device = cairo_pdf)

fig3_samples <- Dim3DPlot(s, "sample_name", reduction = "dm")+labs(x = "DC 1", y = "DC 2", z = "DC 3")+
  scale_color_manual(name = NULL, breaks = names(prettyNames), labels = prettyNames, values = cols_list, guide = guide_legend(override.aes = list(size = 6, fontface = "bold", alpha = 1)), na.translate = F, drop = F)+
  #scale_color_manual(values = cols_list, )+
  theme_minimal()+
  coord_3d(pitch = 0, roll = -100, yaw = -160, dist = 1.2)+
  theme(panel.grid.major = element_line(linetype = "solid"), plot.title = element_blank(), axis.text = element_blank())

ggsave("fig3_samples.pdf", plot = fig3_samples |> rasterise(dpi = 150, scale = 0.75), width = 9, height = 6, device = cairo_pdf)


# Dim3DPlot(s, group.by = "ilc_branch", reduction = "dm")+
#   labs(x = "DC 1", y = "DC 2", z = "DC 3")+
#   theme_minimal()+
#   coord_3d(pitch = 0, roll = -100, yaw = -160, dist = 1.2)+
#   theme(panel.grid.major = element_line(linetype = "solid"), plot.title = element_blank())

branch_cols <- c("grey50","violet","violetred4", "#DA3E4F","gold4", "#5E4FA2")

fig3_branches <- Dim3DPlot(s, "branches", reduction = "dm")+labs(x = "DC 1", y = "DC 2", z = "DC 3")+
  scale_color_manual(name = NULL, values = branch_cols, guide = guide_legend(override.aes = list(size = 6, fontface = "bold", alpha = 1)), na.translate = F, drop = F)+
  #scale_color_manual(values = cols_list, )+
  theme_minimal()+
  coord_3d(pitch = 0, roll = -100, yaw = -160, dist = 1.2)+
  theme(panel.grid.major = element_line(linetype = "solid"), plot.title = element_blank(), axis.text = element_blank())

ggsave("fig3_branches.pdf", plot = fig3_branches |> rasterise(dpi = 150, scale = 0.75), width = 9, height = 6, device = cairo_pdf)

#function to extract n top genes by p value from the DGE table
top_hits <- function(hits, n_top) {
  genes <- NULL
  for (i in levels(hits$cluster)) {
    tmp <- subset(hits, cluster == i & avg_log2FC > 0)
    tmp <- tmp[order(tmp$p_val_adj), ]
    tmp <- tmp[1:(n_top+2), ]
    tmp <- tmp[order(tmp$avg_log2FC, decreasing = T), ]
    tmp <- tmp[order(tmp$cluster), ]
    genes <- c(genes, tmp$gene[1:n_top])
  }
  genes
}

hits <- FindAllMarkers(subset(s, branches != 0), group.by = "branches", min.diff.pct = 0.2)

fig3_dotplot <- DotPlot(object = subset(s, branches != 0), features = top_hits(hits, 10), group.by = "branches", dot.scale = 4, cols = c("grey80", "darkorchid4"))+coord_flip()+
  theme_minimal()+labs(title = NULL, x = NULL, y = "Branch") +theme(legend.title = element_blank(), panel.grid.major = element_line(linetype = "dotted"))
ggsave(filename = "fig3_dotplot.pdf", width = 2.5, height = 7,plot = fig3_dotplot, device = cairo_pdf)


#fig 3 Sankey plot

fig3_sankey <- ggplot(data = s@meta.data |> make_long(sample_name, ilc_branch), aes(x = x, 
                                                                     next_x = next_x, 
                                                                     node = node, 
                                                                     next_node = next_node,
                                                                     fill = factor(node), 
                                                                     label = node))+
  geom_sankey(alpha = 0.8, width = 0.5, smooth = 5)+geom_sankey_text()+
  scale_x_discrete(labels = c("Sample name", "ILC branch"))+
  scale_fill_manual(values = c(cols_list, "TRUE" = "deepskyblue", "FALSE" = "deeppink"), guide = "none")+
  theme_sankey()+
  theme(axis.title.x = element_blank(), axis.text.x = element_text(size = 15))

ggsave(filename = "fig3_sankey.pdf", plot = fig3_sankey, device = cairo_pdf, width = 4, height = 6)

FeaturePlot(object = s, features = "pt", reduction = "dm")+scale_colour_viridis_c(option = "C")+lims(x = c(-0.035, 0.02), y = c(-0.025, 0.02))

ggplot(data = cbind(s@meta.data, dm@eigenvectors[, 1:3]))+
  geom_point(aes(x = DC1, y = DC2, colour = pt, alpha = ilc_branch, size = ilc_branch))+
  scale_colour_viridis_c(option = "C")+
  scale_size_discrete(range = c(0.05, 0.5))+
  scale_alpha_discrete(range = c(0.05, 1))+
  theme_minimal()




fig3_Tcf7 <- Feature3DPlot(s = s, feature = "Tcf7", reduction = "dm")+
  labs(x = "DC 1", y = "DC 2", z = "DC 3")+
  #scale_colour_gradient(low = "grey70", high = "darkorchid4", limits = c(0, NA))+
  #scale_colour_viridis_c(option = "D")+
  scale_colour_gradient(low = "grey70", high = "darkorchid4", limits = c(0, 2))+
  theme_minimal()+
  coord_3d(pitch = 0, roll = -100, yaw = -160, dist = 1.2)+
  theme(panel.grid.major = element_line(linetype = "solid"), plot.title = element_blank(), axis.text = element_blank(), legend.title = element_blank())
ggsave("fig3_Tcf7.pdf", plot = fig3_Tcf7 |> rasterise(dpi = 150, scale = 0.75), width = 9, height = 6, device = cairo_pdf)


fig3_pt <- ggplot(data = cbind(s@meta.data, dm@eigenvectors[, 1:3]))+
  geom_point_3d(aes(x = DC1, y = DC2, z = DC3, colour = pt, alpha = ilc_branch, size = ilc_branch), ref_points = "points",
                ref_faces = c("xmax", "ymin", "zmin"), ref_point_colour = "grey90", ref_point_alpha = 0.2)+
  scale_size_discrete(range = c(0.05, 0.5))+
  scale_alpha_discrete(range = c(0.05, 1))+
  scale_colour_viridis_c(option = "C")+
  theme_minimal()+
  coord_3d(pitch = 0, roll = -100, yaw = -160, dist = 1.2)+
  theme(panel.grid.major = element_line(linetype = "solid"), plot.title = element_blank(), axis.text = element_blank())

ggsave("fig3_pt.pdf", plot = fig3_pt |> rasterise(dpi = 150, scale = 0.75), width = 9, height = 6, device = cairo_pdf)

# 
# for (met in c("ward.D", "ward.D2", "single", "complete", "average", "mcquitty" , "median", "centroid")){
#   ptM <- s_ilc@assays$RNA$scale.data[rownames(hitsSE), order(s_ilc$pt)] |> scale(scale = T, center = T)
#   ptMd <- s_ilc@assays$RNA$scale.data[rownames(hitsSE), order(s_ilc$pt)] |> scale(scale = T, center = F) |> dist()
#   ptCl <- hclust(d = ptMd, method = met)
#   ptM <- ptM[order(cutree(ptCl, 4)), ]
#   pheatmap::pheatmap(mat = ptM,
#                      cluster_cols = F,
#                      cluster_rows = F,
#                      show_colnames = F, breaks = seq(-2, 2, length.out = 101), annotation_row = data.frame(cl = cutree(ptCl, 4)), main = met)
# }


ptM <- s_ilc@assays$RNA$scale.data[rownames(hitsSE), order(s_ilc$pt)] |> scale(scale = T, center = F)
ptMd <- ptM |> dist()

ptCl <- hclust(d = ptMd, method = "ward.D2")
ptM <- ptM[order(cutree(ptCl, 4)), ]

ptCols <- scales::viridis_pal(option = "C")(50)
names(ptCols) <- 1:50
ptColAnno <- data.frame(pt = cut(seq_len(ncol(ptM)), breaks = 50) |> as.numeric() |> as.factor(), row.names = colnames(ptM))


hmPT <- pheatmap::pheatmap(mat = ptM, 
                   cluster_cols = F, 
                   cluster_rows = F,
                   scale = "row",
                   show_colnames = F, 
                   breaks = seq(-1.5, 2, length.out = 101), 
                   annotation_row = data.frame(cl = cutree(ptCl, 4) |> as.factor()),
                   annotation_col = ptColAnno,
                   annotation_colors = list(
                     cl = c("1" = "salmon1", "2" = "#F23E4F", "3" = "violetred4", "4"= "#5E4FA2"),
                     pt = ptCols
                     ), 
                   annotation_legend = F,
                   silent = T, raster = T
                   )


png("fig3_heatmap.png", width = 4, height = 10, units = "in", res = 300)
grid.newpage()
grid.draw(hmPT)
dev.off()



#Fig4

d <- read.delim("../tsv/a4b7p_ly6cn_markers_FACS.txt")
d <- d[d$Sample. %in% c("Hox_Id2GFP.fcs", "OP9d HOX GFP ID2.fcs"), ]
colnames(d) <- gsub(pattern = "Lymphocytes.Single.Cells.Single.Cells.GFP..a4b7p_ly6cn.|....Freq..of.Parent",replacement = "" , colnames(d))
colnames(d) <- gsub(pattern = "\\.",replacement = "" , colnames(d))
d$Weeks <- 0:4
d <- reshape(data = d, direction = "long", idvar = "Weeks", varying = 2:11, times =  colnames(d)[2:11], v.names = "perc", timevar = "Marker")
d

plt <- ggplot(data = d)+
  geom_point(aes(x = Weeks * 7, y = perc, colour = Marker), size = 5, alpha = 0.7)+
  geom_line(aes(x = Weeks * 7, y = perc, colour = Marker), stat = "summary", linewidth = 1)+
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28))+
  scale_y_continuous(limits = c(0, NA))+
  facet_wrap(~Marker, scales = "free", ncol = 5)+ 
  scale_color_discrete(guide = "none")+
  theme_minimal() + 
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14), 
    strip.text.x.top = element_text(size = 16, face = "bold")
  ) +
  labs(x = "Time (days)",
       y = "%"
       #y = expression(paste("% ", alpha, "4", beta, "7", "^'+'", " Ly6c", "^'-'", " cells"))
  )

plt
ggsave(filename = "fig4_perc_FACS.pdf", plot = plt, device = cairo_pdf, width = 10, height = 3, scale = 2)



genes_pt <- c("Kit", "Gata3", "Il18r1", "Il7r", "Irf8", "Pdcd1", "Zbtb16", "Tcf7", "Thy1", "Tox")
d <- GetAssayData(s, assay = "RNA", layer = "data")[genes_pt, s$ilc_branch]
d <- rbind(d, pt = s$pt[s$ilc_branch])
d <- d |> t() |> as.data.frame()
d$cell <- rownames(d)
d <- reshape(data = d, direction = "long", idvar = "cell", varying = 1:10, times =  colnames(d)[1:10], v.names = "exp", timevar = "Gene")
d$Gene <- factor(d$Gene, levels = genes_pt)


plt <- ggplot(data = d)+
  geom_point(aes(x = sqrt(pt), y = exp), size = 0.2, alpha = 0.3, colour = "grey80")+
  geom_rug(aes(x = sqrt(pt), y = exp, colour = pt), sides = "b", alpha = 0.1, linewidth = 0.1)+
  scale_colour_viridis_c(option = "C", guide = "none")+
  ggnewscale::new_scale_color()+
  geom_smooth(aes(x = sqrt(pt), y = exp, colour = Gene), linewidth = 1, se = F, method = "gam", formula = y ~ s(x, bs = "tp"), )+
  scale_y_continuous(limits = c(0, NA))+
  geom_vline(xintercept = 0.875, colour = "grey40", linetype = "dashed")+
  facet_wrap(~Gene, scales = "free", ncol = 5)+ 
  scale_color_discrete(guide = "none")+
  theme_minimal() + 
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14), 
    strip.text.x.top = element_text(size = 16, face = "bold")
  ) +
  labs(x = "Sqrt(Pseudotime)",
       y = "norm. log(expr.)"
       #y = expression(paste("% ", alpha, "4", beta, "7", "^'+'", " Ly6c", "^'-'", " cells"))
  )

plt
plt <- plt |> rasterise(dpi = 150, scale = 1, layers = list("Point", "Rug"))
ggsave(filename = "fig4_pseudo.pdf", plot = plt, device = cairo_pdf, width = 10, height = 3, scale = 2)



genes_pt2 <- c("Itga4", "Itgb7", "Ly6c2")
d <- GetAssayData(s, assay = "RNA", layer = "data")[genes_pt2, s$ilc_branch]
d <- rbind(d, pt = s$pt[s$ilc_branch])
d <- d |> t() |> as.data.frame()
d$cell <- rownames(d)
d <- reshape(data = d, direction = "long", idvar = "cell", varying = 1:3, times =  colnames(d)[1:3], v.names = "exp", timevar = "Gene")


plt <- ggplot(data = d)+
  geom_point(aes(x = sqrt(pt), y = exp, colour = Gene), size = 0.2, alpha = 0.1)+
  scale_colour_discrete()+
  ggnewscale::new_scale_color()+
  geom_rug(aes(x = sqrt(pt), y = exp, colour = pt), sides = "b", alpha = 0.1, linewidth = 0.1)+
  scale_colour_viridis_c(option = "C", guide = "none")+
  ggnewscale::new_scale_color()+
  geom_smooth(aes(x = sqrt(pt), y = exp, colour = Gene), linewidth = 1, se = F, method = "gam", formula = y ~ s(x, bs = "tp"), )+
  scale_y_continuous(limits = c(0, NA))+
  geom_vline(xintercept = 0.875, colour = "grey40", linetype = "dashed")+
  #facet_wrap(~Gene, scales = "free", ncol = 5)+ 
  scale_color_discrete(palette = RColorBrewer::brewer.pal(name = "Set1", 3))+
  theme_minimal() + 
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14), 
    strip.text.x.top = element_text(size = 16, face = "bold")
  ) +
  labs(x = "Sqrt(Pseudotime)",
       y = "norm. log(expr.)"
       #y = expression(paste("% ", alpha, "4", beta, "7", "^'+'", " Ly6c", "^'-'", " cells"))
  )

plt
plt <- plt |> rasterise(dpi = 150, scale = 1, layers = list("Point", "Rug"))
ggsave(filename = "fig4_pseudo_refgenes.pdf", plot = plt, device = cairo_pdf, width = 4, height = 3, scale = 2)




#meta_m$ilcs <- factor(meta_m$ilcs,  levels = c("other", "OP9D_1w",  "OP9D_2w", "OP9D_3w", "ILCpro_WT", "ILCpro_KO"))
d <- s3@meta.data
d$sample_name <- factor(s3$sample_name,  levels = c("CTRL_0w", "OP9_1w", "OP9_2w", "OP9_3w", 
                                                   "OP9D_1w",  "OP9D_2w", "OP9D_3w", "ILCpro_WT", "ILCpro_KO"))

plt <- ggplot(data = d)+
  geom_jitter(aes(x = sample_name, y = pt_combined |> sqrt(), colour = sample_name), size = 0.3, alpha = 0.4)+
  coord_flip()+
  # scale_x_discrete(limits = rev, labels = prettyNames)+
  scale_x_discrete(limits = rev)+
  theme_minimal()+scale_colour_manual(values = cols_list, guide = "none")+
  xlab(NULL)+ylab("Sqrt(Pseudotime)")

plt <- plt |> rasterise(dpi = 150, scale = 1)
ggsave(filename = "fig4_pseudotime_integr.pdf", plot = plt, device = cairo_pdf, width = 4, height = 3, scale = 2)

#shows the evil of using Il7Ra as a pan-ILCp marker
ggplot(data = d)+
  geom_jitter(aes(x = sample_name, y = pt_combined |> sqrt(), colour = s3@assays$RNA$data["Il7r",]), size = 0.5, alpha = 0.4)+
  coord_flip()+
  scale_x_discrete(limits = rev)+
  scale_colour_gradient(low = "lightgrey", high = "blue", guide = "none")+
  theme_minimal()+
  xlab(NULL)+ylab("Pseudotime")

