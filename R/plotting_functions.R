# plotting functions
library(ggrastr)
library(ggplot2)
library(ggcube)


plotPT <- function(object, dpt, start, subset, gene, group.by, jitter = TRUE, jitter.width = 0.9, pt.size = 0.4, pt.alpha = 0.4, rasterise = F, dpi = 150){
  
  gene.exp <- GetAssayData(object, assay = "RNA", layer = "data")[gene, ]
  gene.exp.jitter <- gene.exp
  
  if (jitter) {
    gene.exp.jitter[gene.exp == 0] <- runif(sum(gene.exp == 0), min = -1*jitter.width, max = 0)
  }
  
  d <- data.frame(gene.pt = dpt[start,], 
                  gene.exp.jitter = gene.exp.jitter,
                  gene.exp = gene.exp,
                  grp = object[[group.by]]
                  )[subset, ]
  
  plt <- ggplot(data = d)+
    geom_point(aes(x = gene.pt, 
                   y = gene.exp.jitter, 
                   colour = d[ ,group.by]), 
               alpha = pt.alpha, 
               size = pt.size)+
    
    geom_rug(aes(x = gene.pt, 
                 y = gene.exp.jitter, 
                 colour = d[ ,group.by]), 
             sides = "bl", 
             alpha = 0.2, 
             length = unit(0.07, "npc"))+
    
    geom_line(aes(x = gene.pt, y = gene.exp), 
              colour = "grey20",
              stat = "smooth",
              method = "loess", 
              position = "identity", 
              se = F, 
              span = 0.6, 
              alpha = 0.7,
              size = 1, 
              linetype = 1,
              formula = y ~ x)+
    ggtitle(label = gene)+
    xlab("cell.pt")+
    ylab("log gene exp.")+
    scale_color_discrete(name = group.by)+
    scale_y_continuous(expand = c(0.2, -0.2))+
    scale_x_continuous(expand = c(0.2, -0.2))+
    guides(color = guide_legend(override.aes = list(size = 5, alpha = 1)))+
    theme_bw()
  
  if (isFALSE(rasterise)){
    return(plt)
  } else {
    stopifnot(any(rasterise %in% c("Point", "Line", "Rug", T)))
    if (isTRUE(rasterise)){
      rasterise <- "Point"
    }
    
    return(rasterise(plt, layers = as.list(rasterise), dpi = dpi))
  }
  
}


Feature3DPlot <- function(s, feature, reduction = "pca", dims = 1:3, ...){
  d <- slot(s, "reductions")[[reduction]]@cell.embeddings |> as.data.frame()
  d <- d[, dims]
  geneExp <- GetAssayData(object = s, assay = DefaultAssay(s), layer = "data")[feature, ]
  dimNames <- colnames(d)[dims]
  ggplot(data = d)+
    geom_point_3d(aes(x = d[, 1], y = d[, 2], z = d[, 3],colour = geneExp), size = 0.4, alpha = 0.5 ,ref_points = "points",
                  ref_faces = c("xmax", "ymin", "zmin"), ref_point_colour = "grey80", ref_point_alpha = 0.2)+
    coord_3d(roll = -80, zoom = 1)+
    ggtitle(feature)
}

Dim3DPlot <- function(s, group.by = "seurat_clusters", reduction = "pca", dims = 1:3, ref_point_colour = "grey80", ...){
  d <- slot(s, "reductions")[[reduction]]@cell.embeddings |> as.data.frame()
  d <- d[, dims]
  grp <- slot(s, "meta.data")[, group.by]
  dimNames <- colnames(d)[dims]
  ggplot(data = d)+
    geom_point_3d(aes(x = d[, 1], y = d[, 2], z = d[, 3],colour = as.factor(grp)), alpha = 0.5,size = 0.4, ref_points = "points",
                  ref_faces = c("xmax", "ymin", "zmin"), ref_point_colour = ref_point_colour, ref_point_alpha = 0.2)+
    coord_3d(roll = -80, zoom = 1)+
    ggtitle(group.by)
}


