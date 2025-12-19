
library(multiClust)

matrix_normalization <- function(matrix){
  
        matrix_p_norm <- t(apply(matrix$pos, 1, nor.min.max))
        matrix_n_norm <- t(apply(matrix$neg, 1, nor.min.max))
        
        pos_max <- quantile(matrix_p_norm, 0.95)
        pos_min <- quantile(matrix_p_norm, 0.5)
        neg_max <- quantile(matrix_n_norm, 0.95)
        neg_min <- quantile(matrix_n_norm, 0.5)
        
        matrix_p_norm <- ifelse(matrix_p_norm >= pos_max, pos_max, matrix_p_norm)
        matrix_p_norm <- ifelse(matrix_p_norm <= pos_min,0, matrix_p_norm)
        matrix_n_norm <- ifelse(matrix_n_norm >= neg_max,neg_max, matrix_n_norm)
        matrix_n_norm <- ifelse(matrix_n_norm <= neg_min,0, matrix_n_norm)
        list(pos = matrix_p_norm, neg = matrix_n_norm)
}



value_to_colors <- function(nexus_matrix, pos_color, neg_color, saturation_adj = NULL, brightness_adj = NULL){
    
    pos.colors <- colorRampPalette(c("white", pos_color))(100)
    neg.colors <- colorRampPalette(c("white", neg_color))(100)
    
    pos_max <- max(nexus_matrix$pos)
    neg_max <- max(nexus_matrix$neg)
    
    matrix_pos_norm <- round(nexus_matrix$pos / max(nexus_matrix$pos), digits = 2)  * 100
    matrix_pos_norm[matrix_pos_norm == 0] <- 1
    matrix_neg_norm <- round(nexus_matrix$neg / max(nexus_matrix$neg), digits = 2) * 100
    matrix_neg_norm[matrix_neg_norm == 0] <- 1
    
    matrix_pos_colors <- pos.colors[as.vector(matrix_pos_norm)]
    matrix_neg_colors <- neg.colors[as.vector(matrix_neg_norm)]
    
    matrix_pos_rgb <-hex2RGB(matrix_pos_colors)
    matrix_neg_rgb <-hex2RGB(matrix_neg_colors)
    
    mixed_color_coord <- coords(as(mixcolor(0.5, matrix_pos_rgb, matrix_neg_rgb), "HLS"))
    
    scale_pos_coord <- coords(as(hex2RGB(pos.colors), "HLS"))
    scale_neg_coord <- coords(as(hex2RGB(neg.colors), "HLS"))
    
    if (!is.null(saturation_adj)){
        mixed_color_coord[, 3] <- pmin(1, mixed_color_coord[, 3] * saturation_adj)
        scale_pos_coord[, 3] <- pmin(1, scale_pos_coord[, 3] * saturation_adj)
        scale_neg_coord[, 3] <- pmin(1, scale_neg_coord[, 3] * saturation_adj)
    }
    
    if (!is.null(saturation_adj)){
        mixed_color_coord[, 2] <- pmin(1, mixed_color_coord[, 2] * brightness_adj)
        scale_pos_coord[, 2] <- pmin(1, scale_pos_coord[, 2] * brightness_adj)
        scale_neg_coord[, 2] <- pmin(1, scale_neg_coord[, 2] * brightness_adj)
    }
    
    mixed_color <- hex(HLS(mixed_color_coord))
    scale_pos <- hex(HLS(scale_pos_coord))
    scale_neg <- hex(HLS(scale_neg_coord))
    
    dat <- data.frame(genes = 1:nrow(nexus_matrix$pos),
    basepair = rep(1:ncol(nexus_matrix$pos), each = nrow(nexus_matrix$pos)),
    col = mixed_color)
    dat$genes <- factor(dat$genes, levels = rev(unique(dat$genes)))
    
    scale <- data.frame(type = rep(c("pos", "neg"), each = length(scale_pos)),
    breaks = 1:length(scale_pos),
    col = c(scale_pos, scale_neg))
    list(data=dat, scale = scale)
}



plot_heatmap <- function(data_list, title, xlab, ylab, vline){
  x <- ggplot(data_list$data, aes(x=basepair, y=genes)) + 
        geom_raster(aes(fill=col)) + 
        scale_fill_identity() + 
        ggtitle(title)+
        xlab(xlab) + ylab(ylab)+
        geom_vline(xintercept = vline, linetype = 2) +
        theme(axis.text.y = element_blank(),axis.ticks.y = element_blank())
  
  y <-  ggplot(data_list$scale, aes(x=breaks, y=type)) + 
        geom_raster(aes(fill=col)) + 
        scale_fill_identity() + 
        ggtitle("scale")+
        xlab("") + ylab("")+
        theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),
              axis.text.x = element_blank(),axis.ticks.x = element_blank(),
              axis.line.x = element_blank(),
              axis.line.y = element_blank())
  
  layout_matrix <- rbind(c(1,1, NA), c(1,1,2), c(1,1,NA))
  grid.arrange(x, y, layout_matrix = layout_matrix)
}



