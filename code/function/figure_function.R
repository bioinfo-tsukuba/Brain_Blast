

SankeyArrow <- function(values, label, gap = 0.05, size = 4) {
  inputs <- values[1]
  outputs <- values[-1]
  labels <- paste0(label, "(", values, ")")
  labels <- c(labels[1], labels[length(labels)], labels[(length(labels) - 1) : 2])
  
  text_y <- 0.5
  text_x <- -0.32 - gap
  
  if (inputs != sum(outputs)) {
    stop("outputs != inputs")
  }
  
  op <- outputs / inputs
  op_bottom <- 1 - cumsum(outputs) / inputs
  op_top <- op_bottom + outputs / inputs
  
  x_inits <- c(0, cumsum(1.5 * op[-length(op)]))
  
  g <- ggplot() +
    geom_segment(aes(x = -0.4, y = 0, xend = -0.32, yend = 0.5)) +
    geom_segment(aes(x = -0.4, y = 1, xend = -0.32, yend = 0.5)) +
    geom_segment(aes(x = -0.2, y = 1, xend = -0.2, yend = 0), linetype = "dashed")
  
  for (i in length(op) : 1) {
    
    if (i == length(op)) {
      line1 <- data.frame(x = -0.4, y = 0, xend = x_inits[i], yend = 0)
      line2 <- data.frame(x = x_inits[i - 1], y = op_top[i], xend = x_inits[i], yend = op_top[i])
      
      line3 <- data.frame(x = x_inits[i], y = 0, xend = x_inits[i] + 0.08 * op[i], yend = op[i] / 2)
      line4 <- data.frame(x = x_inits[i], y = op_top[i], xend = x_inits[i] + 0.08 * op[i], yend = op[i] / 2)
      g <- g + 
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line1) + 
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line2) + 
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line3) + 
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line4)
      
      y_top <- op_top[i]
      text_y <- c(text_y, op[i] / 2)
      text_x <- c(text_x, x_inits[i] + 0.08 * op[i] + gap)
      
    } else {
      if (i == 1) {
        x_init <- -0.4
      } else {
        x_init <- x_inits[i - 1]
      }
      
      if (y_top < op_top[i] + op[i] / 2) {
        y_top <- op_top[i] + op[i] / 2
      } 
      
      small_circle <- data.frame(x = x_inits[i], 
                                 y = op_top[i], 
                                 xend = x_inits[i] + op[i] / 2, 
                                 yend = op_top[i] + op[i] / 2)
      large_circle <- data.frame(x = x_inits[i], 
                                 y = op_bottom[i],
                                 xend = x_inits[i] + op[i] * 3 / 2, 
                                 yend = op_top[i] + op[i] / 2)
      mid_line1 <- data.frame(x = x_inits[i] + op[i] * 3 / 2, 
                              y = op_top[i] + op[i] / 2,
                              xend = x_inits[i] + op[i] * 3 / 2, 
                              yend = y_top)
      mid_line2 <- data.frame(x = x_inits[i] + op[i] / 2, 
                              y = op_top[i] + op[i] / 2,
                              xend = x_inits[i] + op[i] / 2, 
                              yend = y_top)
      arrow_left1 <- data.frame(x = x_inits[i] + op[i] / 2, 
                                y = y_top,
                                xend = x_inits[i] + op[i] / 3, 
                                yend = y_top)
      arrow_left2 <- data.frame(x = x_inits[i] + op[i] / 3, 
                                y = y_top,
                                xend = x_inits[i] + op[i], 
                                yend = y_top + op[i] / 2)
      arrow_right1 <- data.frame(x = x_inits[i] + op[i] * 3 / 2, 
                                 y = y_top,
                                 xend = x_inits[i] + op[i] * 10 / 6, 
                                 yend = y_top)
      arrow_right2 <- data.frame(x = x_inits[i] + op[i] * 10 / 6, 
                                 y = y_top,
                                 xend = x_inits[i] + op[i], 
                                 yend = y_top + op[i] / 2)
      
      line1 <- data.frame(x = x_inits[i], 
                          y = op_top[i], 
                          xend = x_init, 
                          yend = op_top[i])
      
      g <- g +
        geom_curve(aes(x = x, y = y, xend = xend, yend = yend), small_circle) +
        geom_curve(aes(x = x, y = y, xend = xend, yend = yend), large_circle) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_left1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_left2) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_right1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_right2) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), mid_line1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), mid_line2)
      
      y_top <- y_top + op[i] / 2
      text_y <- c(text_y, y_top)
      text_x <- c(text_x, x_inits[i] + op[i] + gap)
    }
  }
  
  label_df <- data.frame(x = text_x, y = text_y, label = labels)
  
  g <- g + 
    geom_text(aes(x, y, label = label), label_df[1, ], hjust = 1, size = size) +
    geom_text(aes(x, y, label = label), label_df[2, ], hjust = 0, size = size) +
    geom_text(aes(x, y, label = label), label_df[-1 : -2, ], vjust = 0, hjust = 0, size = size)
  
  g <- g + coord_fixed(ratio = 1) + theme_void() +
    scale_x_continuous(limits = c(-1, label_df$x[2] + 0.6)) +
    scale_y_continuous(limits = c(0, 2))
  
  return(g)
}





GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, 
                           draw_group = function(self, data, ..., draw_quantiles = NULL) {
                             data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
                             grp <- data[1, "group"]
                             newdata <- plyr::arrange(transform(data, x = if (grp %% 2 == 1) xminv else xmaxv), if (grp %% 2 == 1) y else -y)
                             newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
                             newdata[c(1, nrow(newdata) - 1, nrow(newdata)), "x"] <- round(newdata[1, "x"])
                             
                             if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
                               stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <=
                                                                         1))
                               quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
                               aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
                               aesthetics$alpha <- rep(1, nrow(quantiles))
                               both <- cbind(quantiles, aesthetics)
                               quantile_grob <- GeomPath$draw_panel(both, ...)
                               ggplot2:::ggname("geom_split_violin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
                             }
                             else {
                               ggplot2:::ggname("geom_split_violin", GeomPolygon$draw_panel(newdata, ...))
                             }
                           })

geom_split_violin <- function(mapping = NULL, data = NULL, stat = "ydensity", position = "identity", ..., 
                              draw_quantiles = NULL, trim = TRUE, scale = "area", na.rm = FALSE, 
                              show.legend = NA, inherit.aes = TRUE) {
  layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin, 
        position = position, show.legend = show.legend, inherit.aes = inherit.aes, 
        params = list(trim = trim, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
}

