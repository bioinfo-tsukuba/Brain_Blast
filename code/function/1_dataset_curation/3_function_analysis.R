


get_graph <- function(ont, target_UBERONs, root_node = "UBERON:0000956") {
  node_edge_list <- get_target_ontology_graph(ont, target_UBERONs, root_node)
  
  target_nodes_df <- node_edge_list$target_UBERONs
  edges <- node_edge_list$Edge
  
  target_nodes_df$from <- ""
  target_nodes_df$to <- ""
  
  for (ID in target_nodes_df$ID) {
    if (ID != root_node) {
      from <- edges[edges$To_ID == ID, "From_ID"]
      
      while (!any(from %in% target_nodes_df$ID)) {
        from_ID <- from[1]
        from <- edges[edges$To_ID == from_ID, "From_ID"]
      }
      
      from <- from[from %in% target_nodes_df$ID][1]
    } else {
      from <- ID
    }
    
    target_nodes_df$from[target_nodes_df$ID == ID] <- from
    target_nodes_df$to[target_nodes_df$ID == ID] <- ID
  }
  
  return(target_nodes_df)
}


get_target_ontology_graph <- function(ont, target_UBERONs, root_node) {
  node_edge_list <- make_node_edge_list(ont)
  
  node_df <- node_edge_list$Node
  edge_df <- node_edge_list$Edge
  
  
  edges <- edge_df %>%
    select(from = From_ID, to = To_ID)
  
  # グラフ作成
  g <- graph_from_data_frame(edges, directed = TRUE)
  
  
  # root_node から到達可能なノード（自身含む）
  descendants <- subcomponent(g, root_node, mode = "out")
  
  # サブグラフ抽出
  g_sub <- induced_subgraph(g, vids = descendants)
  edges <- subset(edge_df, From_ID %in% V(g_sub)$name & To_ID %in% V(g_sub)$name)
  nodes <- subset(node_df, ID %in% V(g_sub)$name)
  
  uberons <- target_UBERONs[target_UBERONs %in% V(g_sub)$name]
  uberons_df <- data.frame(Count = as.numeric(sort(table(uberons))), ID = names(sort(table(uberons))))
  uberons_df$Label <- nodes$Label[match(uberons_df$ID, nodes$ID)]
  
  node_edge_list$Node <- nodes
  node_edge_list$Edge <- edges
  node_edge_list$target_UBERONs <- uberons_df
  
  return(node_edge_list)
}


make_node_edge_list <- function(ont, ontologyId = "UBERON") {
  class <- ont[["graphs"]][["nodes"]][[1]][["id"]]
  uberon_class <- class[grepl(ontologyId, class)]
  uberon_class <- paste0(paste0(ontologyId, ":"), unlist(lapply(strsplit(uberon_class, paste0(ontologyId, "_")), function(x) x[2])))
  
  label <- ont[["graphs"]][["nodes"]][[1]][["lbl"]]
  label <- label[grepl(ontologyId, class)]
  
  node_df <- data.frame(Label = label, ID = uberon_class)
  
  edge <- ont[["graphs"]][["edges"]][[1]][, 1:3]
  edge$sub <- paste0(paste0(ontologyId, ":"), unlist(lapply(strsplit(edge$sub, paste0(ontologyId, "_")), function(x) x[2])))
  edge$obj <- paste0(paste0(ontologyId, ":"), unlist(lapply(strsplit(edge$obj, paste0(ontologyId, "_")), function(x) x[2])))
  
  pred1 <- subset(relationship, Manual_check == "obj->sub")$pred
  pred2 <- subset(relationship, Manual_check == "sub->obj")$pred
  edge1 <- NULL
  edge2 <- NULL
  
  if (length(pred1) > 0) {
    edge1 <- subset(edge, pred %in% pred1)
    edge1 <- rbind(data.frame(From_ID = edge1$obj, To_ID = edge1$sub,
                              From_label = node_df$Label[match(edge1$obj, node_df$ID)],
                              To_label = node_df$Label[match(edge1$sub, node_df$ID)]))
  }
  if (length(pred2) > 0) {
    edge2 <- subset(edge, pred %in% pred2)
    edge2 <- rbind(data.frame(From_ID = edge2$sub, To_ID = edge2$obj,
                              From_label = node_df$Label[match(edge2$sub, node_df$ID)],
                              To_label = node_df$Label[match(edge2$obj, node_df$ID)]))
  }
  
  edge_df <- rbind(edge1, edge2)
  
  edge_df <- edge_df[order(edge_df$From_ID), ]
  node_df <- subset(node_df, ID %in% c(edge_df$To_ID, edge_df$From_ID))
  
  return(list(Node = node_df, Edge = edge_df))
}

