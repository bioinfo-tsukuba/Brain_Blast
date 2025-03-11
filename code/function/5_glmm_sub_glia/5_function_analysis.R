


GO_genes_jaccard_to_ricci_network <- function(ego, background.gene.pvalue = 0.01, highlight.gene.qvalue = 0.05,
                                              total_iteration = 500, initial_surgery_threshold = 0.4, dt = 0.1, surgery_step = 5) {
  ego <- ego@result
  ego <- subset(ego, pvalue < background.gene.pvalue)
  
  
  genes <- strsplit(ego$geneID, "/")
  
  jm <- matrix(0, nrow = length(genes), ncol = length(genes))
  for (i in 1:length(genes)) {
    for (j in 1:length(genes)) {
      if (i != j) {
        jm[i, j] <- length(intersect(genes[[i]], genes[[j]])) / length(unique(c(genes[[i]], genes[[j]])))
      }
    }
  }
  
  
  result <- communityDetection(jm, 
                               dt = dt, 
                               total_iteration = total_iteration, 
                               surgery_step = surgery_step, 
                               surgery_threshold = initial_surgery_threshold,
                               parallel = T)
  
  
  return(result)
}


# コミュニティ検出アルゴリズム
communityDetection <- function(adj, dt, total_iteration, surgery_step, surgery_threshold = 0.05, parallel = F) {
  set.seed(42)
  
  results <- list()
  results[["1"]] <- adj
  current_adj <- adj
  
  curv_result <- list()
  
  pb <- txtProgressBar(min = 1, max = total_iteration, style = 3, char = "=")
  
  for (i in seq_len(total_iteration)) {
    
    # 0. 進捗報告
    setTxtProgressBar(pb, i)
    
    
    # 1. 正規化
    norm_adj <- normalize_by_edge_num_and_node_sum(current_adj)
    
    
    # 2. グラフのリッチフロー（重みの変形）を 1 ステップ進める
    # 2-1. グラフのノード間のリッチ曲率を計算
    # リッチ曲率が負: 実際のノード間の距離の方が周辺ノードを含めた確率密度分布の輸送コストより小さいエッジ
    # 輸送コスト: 大きいとコミュニティを多く繋いでいる
    curv <- ricciCurv(norm_adj, parallel)
    curv_result[[i]] <- curv
    
    
    # 2-2. 正規化された隣接行列に対し、コミュニティ情報（リッチ曲率）を考慮した
    # 重みづけを時間発展的に行う
    next_adj <- norm_adj - dt * curv * norm_adj
    
    
    # 3. 一定ステップごとに手術を適用する
    # 曲率が負の時にsurgeryを行う
    # コミュニティが増えるごとにthresholdを半分にし（厳しくする）、グラフに元の情報を反映させる
    if (i != 1 & (i %% surgery_step) == 0 & sum(curv < 0) > 0) {
      next_adj <- surgery(next_adj, surgery_threshold)
      
      
      prev.commu.num <- community.num(norm_adj)
      next.commu.num <- community.num(next_adj)
      
      if (next.commu.num > prev.commu.num) {
        surgery_threshold <- surgery_threshold / 2
        cat("\nCommunity #:", next.commu.num)
        
        next_adj <- (next_adj > 0) * adj
      }
      
      results[[as.character(i)]] <- next_adj
    }
    
    current_adj <- next_adj
    
  }
  
  return(list(community = results, ricci_curvature = curv_result))
}


# 行列の正規化
normalize_by_edge_num_and_node_sum <- function(m) {
  # x!=0 であれば1、そうでなければ0 の行列を作る
  indicator <- ifelse(m == 0, 0, 1)
  
  # エッジの数 (非ゼロ要素数)
  e <- sum(indicator)
  
  # 行列要素の総和
  c <- sum(m)
  
  # 行列 m の各要素を (e/c) 倍
  m * (e / c)
}


# リッチ曲率の計算
ricciCurv <- function(norm_adj, parallel = T) {
  alpha <- 0.99 # あるノードのグラフ上の確率密度
  min_dist_adj <- minDist(norm_adj) # ノード間の最短距離行列
  min_dist_adj[!is.finite(min_dist_adj)] <- 0  # NaN や Inf を 0 に置き換え
  w_mat <- wasserstein(alpha, norm_adj, min_dist_adj, eps = 0.2, parallel = parallel) # 
  
  tmp <- (1.0 / (1.0 - alpha)) * (1.0 - (w_mat / min_dist_adj))
  tmp[!is.finite(tmp)] <- 0  # NaN や Inf を 0 に置き換え
  return(tmp)
}

# 最短距離行列の計算
minDist <- function(adj) {
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", weighted = TRUE)
  dist <- shortest.paths(g)  # igraph を使用
  return(dist)
}

# Wasserstein距離の計算
wasserstein <- function(alpha, norm_adj, min_dist_adj, eps, parallel = T) {
  n <- nrow(norm_adj)
  w <- matrix(0, n, n)
  
  
  # コスト関数を最短距離行列の1乗とした時のエントロピー正則化項
  k <- exp(-min_dist_adj / eps)
  
  
  # あるノードの周辺の確率密度
  node_prob_density <- function(x) {
    # 確率密度の正規化係数
    c <- sum(sapply(seq_len(n), function(x_prime) {
      if (norm_adj[x, x_prime] == 0) return(0)
      exp(-min_dist_adj[x, x_prime])
    }))
    
    # 確率密度の計算
    sapply(seq_len(n), function(x_prime) {
      if (x == x_prime) return(alpha)
      if (norm_adj[x, x_prime] == 0) return(0)
      (1 - alpha) * exp(-min_dist_adj[x, x_prime]) / c
    })
  }
  
  
  node_prob_list <- lapply(seq_len(n), node_prob_density)
  
  if (parallel) {
    cl <- makeCluster(8)
    registerDoParallel(cl)
    
    idx_pairs <- which(upper.tri(diag(n)), arr.ind = TRUE)  # 行列の上三角
    
    res <- foreach(l = 1:nrow(idx_pairs), 
                   .combine=rbind,
                   .export = c("sinkhorn")) %dopar% {
                     i <- idx_pairs[l, 1]
                     j <- idx_pairs[l, 2]
                     
                     
                     # ノードiからjへ確率密度分布を移動させる最小コストを計算
                     m_alpha <- node_prob_list[[i]] # ノードiにおける確率密度
                     m_beta  <- node_prob_list[[j]] # ノードjにおける確率密度
                     
                     
                     # 与えられた確率密度分布についてコストを計算
                     # 小さいコストを求める
                     P <- sinkhorn(m_alpha, m_beta, k)
                     cost <- sum(min_dist_adj * P, na.rm = TRUE)
                     c(i, j, cost)
                   }
    
    stopCluster(cl)
    
    w <- matrix(0, n, n)
    
    for (row_idx in seq_len(nrow(res))) {
      i <- res[row_idx, 1]
      j <- res[row_idx, 2]
      cost <- res[row_idx, 3]
      w[i, j] <- cost
      w[j, i] <- cost  # 対称にする
    }
    
  } else {
    
    for (i in 1:n) {
      for (j in 1:n) {
        if (i == j) {
        } else if (i > j) {
          w[i, j] <- w[j, i]  # 対称性を利用
        } else {
          
          # ノードiからjへ確率密度分布を移動させる最小コストを計算
          m_alpha <- node_prob_list[[i]] # ノードiにおける確率密度
          m_beta <- node_prob_list[[j]] # ノードjにおける確率密度
          
          # 与えられた確率密度分布についてコストを計算
          # 小さいコストを求める
          P <- sinkhorn(m_alpha, m_beta, k)
          w[i, j] <- sum(min_dist_adj * P, na.rm = TRUE)
        }
      }
    }
  }
  
  return(w)
}


# シュリンクホーンアルゴリズム
sinkhorn <- function(m_alpha, m_beta, k, delta = 1e-3) {
  v <- rep(1, length(m_beta))
  u <- m_alpha / (k %*% v)
  count <- 0
  
  repeat {
    v_new <- m_beta / (t(k) %*% u)
    u_new <- m_alpha / (k %*% v_new)
    
    if (sqrt(sum((v_new - v) ^ 2)) + sqrt(sum((u_new - u) ^ 2)) < delta) {
      break
    }
    
    u <- u_new
    v <- v_new
    
    count <- count + 1
    
    if (count > 1000) {
      break
    }
  }
  
  
  # カップリング行列P
  P <- diag(as.numeric(u)) %*% k %*% diag(as.numeric(v))
  return(P)
}



# 手術 (surgery)
surgery <- function(next_adj, threshold) {
  total <- sum(next_adj)
  threshold <- threshold * total
  
  # 行列の要素をソートして大きい順に累積し、閾値を超える最小の重み w_max を探す
  sorted_weights <- sort(as.vector(next_adj), decreasing = TRUE)
  cumsum_weights <- cumsum(sorted_weights)
  w_max <- sorted_weights[which(cumsum_weights >= threshold)[1]]
  
  # w_max 以上の重みを切断(=0にする)
  next_adj[next_adj >= w_max] <- 0
  
  return(next_adj)
}


community.num <- function(x) {
  g <- graph.adjacency(x, "undirected", weighted = T)
  
  laplacian_matrix <- graph.laplacian(g, normalized = FALSE)
  
  # 固有値を計算
  eigenvalues <- eigen(laplacian_matrix)$values
  num_connected_components <- sum(abs(eigenvalues) < 1e-10)
  
  return(num_connected_components)
}




create_edge_node_list <- function(result) {
  
  i <- last(names(result$community))
  mat <- result$community[[i]]
  
  
  pos.list <- list()
  velo <- c()
  linger <- 10
  
  pb <- txtProgressBar(min = 1, max = (length(result$community) + linger) * 10, style = 3, char = "=")
  
  for (i in 1 : ((length(result$community) + linger) * 10)) {
    # 0. 進捗報告
    setTxtProgressBar(pb, i)
    
    set.seed(42)
    if (i == 1) {
      g <- graph.adjacency(mat, "undirected", weighted = T)
      ps <- layout_with_fr(g)
      ps <- apply(ps, 2, scale) + matrix(rnorm(2 * nrow(mat), 0, 1), ncol = 2)
    } else {
      ps <- ps_new
    }
    
    # バネ埋め込み法の実行
    dt <- 0.1
    velocity <- springEmbed(mat, ps, dt = dt)
    
    ps_new <- ps + dt * velocity
    
    pos.list[[i]] <- ps_new
    velo <- c(velo, sqrt(sum(velocity^2)))
  }
  
  
  
  pos.list <- pos.list[10 * (1 : (length(result$community) + linger)) - 5]
  
  
  
  ### step 2 make graph data frame
  node.df <- data.frame(x = do.call(rbind, pos.list)[, 1],
                        y = do.call(rbind, pos.list)[, 2],
                        Iteration = rep(1:length(pos.list), each = nrow(mat)),
                        Node = rep(1:nrow(mat), length(pos.list)))
  
  edge.list <- lapply(1:length(result$community), function(i) {
    x <- result$community[[i]]
    x <- result$community[[1]] * (x > 0)
    ri <- names(result$community)[i]
    
    y <- result$ricci_curvature[[as.numeric(ri)]]
    cn <- community.num(x)
    en <- sum(x > 0)
    
    df <- data.frame(from = rep(1:nrow(x), ncol(x)),
                     to = rep(1:nrow(mat), each = ncol(mat)),
                     weight = matrix(x, ncol = 1),
                     RicciCurv = matrix(y, ncol = 1),
                     nCommunity = cn,
                     nEdge = en,
                     IterRicciFlow = ri)
    subset(df, weight != 0)
  })
  
  for (i in 1:linger) {
    edge.list[[1 + length(edge.list)]] <- edge.list[[length(edge.list)]]
  }
  edge.nums <- unlist(lapply(edge.list, nrow))
  Iteration <- rep(1:length(pos.list), edge.nums)
  edge.df <- do.call(rbind, edge.list)
  edge.df$Iteration <- Iteration
  
  edge.df$x <- node.df$x[match(paste0(edge.df$Iteration, "_", edge.df$from),
                               paste0(node.df$Iteration, "_", node.df$Node))]
  edge.df$y <- node.df$y[match(paste0(edge.df$Iteration, "_", edge.df$from),
                               paste0(node.df$Iteration, "_", node.df$Node))]
  edge.df$xend <- node.df$x[match(paste0(edge.df$Iteration, "_", edge.df$to),
                                  paste0(node.df$Iteration, "_", node.df$Node))]
  edge.df$yend <- node.df$y[match(paste0(edge.df$Iteration, "_", edge.df$to),
                                  paste0(node.df$Iteration, "_", node.df$Node))]
  
  return(node_df = node.df, edge_df = edge_df)
}


# ベクトルのノルムを1にする関数
normalize <- function(v) {
  norm <- sqrt(sum(v^2))
  if (norm == 0) return(v)
  return(v / norm)
}

# ユークリッド距離を計算する関数
distance <- function(p1, p2) {
  sqrt(sum((p1 - p2)^2))
}

# バネ埋め込み法によるグラフ描画
springEmbed <- function(adj, ps, g = 0.01, q = 0.1, k = 1.0, mu = 0.9, dt = 0.1, e = 0.1) {
  
  vs <- matrix(0, nrow = nrow(ps), ncol = ncol(ps))
  vs_new <- vs
  
  
  for (i in 1:nrow(ps)) {
    p <- ps[i, ]
    dv <- rep(0, ncol(ps))
    
    for (j in 1:nrow(ps)) {
      if (i != j) {
        p_prime <- ps[j, ]
        w <- adj[i, j]
        d <- distance(p, p_prime)
        
        f1 <- q / (d^2)
        f2 <- if (w == 0) 0 else -k * (d - w)
        f3 <- -g / (d^2)
        
        force <- (f1 + f2) * normalize(p - p_prime) + f3 * normalize(p)
        dv <- dv + force
      }
    }
    
    vs_new[i, ] <- mu * (vs[i, ] + dt * dv)
  }
  
  
  return(vs_new)
}



