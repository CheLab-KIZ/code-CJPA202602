library(qgraph)
library(tidyverse)
library(igraph)
# library(RColorBrewer)


# 统一设定sim_th 阈值
# my_sim <- 10
my_sim <- 0

# ========== 1. 统一定义与地理坐标 ==========
# 固定10个区域
region_asia <- c("A", "B", "C", "D", "H", "I", "J", "P", "S", "T")

# 定义每个区域的实际经纬度 (按regions顺序: 经度, 纬度)
geo_coords <- list(
  "A" = c(76.66, 16.38),   # 印度
  "B" = c(113.97, 0.78),   # 婆罗洲
  "C" = c(114.17, 29.42),  # 华南
  "D" = c(99.44, 29.84),   # 横断山脉
  "H" = c(87.36, 27.92),   # 喜马拉雅
  "I" = c(102.25, 17.27),  # 印度支那
  "J" = c(137.12, 35.56),  # 日本
  "P" = c(123.33, 11.64),  # 菲律宾
  "S" = c(103.80, -3.97),  # 苏门答腊-爪哇
  "T" = c(100.26, 6.86)    # 泰国-马来半岛
)

# 将地理坐标转换为图形布局坐标的函数
create_layout_from_geo <- function(geo_coords, regions) {
  lon_lat_matrix <- t(sapply(regions, function(r) geo_coords[[r]]))
  colnames(lon_lat_matrix) <- c("lon", "lat")
  
  normalize <- function(x) {
    (x - min(x)) / (max(x) - min(x)) * 2 - 1
  }
  
  layout_matrix <- matrix(NA, nrow = length(regions), ncol = 2)
  layout_matrix[, 1] <- normalize(lon_lat_matrix[, "lon"])
  layout_matrix[, 2] <- normalize(lon_lat_matrix[, "lat"])
  
  y_range <- range(layout_matrix[, 2])
  x_range <- range(layout_matrix[, 1])
  if ((y_range[2] - y_range[1]) < (x_range[2] - x_range[1]) * 0.5) {
    layout_matrix[, 2] <- layout_matrix[, 2] * 1.5
  }
  
  rownames(layout_matrix) <- regions
  colnames(layout_matrix) <- c("x", "y")
  return(layout_matrix)
}

# 创建固定的图形布局坐标
fixed_layout <- create_layout_from_geo(geo_coords, region_asia)


# ========== 2. 准备数据 ==========
#' 2.1 准备in_situ 数据。为控制 sim_th，这里全部重新计算
in_situ <- read.csv('../BGB_Work/Amphibian/BSM_14/in_situ_transition_data.csv')


# 数据筛选函数（从代码1移植）
filter_tail_low_sim <- function(data, sim_th = 10) {
  # 确保按时间从古至今排序
  data_sorted <- data %>% arrange(time_bin)
  
  # 从后往前扫描，找到最后一个 sim_count >= sim_th 的行索引
  last_valid_index <- which(rev(data_sorted$sim_count) >= sim_th)[1]
  
  if (is.na(last_valid_index)) {
    return(data_sorted[0, ])
  } else {
    forward_index <- nrow(data_sorted) - last_valid_index + 1
    filtered_data <- data_sorted[1:forward_index, ]
    return(filtered_data)
  }
}

# 数据处理函数（整合代码1的process_data逻辑）
process_region_data <- function(df, data_type, sim_th = 0) {
  if (nrow(df) == 0) {
    return(data.frame(
      time_bin = numeric(),
      Mean = numeric(),
      SD = numeric(),
      Median = numeric(),
      LowQ = numeric(),
      UppQ = numeric(),
      sim_count = numeric(),
      type = character(),
      stringsAsFactors = FALSE
    ))
  }
  
  max_time <- max(df$event_time, na.rm = TRUE)
  time_bins <- seq(0, ceiling(max_time), by = 1)
  
  df_processed <- df %>%
    mutate(
      time_bin = cut(event_time, breaks = time_bins, 
                     labels = head(time_bins, -1), 
                     include.lowest = TRUE, right = FALSE),
      time_bin = as.numeric(as.character(time_bin))
    )
  
  results <- df_processed %>%
    group_by(replicate, BSMreplicate, time_bin) %>%
    summarise(event_value = sum(event_count, na.rm = TRUE), .groups = 'drop') %>%
    # 【关键步骤】：使用 complete 补齐所有 100 次 BSM，缺失的填 0
    complete(replicate = 1, BSMreplicate = 1:100, time_bin = unique(time_bin), 
             fill = list(event_value = 0)) %>%
    group_by(time_bin) %>%
    summarise(
      Mean = mean(event_value, na.rm = TRUE),
      SD = sd(event_value, na.rm = TRUE),
      Median = quantile(event_value, 0.5, na.rm = TRUE),
      LowQ = quantile(event_value, 0.025, na.rm = TRUE),
      UppQ = quantile(event_value, 0.975, na.rm = TRUE),
      sim_count = n_distinct(paste(replicate, BSMreplicate)),
      .groups = 'drop'
    ) %>%
    mutate(type = data_type)
  
  # 应用筛选函数
  results_filtered <- filter_tail_low_sim(results, sim_th = sim_th)
  
  return(results_filtered)
}

# 处理单个区域的函数
process_single_region <- function(region_code, sim_th = 0) {
  # 筛选该区域的事件数据
  In_situ_region <- in_situ %>% filter(region == region_code)
  
  # 处理三种事件类型
  in_situ_results <- process_region_data(In_situ_region, "In_situ", sim_th)
  
  # 合并数据并添加区域标签
  region_results <- in_situ_results %>%
    mutate(region = region_code)
  
  return(region_results)
}

# 处理所有区域的数据
in_situ_results <- map_dfr(region_asia, ~process_single_region(.x, sim_th = my_sim))


# 根据时间点归类到时间段
in_situ_results <- in_situ_results %>%
  mutate(
    timeGroup = case_when(
      time_bin >= 23 & time_bin < 66 ~ "Paleogene",
      time_bin >= 5.3 & time_bin < 23 ~ "Miocene",
      time_bin >= 0 & time_bin < 5.3 ~ "Plio_Pleistocene"
    )
  )


# 计算每个区域在每个时间段的In-situ speciation事件数量
in_situ_counts <- in_situ_results %>%
  filter(type == "In_situ") %>%
  group_by(region, timeGroup) %>%
  summarise(total_in_situ = sum(Mean, na.rm = TRUE), .groups = 'drop') %>%
  # summarise(total_in_situ = sum(Median, na.rm = TRUE), .groups = 'drop') %>%
  # complete(region = region_asia, timeGroup = c("Paleogene", "Miocene", "Plio-Pleistocene"), 
  #          fill = list(total_in_situ = 0)) %>%
  spread(key = timeGroup, value = total_in_situ, fill = 0) %>%
  mutate(Total = Paleogene + Miocene + Plio_Pleistocene) %>%
  # 后续的扩散事件按前文的regions的字母顺序对应的
  arrange(region)

# sum(in_situ_counts$Total)


# 2.2 准备 Dispersal 的数据
dispersal <- read.csv('../BGB_Work/Amphibian/BSM_14/dispersal_transition_data.csv')


# 数据筛选函数
# filter_tail_low_sim <- function(data, sim_th = my_sim) {
#   data_sorted <- data %>% arrange(time_bin)
#   last_valid_index <- which(rev(data_sorted$sim_count) >= sim_th)[1]
#   
#   if (is.na(last_valid_index)) {
#     return(data_sorted[0, ])
#   } else {
#     forward_index <- nrow(data_sorted) - last_valid_index + 1
#     filtered_data <- data_sorted[1:forward_index, ]
#     return(filtered_data)
#   }
# }

# 处理区域组的迁入/迁出事件函数
process_pair_migration <- function(source, sink, sim_th = 10) {
  
  # 1. source 与 sink之间的扩散事件
  dispersal_temp <- dispersal %>% 
    filter(Source_New == source, Sink_new == sink)
  
  # 处理函数
  process_data <- function(df) {
    if (nrow(df) == 0) {
      return(data.frame(
        time_bin = numeric(),
        Mean = numeric(),
        SD = numeric(),
        Median = numeric(),
        LowQ = numeric(),
        UppQ = numeric(),
        sim_count = numeric(),
        Source = character(),
        Sink = character(),
        stringsAsFactors = FALSE
      ))
    }
    
    max_time <- max(df$event_time, na.rm = TRUE)
    time_bins <- seq(0, ceiling(max_time), by = 1)
    
    df_processed <- df %>%
      mutate(
        time_bin = cut(event_time, breaks = time_bins, 
                       labels = head(time_bins, -1), 
                       include.lowest = TRUE, right = FALSE),
        time_bin = as.numeric(as.character(time_bin))
      )
    
    # 按模拟和时间窗口汇总事件数
    results <- df_processed %>%
      group_by(replicate, BSMreplicate, time_bin) %>%
      summarise(event_value = sum(event_count, na.rm = TRUE), .groups = 'drop') %>%
      # 补全所有 100 次 BSM，没出现的填 0
      complete(replicate = 1, BSMreplicate = 1:100, time_bin = unique(time_bin), 
               fill = list(event_value = 0)) %>%
      group_by(time_bin) %>%
      summarise(
        Mean = mean(event_value, na.rm = TRUE),
        SD = sd(event_value, na.rm = TRUE),
        Median = quantile(event_value, 0.5, na.rm = TRUE),
        LowQ = quantile(event_value, 0.025, na.rm = TRUE),
        UppQ = quantile(event_value, 0.975, na.rm = TRUE),
        sim_count = n_distinct(paste(replicate, BSMreplicate)),
        .groups = 'drop'
      )
    # 添加Source和Sink
    results$Source <- source
    results$Sink <- sink
    
    
    # 应用筛选函数
    results_filtered <- filter_tail_low_sim(results, sim_th = sim_th)
    
    return(results_filtered)
  }
  
  # 处理两种事件
  dispersal_results <- process_data(dispersal_temp)
  
  return(dispersal_results)
}


# 生成region_asia中所有两两组合（有序对，排除相同区域）
region_pairs <- expand.grid(source = region_asia, sink = region_asia, stringsAsFactors = FALSE) %>%
  filter(source != sink)  # 排除源区域和汇区域相同的情况

# 处理所有区域对的扩散数据
migration_results_list <- list()

# 使用循环处理每个区域对
for (i in 1:nrow(region_pairs)) {
  source_region <- region_pairs$source[i]
  sink_region <- region_pairs$sink[i]
  
  # 调用处理函数
  result <- process_pair_migration(source_region, sink_region, sim_th = my_sim)
  
  # 如果结果不为空，添加到列表
  if (nrow(result) > 0) {
    migration_results_list[[i]] <- result
  }
}

# 合并所有结果
all_migration_results <- bind_rows(migration_results_list)
# write_csv(all_migration_results, 'all_migration_results.csv')

# 根据时间点归类到时间段
all_migration_results <- all_migration_results %>%
  mutate(
    timeGroup = case_when(
      time_bin >= 23 & time_bin < 66 ~ "Paleogene",
      time_bin >= 5.3 & time_bin < 23 ~ "Miocene",
      time_bin >= 0 & time_bin < 5.3 ~ "Plio_Pleistocene"
    )
  )

# sum(all_migration_results$Mean)


# 3. 转换qgraph格式 --------------------------------------------------------------
# 计算每个区域在每个时间段的In-situ speciation事件数量
dispersal_summary <- all_migration_results %>%
  group_by(Source, Sink, timeGroup) %>%
  summarise(dispersal_events = sum(Mean, na.rm = TRUE), .groups = 'drop')


head(dispersal_summary)


# 创建空的10x10矩阵作为模板
create_empty_matrix <- function() {
  matrix(0, nrow = length(region_asia), ncol = length(region_asia),
         dimnames = list(region_asia, region_asia))
}

# 初始化三个时期的矩阵
miocene_matrix <- create_empty_matrix()
paleogene_matrix <- create_empty_matrix()
plio_matrix <- create_empty_matrix()

# 填充扩散数据到对应的矩阵
fill_matrix <- function(matrix, period_data) {
  for (i in 1:nrow(period_data)) {
    source <- as.character(period_data$Source[i])
    sink <- as.character(period_data$Sink[i])
    value <- period_data$dispersal_events[i]
    
    matrix[source, sink] <- value
  }
  return(matrix)
}

# 分别处理三个时期
miocene_data <- dispersal_summary %>% filter(timeGroup == "Miocene")
paleogene_data <- dispersal_summary %>% filter(timeGroup == "Paleogene")
plio_data <- dispersal_summary %>% filter(timeGroup == "Plio_Pleistocene")

miocene_matrix <- fill_matrix(miocene_matrix, miocene_data)
paleogene_matrix <- fill_matrix(paleogene_matrix, paleogene_data)
plio_matrix <- fill_matrix(plio_matrix, plio_data)
# 对位相加获取Total
Total_matrix <- miocene_matrix + paleogene_matrix + plio_matrix

# 5. 用in_situ数据填充对角线
# in_situ 或 dispersal 都是按照 region_asia 中的顺序来的
diag(Total_matrix) <- in_situ_counts$Total
diag(paleogene_matrix) <- in_situ_counts$Paleogene
diag(miocene_matrix) <- in_situ_counts$Miocene
diag(plio_matrix) <- in_situ_counts$Plio_Pleistocene

# 写出结果
write.csv(as.data.frame(Total_matrix), 'Total_matrix.csv')
write.csv(as.data.frame(paleogene_matrix), 'paleogene_matrix.csv')
write.csv(as.data.frame(miocene_matrix), 'miocene_matrix.csv')
write.csv(as.data.frame(plio_matrix), 'plio_matrix.csv')

# 准备绘图模板
result_list <- list()
result_list[['Total']] <- Total_matrix
result_list[['Paleogene']] <- paleogene_matrix
result_list[['Miocene']] <- miocene_matrix
result_list[['Plio_Pleistocene']] <- plio_matrix

# 本地分化和扩散事件的最大值
max_in_situ <- max(diag(Total_matrix))
temp_max <- Total_matrix
diag(temp_max) <- NA
max_dispersal <- max(temp_max, na.rm = T)


qgraph_plot_simple <- function(mat_plot, period_name, 
                               max_in_situ_global, max_dispersal_global,
                               threshold = 5) {
  
  # 获取当前时期的In-situ speciation事件数量（对角线值）
  current_in_situ <- diag(mat_plot)
  
  # 创建用于绘图的矩阵副本，将对角线设为0
  mat_for_edges <- mat_plot
  diag(mat_for_edges) <- 0
  
  # 应用阈值过滤
  mat_thresholded <- mat_for_edges
  mat_thresholded[mat_thresholded < threshold] <- 0
  
  # 初始化所有边为灰色
  e.col <- matrix("#E0E0E0", nrow = nrow(mat_thresholded), ncol = ncol(mat_thresholded))
  
  # 找出区域"I"在矩阵中的索引
  i_index <- which(colnames(mat_plot) == "I")
  
  # 将所有从区域"I"出发或进入的连线设置特定颜色
  e.col[i_index, ] <- ifelse(mat_thresholded[i_index, ] > 0, "#D94801", e.col[i_index, ])
  e.col[, i_index] <- ifelse(mat_thresholded[, i_index] > 0, "#00441B", e.col[, i_index])
  
  # 明确获取区域 B 和 I 的索引
  # 假设 colnames(mat_plot) 是按 A, B, C... 排序的
  b_index <- which(colnames(mat_plot) == "B")
  i_index <- which(colnames(mat_plot) == "I")
  c_index <- which(colnames(mat_plot) == "C")
  
  # 准备标签颜色向量
  # 默认使用默认的深色 (#424242)，然后将 I 和 B 设为白色
  label_cols <- rep("#424242", length(colnames(mat_plot)))
  label_cols[i_index] <- "white"
  label_cols[b_index] <- "white"
  label_cols[c_index] <- "white"
  
  
  # 计算标准化后的节点大小
  if (max_in_situ_global > 0) {
    node_sizes <- 8 + (current_in_situ / max_in_situ_global) * 10  # 5-15范围
    node_sizes <- pmin(pmax(node_sizes, 8), 18)
  } else {
    node_sizes <- rep(8, length(current_in_situ))
  }
  
  cat(sprintf("时期: %s, 节点大小范围: %.2f-%.2f\n", 
              period_name, min(node_sizes), max(node_sizes)))
  

  # 准备节点颜色
  # 这里是按字母排序的
  node_colors <- c('#D1D1D1', '#0D47A1', '#2E7D32', '#66BB6A', '#A5D6A7',  
                   '#00441B', '#E0E0E0', '#1976D2', '#64B5F6', '#BBDEFB')
  
  # 简化参数调用
  qgraph(mat_thresholded,
         layout = fixed_layout,
         title = period_name,
         vsize = node_sizes,
         color = node_colors,
         labels = region_asia,
         label.prop = FALSE,
         label.color = label_cols,
         label.cex = 1,
         # edge.color = e.col,
         edge.color = adjustcolor(e.col, alpha.f = 0.8),
         # 下述三个参数控制跨区域的边宽
         weighted = TRUE,
         edge.width = 3,  # 基础边宽
         # edge.width = 1.5,  # 基础边宽
         maximum = max_dispersal_global*0.7, # 设置最大权重用于标准化
         asize = 4.2,
         # trans = F,
         curveAll = TRUE,
         directed = TRUE,
         fade = F
         )
}


# ========== 4. 生成2行2列的PDF ==========
pdf("Fig. 3_dispersal.pdf", width = 7.09, height = 7.09)

# 设置2行2列的布局
par(mfrow = c(2, 2), 
    mar = c(3, 3, 4, 3),
    cex.main = 0.9)

# 定义绘图顺序
plot_order <- c("Paleogene", "Miocene", "Plio_Pleistocene", "Total")
period_names <- c( "A  Paleogene (50-23 Ma)", "B  Miocene (23-5 Ma)", 
                   "C  Plio-Pleistocene (5-0 Ma)", "D  Total (50-0 Ma)")

# 绘制四个时期的图
for (i in 1:length(plot_order)) {
  period <- plot_order[i]
  period_name <- period_names[i]
  
  # 获取对应的矩阵
  mat_plot <- result_list[[period]]
  
  
  # 使用简化的绘图函数
  qgraph_plot_simple(
    mat_plot = mat_plot,
    period_name = period_name,
    max_in_situ_global = max_in_situ,
    max_dispersal_global = max_dispersal,
    threshold = 0.87  # 修改
  )
}

dev.off()

