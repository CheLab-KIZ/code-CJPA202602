library(ggplot2)
library(tidyverse)
library(zoo)
library(purrr)
library(ggtext)


# Step 1: 载入数据 ------------------------------------------------------------
in_situ <- read.csv('../BGB_Work/Amphibian/BSM_14/in_situ_transition_data.csv')

# 定义亚洲区域
region_asia <- c("A", "B", "C", "D", "H", "I", "J", "P", "S", "T")


# 数据筛选函数（从代码1移植）
filter_tail_low_sim <- function(data, sim_th = 0) {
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
    summarise(
      event_value = sum(event_count, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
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

# 平滑处理函数
smooth_data <- function(df, window_size = 5) {
  df_smooth <- df %>%
    group_by(region, type) %>%
    arrange(time_bin) %>%
    mutate(
      Median_smooth = rollapply(Median, width = window_size, FUN = mean, 
                                align = "center", partial = TRUE,
                                fill = NA, na.rm = TRUE)
      # LowQ_smooth = rollapply(LowQ, width = window_size, FUN = mean, 
      #                         align = "center", fill = NA, na.rm = TRUE),
      # UppQ_smooth = rollapply(UppQ, width = window_size, FUN = mean, 
                              # align = "center", fill = NA, na.rm = TRUE)
    ) %>%
    ungroup()
  
  return(df_smooth)
}

# 处理所有区域的数据
all_regions_results <- map_dfr(region_asia, ~process_single_region(.x, sim_th = 0))
# 先平滑
all_regions_results <- smooth_data(all_regions_results, window_size=5)
# 再Log
all_regions_results$Median_smooth_log <- log(all_regions_results$Median_smooth)



# 保存用于绘制Qgraph
write_csv(all_regions_results, 'Asia_in_situ_dispersal_sim0.csv')


# Step 2: 创建颜色和样式映射 -------------------------------------------------

region_colors <- setNames(
  c('#D1D1D1', '#0D47A1', '#2E7D32', '#66BB6A', '#A5D6A7',  
    '#00441B', '#E0E0E0', '#1976D2', '#64B5F6', '#BBDEFB'),
  region_asia)


# 区域全名映射
region_full_names <- c(
  "A" = "India",                    
  "B" = "Borneo",                   
  "C" = "Southern China",           
  "D" = "Hengduan Mountains",       
  "H" = "Himalaya",                 
  "I" = "Indochina",                
  "J" = "Japan",                    
  "P" = "Philippines",              
  "S" = "Sumatra-Java",             
  "T" = "Thai-Malay"                
)


# Step 3: 修改绘图函数 - 将所有区域合并在一张图上 -----------------------------

create_combined_plot <- function(data, 
                                 region_names = region_full_names,
                                 region_order = region_asia,
                                 is_smoothed = TRUE) {
  
  # 转换区域列为因子以控制顺序和标签
  data <- data %>%
    mutate(
      region = factor(region, 
                      levels = region_order,
                      labels = region_names[region_order])
    )
  
  # 选择y轴变量
  if (is_smoothed) {
    y_var <- "Median_smooth_log"
    ymin_var <- "LowQ_smooth"
    ymax_var <- "UppQ_smooth"
  } else {
    # y_var <- "Median"
    y_var <- "Median_smooth"
    ymin_var <- "LowQ"
    ymax_var <- "UppQ"
  }
  
  # 只保留In_situ数据
  plot_data <- data %>% 
    filter(type == "In_situ") %>%  # 只保留In_situ类型
    filter(!is.na(.data[[y_var]]))
  
  # 计算全局X轴范围
  x_min <- min(plot_data$time_bin, na.rm = TRUE)
  # x_max <- max(plot_data$time_bin, na.rm = TRUE)
  # 对齐Fig. 2C设置45Ma
  x_max <- 45
  x_breaks <- seq(0, ceiling(x_max/10)*10, by = 5)
  
  # 计算Y轴范围（留出一些空间给图例）
  global_y_max <- max(plot_data[[y_var]], na.rm = TRUE) * 1.2
  # global_y_max <- 4.2
  global_y_min <- 0
  
  # 创建颜色映射
  region_colors_factor <- region_colors
  names(region_colors_factor) <- region_names[names(region_colors)]
  
  # 创建主图 - 将所有区域绘制在同一张图上
  p <- ggplot() +
    # 1. 首先绘制所有区域的置信区间
    # geom_ribbon(
    #   data = plot_data,
    #   aes(x = time_bin, ymin = .data[[ymin_var]], ymax = .data[[ymax_var]],
    #       fill = region),
    #   alpha = 0.15, color = NA
    # ) +
    # 2. 绘制所有区域的线条
    geom_line(
      data = plot_data,
      aes(x = time_bin, y = .data[[y_var]], color = region),
      linewidth = 0.5,
      alpha = 1
    ) +
    # 3. 颜色映射
    scale_color_manual(
      name = "Region",
      values = region_colors_factor,
      labels = region_names[region_order]
    ) +
    # 4. 填充映射
    scale_fill_manual(
      name = "Region",
      values = region_colors_factor,
      labels = region_names[region_order]
    ) +
    # 5. 线型映射
    # scale_linetype_manual(
    #   values = c("In_situ" = "solid"),
    #   name = "Event Type",
    #   labels = c("In_situ" = "In situ")
    # ) +
    # 6. 线宽映射
    # scale_linewidth_manual(values = c("In_situ" = 0.7), guide = "none") +
    # 7. X轴反向
    scale_x_reverse(
      limits = c(x_max, x_min), 
      breaks = x_breaks, 
      labels = x_breaks,
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    # 8. Y轴设置
    scale_y_continuous(
      limits = c(global_y_min, global_y_max),
      expand = expansion(mult = c(0, 0.05))
    ) +
    # 9. 图表标签
    labs(
      x = "Age (Ma)",
      # 使用 <i> 标签实现拉丁语斜体，用 / 代替 per 节省空间
      y = "Log (<i>in situ</i> speciation events per Myr)"
    ) +
    # 10. 主题设置
    theme_minimal(base_size = 10) +
    theme(
      # 关键修改：使用 element_markdown 来渲染 Y 轴标题中的斜体标签
      axis.title.y = ggtext::element_markdown(size = 10, face = "plain", margin = margin(r = 10)),
      # plot.title = element_text(hjust = 0.5, face = "plain", size = 14,
      #                           margin = margin(b = 8)),
      # plot.subtitle = element_text(hjust = 0.5, color = "gray40", size = 10,
                                   # margin = margin(b = 12)),
      axis.text.x = element_text(size = 8, color = "black"),
      axis.text.y = element_text(size = 8, color = "black"),
      axis.title.x = element_text(size = 10, face = "plain", 
                                  margin = margin(t = 10)),
      # axis.title.y = element_text(size = 10, face = "plain", 
      #                             margin = margin(r = 10)),
      axis.line.y = element_line(color = "black", linewidth = 0.5),
      axis.line.x = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.3),
      
      # 图例位置：左上方，在Asia标签下方 - 使用新的参数避免弃用警告
      legend.position = c(0.01, 0.98),    # 挪到更靠左上的位置
      legend.key.height = unit(0.4, "cm"), # 默认通常是 1.2 lines，改为 0.25cm 显著缩小
      # legend.position = c(0.1, 0.7),  # 新参数，替代legend.position
      legend.justification = c(0, 1),   # 对齐方式：左上方
      # 2. 关键：极度压缩纵向间距 (使用负值或零)
      legend.spacing.y = unit(-0.2, "cm"),
      legend.title = element_blank(),   # 移除图例标题
      legend.text = element_text(size = 8, color = "black",
                                 margin = margin(t = -2, b = -2)),  # 使用负的边距来压缩间距
      panel.grid.major = element_line(color = "gray92", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      panel.border = element_blank()
      # plot.margin = margin(15, 15, 15, 15)
    ) 
  return(p)
}

# Step 4: 生成和保存图形 -----------------------------------------------------

# 定义区域绘制顺序（可调整）
custom_order <- c("I", "H", "D", "C", "J", "A", "T", "S", "P", "B")
# 或者按地理顺序: custom_order <- c("C", "H", "D", "J", "I", "A", "B", "P", "S", "T")

# 4.1 绘制原始数据（所有区域在一张图上）
result_combined <- create_combined_plot(
  all_regions_results, 
  region_names = region_full_names,
  region_order = custom_order,
  is_smoothed = T
)

print(result_combined)


# 保存为PDF
ggsave(paste0('Fig. 2D.pdf'), 
       plot = result_combined,
       units = 'cm', 
       width = 9,  # 增加宽度以容纳图例
       height = 6.5,
       device = cairo_pdf,
       limitsize = FALSE)

