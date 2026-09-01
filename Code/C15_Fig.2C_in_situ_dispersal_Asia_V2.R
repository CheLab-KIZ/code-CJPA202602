library(ggplot2)
library(tidyverse)
library(zoo)
library(ggtext)

# Step 1: 载入数据 ------------------------------------------------------------
dispersal <- read.csv('../BGB_Work/Amphibian/BSM_14/dispersal_transition_data.csv')
in_situ <- read.csv('../BGB_Work/Amphibian/BSM_14/in_situ_transition_data.csv')

# 定义亚洲区域
region_asia = c("A", "B", "C", "D", "H", "I", "J", "P", "S", "T")

# 1. 筛选出迁入和迁出亚洲区域的数据
Dispersal_asia <- dispersal %>%
  filter(Sink_new %in% region_asia, Source_New %in% region_asia)

# 2. 筛选出本地分化事件
In_situ_asia <- in_situ %>%
  filter(region %in% region_asia)


# Step 2: 准备数据 ------------------------------------------------------------


# 定义函数处理数据并生成统计结果
process_data <- function(df, data_type, region_col = NULL, sim_th=0) {
  max_time <- max(df$event_time, na.rm = TRUE)
  time_bins <- seq(0, ceiling(max_time), by = 1)
  
  df_processed <- df %>%
    mutate(
      time_bin = cut(event_time, breaks = time_bins, 
                     labels = head(time_bins, -1), 
                     include.lowest = TRUE, right = FALSE)
    ) %>%
    mutate(time_bin = as.numeric(as.character(time_bin)))
  
  if (!is.null(region_col)) {
    df_processed <- df_processed %>%
      filter(.data[[region_col]] %in% region_asia)
  }
  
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
    select(time_bin, Mean, SD, Median, LowQ, UppQ, sim_count) %>%
    mutate(type = data_type)
  
  # 应用筛选逻辑：从最古老时间点开始，移除sim_count首次出现且持续<10的行
  # 一旦遇到sim_count>=10，后续所有行都保留（无论sim_count如何）
  filter_tail_low_sim <- function(data, sim_inner = sim_th) {
    # 1. 确保按时间从古至今排序
    data_sorted <- data %>% arrange(time_bin)
    
    # 2. 从后往前扫描，找到最后一个 sim_count >= sim_inner 的行索引
    #    rev() 将向量反转，以便从最后一行开始检查
    last_valid_index <- which(rev(data_sorted$sim_count) >= sim_inner)[1]
    
    if (is.na(last_valid_index)) {
      # 情况A：没有任何一行的sim_count达标，返回空数据框
      cat("警告：所有时间点的模拟次数均小于阈值，将返回空数据框。\n")
      return(data_sorted[0, ])
    } else {
      # 由于是从后往前找的索引，需要转换为原始数据框的正向索引
      # 例如：总共60行，从后往前找到第3个有效，则正向索引是 60 - 3 + 1 = 58
      forward_index <- nrow(data_sorted) - last_valid_index + 1
      
      # 3. 保留从第1行到最后一个有效行的所有数据
      filtered_data <- data_sorted[1:forward_index, ]
      
      
      return(filtered_data)
    }
  }
  
  
  
  # 应用筛选函数
  results_filtered <- filter_tail_low_sim(results)
  
  return(results_filtered)
}

# 处理迁入、迁出和本地分化数据
Dispersal_results <- process_data(Dispersal_asia, "Dispersal", sim_th=0)
in_situ_results <- process_data(In_situ_asia, "In_situ", region_col = "region")

# 合并数据
combined_results <- bind_rows(Dispersal_results, in_situ_results)



# 平滑处理函数：字段名保持一致，且开启 partial = TRUE
smooth_data <- function(df, window_size = 5) {
  df <- df %>% arrange(type, time_bin)
  
  df_smooth <- df %>%
    group_by(type) %>%
    mutate(
      # 使用 Mean = ... 直接覆盖原字段，保持字段名一模一样
      # align = "center" 确保平滑中心对准当前时间点
      # partial = TRUE 确保在时间轴边缘（如 0-2 Ma）也能计算平均值，不会出现 NA
      Mean = rollapply(Mean, width = window_size, FUN = mean, 
                       align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      Median = rollapply(Median, width = window_size, FUN = mean, 
                         align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      LowQ = rollapply(LowQ, width = window_size, FUN = mean, 
                       align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      UppQ = rollapply(UppQ, width = window_size, FUN = mean, 
                       align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      SD = rollapply(SD, width = window_size, FUN = mean, 
                     align = "center", fill = NA, na.rm = TRUE, partial = TRUE)
    ) %>%
    ungroup()
  
  return(df_smooth)
}

# 应用函数
combined_results <- smooth_data(combined_results, window_size = 5)
write_csv(combined_results, 'combined_5Ma_smooth_events_results.csv')



# Step 3: 1Ma plot -------------------------------------------------------------------

# 设置配色方案（使用之前讨论的配色）
color_palette <- c(
  "In_situ" = "#5CA345",      # 迁入 - 绿色
  "Dispersal" = "#F28E2B"     # 迁出 - 橙色
)

# 设置X轴范围（根据你的数据时间范围调整）
x_min <- min(combined_results$time_bin, na.rm = TRUE)
# 对齐Fig. 2D的45Ma
# x_max <- max(combined_results$time_bin, na.rm = TRUE)
x_max <- 45
x_breaks <- seq(0, ceiling(x_max/10)*10, by = 5)  # 每5Ma一个刻度


# 计算标签的y位置（所有事件类型UppQ的最大值）
y_label_pos <- max(combined_results$UppQ, na.rm = TRUE)

# 创建时间序列阶梯图（使用原始数据）
nature_plot <- ggplot(combined_results, 
                      aes(x = time_bin, color = type, fill = type)) +
  # 1. 绘制置信区间区域（使用原始数据）
  geom_ribbon(aes(ymin = LowQ, ymax = UppQ), 
              alpha = 0.2, color = NA, show.legend = T) +
  # 2. 绘制中位数的阶梯线（使用原始数据）
  geom_line(aes(y = Median), 
            linewidth = 0.5, alpha = 0.85) +
  # 3. 绘制透明阶梯线以确保图形完整
  # geom_step(aes(y = Median),
  #           linewidth = 0.5,
  #           alpha = 0) +
  # 4. 设置配色方案
  # 1. 在 labels 中使用 HTML 斜体标签 <i>
  scale_color_manual(values = color_palette,
                     labels = c("Dispersal" = "Dispersal",
                                "In_situ" = "<i>In situ</i> speciation")) +
  scale_fill_manual(values = color_palette,
                    labels = c("Dispersal" = "Dispersal",
                               "In_situ" = "<i>In situ</i> speciation")) +
  
  # scale_color_manual(values = color_palette,
  #                    labels = c("Dispersal" = "Dispersal",
  #                               "In_situ" = "In situ speciation")) +
  # scale_fill_manual(values = color_palette,
  #                   labels = c("Dispersal" = "Dispersal",
  #                              "In_situ" = "In situ speciation")) +
  # 5. X轴反向（从古至今）
  scale_x_reverse(limits = c(x_max, x_min), 
                  breaks = x_breaks, 
                  labels = x_breaks) +
  # 6. 添加区域标签 - 使用annotate确保只绘制一次
  # annotate("text", x = x_max, y = y_label_pos,
  #          label = 'Asia',
  #          hjust = 0, vjust = 1,
  #          size = 4, color = "black", fontface = "bold") +
  # 7. 设置图表标签
  labs(
    x = "Age (Ma)",
    y = "Number of events per Myr",
    color = NULL,  # 移除图例标题
    fill = NULL    # 移除图例标题
  ) +
  # 8. Nature风格主题
  theme_minimal(base_size = 10) +
  theme(
    # 整体布局
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14,
                              margin = margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40", size = 10,
                                 margin = margin(b = 12)),
    plot.caption = element_text(hjust = 0.5, color = "gray50", size = 9,
                                margin = margin(t = 10)),
    plot.background = element_rect(fill = "white", color = NA),
    
    # 坐标轴样式
    axis.text.x = element_text(size = 8, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title.x = element_text(size = 10, face = "plain", 
                                margin = margin(t = 8)),
    axis.title.y = element_text(size = 10, face = "plain", 
                                margin = margin(r = 8)),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.3),
    
    # 图例位置：左上方，在Asia标签下方 - 使用新的参数避免弃用警告
    legend.position = c(0.1, 0.7),  # 新参数，替代legend.position
    legend.justification = c(0, 0.5),   # 对齐方式：左上方
    legend.title = element_blank(),   # 移除图例标题
    # 核心修正：必须加上这一行来解析 HTML 标签
    legend.text = ggtext::element_markdown(size = 8, color = "black"),
    
    # 核心修改：去除所有背景和边框
    legend.background = element_blank(),      # 去除图例整体背景
    legend.box.background = element_blank(),  # 去除图例外层边框
    legend.key = element_blank(),             # 去除图标（线条/方块）后面的灰色背景
    
    legend.margin = margin(6, 6, 6, 6),       # 适当收紧外边距
    legend.key.size = unit(0.6, "cm"),
    legend.key.width = unit(1, "cm"),
    
    # 网格线（Nature风格 - 淡灰色）
    panel.grid.major = element_line(color = "gray90", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    
    # 移除多余边框
    panel.border = element_blank()
  )

# 显示图形
print(nature_plot)

# 保存为高质量PDF
ggsave('Fig. 2C_1Ma_Smooth.pdf', 
       plot = nature_plot, 
       units = 'cm', 
       width = 9,
       height = 6.5,
       device = cairo_pdf)

