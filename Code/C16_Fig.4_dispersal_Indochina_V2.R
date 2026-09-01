library(ggplot2)
library(tidyverse)
library(zoo)
library(purrr)

my_sim <- 0

# Step 1: 载入数据 ------------------------------------------------------------
dispersal <- read.csv('../BGB_Work/Amphibian/BSM_14/dispersal_transition_data.csv')

# 定义区域分组
region_asia <- c("A", "B", "C", "D", "H", "J", "P", "S", "T")

# 保持Northward和Southward两个分组
region_groups <- list(
  "Northward (C+D+H)" = c("C", "D", "H"),
  "Southward (T+S+B+P)" = c("T", "S", "B", "P")
)

# 数据筛选函数
filter_tail_low_sim <- function(data, sim_th = 10) {
  data_sorted <- data %>% arrange(time_bin)
  last_valid_index <- which(rev(data_sorted$sim_count) >= sim_th)[1]
  
  if (is.na(last_valid_index)) {
    return(data_sorted[0, ])
  } else {
    forward_index <- nrow(data_sorted) - last_valid_index + 1
    filtered_data <- data_sorted[1:forward_index, ]
    return(filtered_data)
  }
}

# 修改处理函数：将emigration和immigration合并为Dispersal事件类型
process_region_group_migration <- function(group_name, region_codes, sim_th = 10) {
  if (length(region_codes) == 0) {
    return(data.frame())
  }
  
  # 1. 从I到该区域组的迁出 (Emigration from Indochina to region group)
  emigration_from_I <- dispersal %>% 
    filter(Source_New == "I", Sink_new %in% region_codes)

  # 合并两个数据集为Dispersal
  all_dispersal <- bind_rows(
    emigration_from_I %>% mutate(event_category = "Dispersal"))
  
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
        event_type = character(),
        region_group = character(),
        event_direction = character(),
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
      mutate(
        event_type = "Dispersal",  # 统一为Dispersal
        region_group = group_name,
        event_direction = "Dispersal"
      )
    
    # 应用筛选函数
    results_filtered <- filter_tail_low_sim(results, sim_th = sim_th)
    
    return(results_filtered)
  }
  
  # 处理合并的Dispersal数据
  dispersal_results <- process_data(all_dispersal)
  
  return(dispersal_results)
}

# 处理所有区域组的数据
all_groups_results <- map2_dfr(
  names(region_groups), 
  region_groups, 
  ~process_region_group_migration(.x, .y, sim_th = my_sim)
)

write_csv(all_groups_results, 'Dispersal_Indochina.csv')


# 优化后的平滑处理函数
smooth_data <- function(df, window_size = 5) {
  # 如果数据框为空，直接返回
  if (nrow(df) == 0) return(df)
  
  df_smooth <- df %>%
    # 这里的 group_by 字段需根据你的输入数据调整，
    # 如果你的输入字段是 type，请改为 type；如果是 event_type，则保持
    group_by(across(any_of(c("type", "event_type", "region_group")))) %>%
    arrange(time_bin) %>%
    mutate(
      # 使用 partial = TRUE 允许在窗口边缘计算较小窗口的平均值
      # 覆盖原字段名，保持输出结构一致
      Mean = rollapply(Mean, width = window_size, FUN = mean, 
                       align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      
      Median = rollapply(Median, width = window_size, FUN = mean, 
                         align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      
      LowQ = rollapply(LowQ, width = window_size, FUN = mean, 
                       align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      
      UppQ = rollapply(UppQ, width = window_size, FUN = mean, 
                       align = "center", fill = NA, na.rm = TRUE, partial = TRUE),
      
      # SD 通常也建议平滑，以保证阴影范围的连贯性
      SD = rollapply(SD, width = window_size, FUN = mean, 
                     align = "center", fill = NA, na.rm = TRUE, partial = TRUE)
    ) %>%
    ungroup()
  
  return(df_smooth)
}

# Step 2: 定义绘图顺序和颜色 -------------------------------------------------
# 定义区域组显示顺序
region_group_order <- c(
  "Northward (C+D+H)",
  "Southward (T+S+B+P)"
)

# 区域组颜色
region_group_colors <- c(
  "Northward (C+D+H)" = "#4169E1",
  "Southward (T+S+B+P)" = "#D2691E"
)


# Step 3: 极致精简版绘图函数（图例无背景、无标题、左上角内部） ---------------------------------
create_dispersal_single_plot <- function(data, 
                                         region_order = NULL,
                                         region_colors = region_group_colors,
                                         window_size = 5) {
  
  # 1. 前置数据处理 (保持逻辑不变)
  if (is.null(region_order)) { region_order <- region_group_order }
  region_colors <- region_colors[region_order]
  data <- data %>% mutate(region_group = factor(region_group, levels = region_order))
  

  y_var <- "Median"
  # y_var <- "Mean"
  ymin_var <- "LowQ"
  ymax_var <- "UppQ"
  
  plot_data <- data %>% filter(!is.na(.data[[y_var]]))
  
  # 2. 坐标轴范围计算
  global_y_max <- max(plot_data[[y_var]], na.rm = TRUE) * 1.6
  # x_max <- max(plot_data$time_bin, na.rm = TRUE)
  # 对齐Fig. 2CD
  x_max <- 45
  x_min <- min(plot_data$time_bin, na.rm = TRUE)
  x_breaks <- seq(0, ceiling(x_max/10)*10, by = 5)
  
  # 3. 绘图
  p <- ggplot(plot_data) +
    geom_ribbon(aes(x = time_bin, ymin = .data[[ymin_var]], ymax = .data[[ymax_var]], 
                    fill = region_group), alpha = 0.15, color = NA) +
    geom_line(aes(x = time_bin, y = .data[[y_var]], color = region_group), linewidth = 1.0) +
    
    # 移除图例标题 (name = NULL)
    scale_color_manual(values = region_colors, name = NULL, labels = region_order) +
    scale_fill_manual(values = region_colors, name = NULL, labels = region_order) +
    
    scale_x_reverse(limits = c(x_max, x_min), breaks = x_breaks, expand = expansion(mult = 0.02)) +
    scale_y_continuous(limits = c(0, global_y_max), expand = expansion(mult = c(0, 0.05))) +
    
    labs(x = "Age (Ma)", y = "Number of dispersal events") +
    
    theme_minimal(base_size = 10) +
    theme(
      axis.text = element_text(color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      
      # --- 图例设置：去背景、去边框、准确定位 ---
      legend.position = c(0.02, 0.98),      # 坐标位置
      legend.justification = c(0, 1),      # 锚点对齐
      legend.background = element_blank(), # 完全去掉图例背景
      legend.box.background = element_blank(), # 完全去掉图例框背景
      legend.key = element_blank(),        # 移除图标下方的灰色方块
      
      panel.grid.major = element_line(color = "gray92", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(fill = NA, color = "gray80", linewidth = 0.3)
    )
  
  return(p)
}



# Step 4: 生成和保存图形 -----------------------------------------------------
# 4.2 生成平滑数据图
window_size <- 5
all_groups_smooth <- smooth_data(all_groups_results, window_size = window_size)
write_csv(all_groups_smooth, 'Fig.4_all_groups_smooth.csv', na='')

smooth_plot <- create_dispersal_single_plot(
  all_groups_smooth,
  region_order = region_group_order,
  region_colors = region_group_colors
)

smooth_plot

# 保存平滑数据图
ggsave('Fig.4_Indochina_Dispersal_5Ma_single.pdf', 
       plot = smooth_plot,
       units = 'cm', 
       width = 16,
       height = 12,
       device = cairo_pdf,
       limitsize = FALSE)

