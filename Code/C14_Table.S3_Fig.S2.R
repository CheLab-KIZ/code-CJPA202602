library(tidyverse)
library(data.table)
library(phytools)
library(dplyr)
library(ggdist)


# 载入计算事件的函数
source('0_region_limited_event_count.R')

# 亚洲10 区域
region_area = c("A", "B", "C", "D", "H", "I", "J", "P", "S", "T")


# Step 1: 读取数据 ------------------------------------------------------------

# 获取当前目录下所有子目录中的目标文件
file_paths <- list.files(
  path = "../BGB_Work/Amphibian/BSM_14/",
  # 修改
  pattern = "All_transitions_by_node_BSM.csv",
  recursive = TRUE,
  full.names = TRUE
)

combined_data <- lapply(file_paths, function(file) {
  data <- read_csv(file, show_col_types = FALSE, progress = FALSE)
  data$Clade <- basename(dirname(file))  # 提取父目录名作为 Clade
  return(data)
})

# 合并所有数据
combined_data <- bind_rows(combined_data)


write_csv(combined_data,
          '../BGB_Work/Amphibian/BSM_14/combined_transition_data.csv',
          na = '')  # 修改



# Step 2: in situ --------------------------------------------------------------

in_situ <- count_in_situ(combined_data)
write_csv(in_situ,
          '../BGB_Work/Amphibian/BSM_14/in_situ_transition_data.csv',
          na = '')  # 修改


# Step 3: dispersal ------------------------------------------------------------

d1 <- count_dispersal(combined_data, branch = 'Anag')
d2 <- count_dispersal(combined_data, branch = 'Cladog')
dispersal <- bind_rows(d1, d2)
write_csv(dispersal,
          '../BGB_Work/Amphibian/BSM_14/dispersal_transition_data.csv',
          na = '')  # 修改


# Step 4: Fig. S1 Total Events in Asia -------------------------------------------

#' 计算单次BSM模拟中，特定类型事件在目标区域内的发生总数。
#' 
#' 该函数用于快速统计单次贝叶斯后验概率映射（BSM）模拟中，
#' 指定类型事件在特定地理区域内的发生总数。注意：此函数为快速汇总工具，
#' 其结果（特别是对于“in_situ_speciation”和“dispersal”事件）可能略高于
#' `count_in_situ` 和 `count_dispersal` 等专用函数提供的更精确计数。
#' 
#' @param all_trans 数据框，合并后的All_transitions_by_node_BSM.csv数据
#' @param event_name 字符，事件类型。对于transitionCladogType，可取 'in_situ_speciation', 'founder', 'allopatry', 'subset_sympatry'；对于transitionAnagType，取 'dispersal'
#' @param region_area 字符向量，目标区域的字母代码，例如亚洲10区域: c("A", "B", "C", "D", "H", "I", "J", "P", "S", "T")
#' @param bsm 整数，指定的BSMreplicate编号，默认为1
#' @param rep 整数，指定的replicate编号，默认为1
#' @return 数值，此次BSM模拟中，发生在目标区域的指定类型事件的总数。
#'
region_events_count <- function(all_trans, event_name, 
                                region_area = c("A", "I"),
                                bsm = 1, rep = 1) {
  
  # 1. 根据事件类型筛选数据
  if (event_name == 'dispersal') {
    # 处理扩散事件 (anagenetic)
    working_data <- all_trans %>%
      filter(grepl(paste0("\\b", event_name, "\\b"), transitionAnagType),
             BSMreplicate == bsm,
             replicate == rep)
    # 提取相关的事件列
    event_column <- working_data$transitionAnag
  } else {
    # 处理其他事件 (cladogenetic)
    working_data <- all_trans %>%
      filter(!grepl("_or_", transitionCladogType), # 排除复合类型
             grepl(event_name, transitionCladogType),
             BSMreplicate == bsm,
             replicate == rep)
    # 提取相关的事件列
    event_column <- working_data$transitionCladog
  }
  
  # 2. 计算事件频次
  event_freq <- as.data.frame(table(event_column))
  
  # 3. 筛选目标区域的事件并计算总数
  total_events <- event_freq %>%

    # 筛选源区域或目标区域包含在region_area中的事件
    filter(grepl(paste(region_area, collapse = "|"), event_column)) %>%
    # 对频次求和
    pull(Freq) %>%
    sum()
  
  
  
  # 4. 返回总数
  return(total_events)
}


event_names <- c('in_situ_speciation', 'dispersal', 'founder', 
                 'subset_sympatry', 'allopatry')

BSM_list <- NULL
for (bsm in 1:100){
  # bsm <- 1
  print(bsm)
  # 创建空数据框存储结果
  event_summary <- data.frame(Events = character(), Number = numeric(), stringsAsFactors = FALSE)
  
  # 循环计算并填充数据框
  for (event in event_names) {
    sum_n <- region_events_count(combined_data, event, region_area, bsm = bsm)
    event_summary <- rbind(event_summary, data.frame(Events = event, Number = sum_n))
  }

  # 转换为宽格式，并添加BSMreplicate_num列
  result_df <- event_summary %>%
    pivot_wider(names_from = Events, values_from = Number) %>%
    mutate(BSMreplicate_num = bsm) %>%
    select(BSMreplicate_num, everything())
  
  # 回填
  BSM_list[[bsm]] <- result_df
}

event_summary_BSM <- bind_rows(BSM_list)

# 这里的事件是未合并的。5类事件是独立的
write_csv(event_summary_BSM, '../BGB_Work/Amphibian/BSM_14/BSM_Events_in_Asia_10region.csv')  # 修改


# Table S3 ----------------------------------------------------------------
# 注意，Dispersal_All是founder和dispersal的加和

# 1. 整理基础均值数据 (100次BSM的平均值)
summary_stats <- event_summary_BSM %>%
  summarise(
    In_situ = mean(in_situ_speciation),
    Range_expansion = mean(dispersal),
    Founder_event = mean(founder),
    Subset_sympatry = mean(subset_sympatry),
    Vicariance = mean(allopatry)
  ) %>%
  # 计算合并后的 Dispersal
  mutate(Dispersal = Range_expansion + Founder_event)

# 我们手动构建行，以确保顺序和层级感
final_table <- data.frame(
  Events = c("In-situ speciation", "Dispersal", "  Range expansion", "  Founder event", "Subset sympatry", "Vicariance"),
  Number = c(
    summary_stats$In_situ,
    summary_stats$Dispersal,      # 总和
    summary_stats$Range_expansion, # 子项 (前面加空格示意缩进)
    summary_stats$Founder_event,   # 子项
    summary_stats$Subset_sympatry,
    summary_stats$Vicariance
  )
)

# 3. 计算 Total 和百分比 (关键逻辑：排除子项重复累加)
# 定义哪些行是“主要大类”，用于计算总分母
main_categories <- c("In-situ speciation", "Dispersal", "Subset sympatry", "Vicariance")
total_n <- sum(final_table$Number[final_table$Events %in% main_categories])

final_table <- final_table %>%
  mutate(Percent = (Number / total_n) * 100) %>%
  # 格式化数值：保留两位小数
  mutate(across(c(Number, Percent), ~round(., 2)))

# 4. 插入 Total 行
total_row <- data.frame(
  Events = "Total",
  Number = round(total_n, 2),
  Percent = 100.00
)

final_table <- bind_rows(final_table, total_row)

print(final_table)

write_csv(final_table, 'Table S3.csv')



# Step 5: Fig. S2 -----------------------------------------------------------------

# 准备格式
event_summary_BSM <- event_summary_BSM %>%
  mutate(Dispersal = dispersal + founder) %>%
  select(
    BSMreplicate_num,
    In_situ_speciation = in_situ_speciation,
    Dispersal,
    Subset_sympatry    = subset_sympatry,
    Vicariance         = allopatry
  )



# Fig. S2 Plot (V2) ----------------------------------------------------
sd(event_summary_BSM$Dispersal)/mean(event_summary_BSM$Dispersal)*100
sd(event_summary_BSM$In_situ_speciation)/mean(event_summary_BSM$In_situ_speciation)*100
# CV 值：Dispersal 的变异系数 (1.32%) 明显高于 In situ speciation (0.90%)。
# Discussion: 扩散频率表现出更大的统计波动，这与目标类群较弱的扩散能力相吻合，
# 即成功的分布区扩张代表了跨越地理屏障的低频、随机“跳跃”事件。



# 1. 转换为长格式并准备绘图数据
plot_data <- event_summary_BSM %>%
  pivot_longer(
    cols = -BSMreplicate_num,
    names_to = "Event_Type",
    values_to = "Event_Count"
  ) %>%
  mutate(Event_Type = factor(Event_Type, 
                             levels = c('In_situ_speciation',
                                        'Dispersal', 
                                        'Subset_sympatry', 
                                        'Vicariance')))


# --- 核心绘图逻辑 ---
p <- ggplot(plot_data, aes(x = Event_Type, y = Event_Count, fill = Event_Type)) +
  
  # 1. 绘制“云”（分布）：稍微向右偏移，作为背景参考
  stat_halfeye(
    adjust = 0.5, 
    width = 0.6, 
    .width = 0, 
    justification = -0.2, # 较大的偏移，使其完全位于右侧
    point_colour = NA,
    alpha = 0.4           # 较淡的颜色，不干扰主图
  ) +
  
  # 2. 绘制“雨”（散点）：位于 X 轴正中心
  geom_jitter(
    aes(color = Event_Type),
    width = 0.07,         # 极窄的抖动，确保散点落在箱子范围内
    size = 0.3,           # 保持精细的小点
    alpha = 0.3,          # 提高透明度，叠合时才不会显得杂乱
    stroke = 0.2, 
    show.legend = FALSE
  ) +
  
  # 3. 绘制“伞”（箱线图）：同样位于 X 轴正中心，与散点重叠
  geom_boxplot(
    width = 0.15,         # 适当的宽度，正好包裹住 jitter 的散点
    outlier.shape = NA, 
    alpha = 0.6,          # 半透明，让下方的散点若隐若现
    color = "black",
    linewidth = 0.2,      # 延续你原始代码的细线条风格
    fatten = 1.0,         # 中值线厚度，保持精细
    show.legend = FALSE
    # 不使用 nudge，默认在中心，实现叠合
  ) +
  
  # --- 样式与坐标轴：PNAS / Nature 风格 ---
  scale_fill_manual(values = c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2")) +
  scale_color_manual(values = c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2")) +
  scale_x_discrete(labels = c(
    'In_situ_speciation' = expression(italic("In situ")~"speciation"),
    'Dispersal' = 'Dispersal',
    'Subset_sympatry' = 'Subsets sympatry',
    'Vicariance' = 'Vicariance'
  )) +
  labs(y = "Number of biogeographic events") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(size = 10, color = "black"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 10, margin = margin(r = 8)),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.line.y = element_line(color = "black", linewidth = 0.4),
    axis.line.x = element_line(color = "black", linewidth = 0.4),
    panel.grid.major.y = element_line(color = "gray95", linewidth = 0.2),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "none"
  )

# 打印并保存
print(p)
ggsave("Fig. S2.pdf", p, width = 16, height = 12, units = "cm", device = cairo_pdf)

