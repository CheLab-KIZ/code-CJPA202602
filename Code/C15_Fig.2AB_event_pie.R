library(ggplot2)
library(dplyr)
library(tidyr)
library(ggnewscale)
library(patchwork)
library(tidyverse)


# 1. 数据准备 (地理逻辑顺序：CDH, I, TSBP, JA) ---------------------------------------

region_full_names <- c(
  "C" = "Southern China", "D" = "Hengduan Mountains", "H" = "Himalaya",
  "I" = "Indochina",
  "T" = "Thai-Malay", "S" = "Sumatra-Java", "B" = "Borneo", "P" = "Philippines",
  "J" = "Japan", "A" = "India"
)

region_colors <- c(
  "C" = "#2E7D32", "D" = "#66BB6A", "H" = "#A5D6A7", 
  "I" = "#00441B", 
  "T" = "#BBDEFB", "S" = "#64B5F6", "B" = "#0D47A1", "P" = "#1976D2",
  "J" = "#E0E0E0", "A" = "#D1D1D1",
  "Invisible_Gap" = "transparent"
)


# 2. 数据处理与对齐逻辑 ------------------------------------------------------------
# 这里读入的数据是从Fig2CD写出的，先去RUN那些代码
# 汇总外环数据
summary_a <- read.csv("combined_1Ma_events_results.csv") %>%
  group_by(type) %>%
  summarise(total_val = sum(Median, na.rm = TRUE)) %>%
  mutate(percentage = total_val / sum(total_val) * 100,
         type = factor(type, levels = c("In_situ", "Dispersal"))) %>%
  arrange(type)

p_situ <- summary_a$percentage[summary_a$type == "In_situ"]
p_disp <- summary_a$percentage[summary_a$type == "Dispersal"]

# 汇总内环数据
data_inner <- read.csv("Asia_in_situ_dispersal_sim10.csv") %>%
  filter(type == "In_situ") %>%
  group_by(region) %>%
  summarise(region_val = sum(Median, na.rm = TRUE)) %>%
  mutate(percentage = (region_val / sum(region_val)) * p_situ) %>%
  bind_rows(data.frame(region = "Invisible_Gap", percentage = p_disp)) %>%
  mutate(region = factor(region, levels = c(names(region_full_names), "Invisible_Gap"))) %>%
  arrange(region)




# 3.1 绘图 AB分开 （符合原版） -------------------------------------------------------------

# 1. 大类饼图 (A) 数据排序
summary_a <- summary_a %>%
  arrange(desc(total_val)) %>% # 按数值从大到小排列行
  mutate(type = factor(type, levels = type)) # 将当前顺序固化为因子水平
write_csv(summary_a, 'Fig2A_In_situ_Dispersal.csv')

# 2. 区域细分饼图 (B) 数据排序
data_inner_plot <- data_inner %>%
  filter(region != "Invisible_Gap") %>% # 剔除之前的环形图占位符
  arrange(desc(region_val)) %>% # 按数值从大到小排列行
  mutate(region = factor(region, levels = region)) # 将当前顺序固化为因子水平
write_csv(data_inner_plot, 'Fig2B_In_situ_10region.csv')


# 图 A：大类
p1 <- ggplot(summary_a, aes(x = "", y = percentage, fill = type)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  scale_fill_manual(
    values = c("In_situ" = "#5CA345", "Dispersal" = "#F28E2B")
  ) +
  coord_polar("y", start = 0, direction = -1) + 
  theme_void() +
  theme(legend.position = "none") # 移除图例

# 图 B：区域细分
p2 <- ggplot(data_inner_plot, aes(x = "", y = percentage, fill = region)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  scale_fill_manual(
    values = region_colors
  ) +
  coord_polar("y", start = 0, direction = -1) + 
  theme_void() +
  theme(legend.position = "none") # 移除图例


# 使用 patchwork 组合
combined_plot <- (p1 | p2) + plot_annotation(tag_levels = 'A')
combined_plot

# --- 4. 保存 ---
ggsave('Fig. 2AB_Split.pdf', 
       plot = combined_plot, 
       units = 'cm', width = 16, height = 7, # 拆分后建议宽度增加
       device = cairo_pdf)


# 3.2 绘图 (极致压缩版：大幅紧缩图例行间距) -------------------------------------------------
# AB 合在一起的版本
# 建议使用

nature_plot <- ggplot() +
  # 内环：区域细分层
  geom_bar(data = data_inner, aes(x = 2.9, y = percentage, fill = region), 
           stat = "identity", width = 0.7, color = NA) +
  scale_fill_manual(
    name = "In situ speciation by region",
    values = region_colors,
    labels = region_full_names,
    breaks = names(region_full_names),
    guide = guide_legend(ncol = 1, order = 2) 
  ) +
  
  new_scale_fill() + 
  
  # 外环：事件大类层
  geom_bar(data = summary_a, aes(x = 3.6, y = percentage, fill = type), 
           stat = "identity", width = 0.4, color = "white", size = 0.2) +
  scale_fill_manual(
    name = "Event category",
    values = c("In_situ" = "#5CA345", "Dispersal" = "#F28E2B"),
    labels = c("In situ speciation", "Dispersal"),
    guide = guide_legend(ncol = 1, order = 1)
  ) +
  
  coord_polar("y", start = 0) +
  xlim(1.5, 4.0) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "left",
    # --- 极致压缩控制 ---
    legend.key.height = unit(0.25, "cm"),   # 进一步降低色块高度
    legend.key.width = unit(0.35, "cm"),    # 相应收窄色块宽度
    # 调整 R 4.3.0+ 版本的内部垂直间距
    legend.key.spacing.y = unit(0.05, "cm"), 
    # 调整两大组图例（Category vs Region）之间的间距
    legend.spacing.y = unit(0.1, "cm"),    
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    plot.margin = margin(5, 5, 5, 5)
  )


nature_plot

# --- 4. 保存 ---
# 随着图例被极致压缩，PDF 的总高度可以进一步收窄
ggsave('Fig. 2AB.pdf', 
       plot = nature_plot, 
       units = 'cm', width = 8, height = 11, 
       device = cairo_pdf)


