library(ggplot2)
library(dplyr)
library(readr)


# 分时段的本地分化 ----------------------------------------------------------------


# 1. 读取数据
raw_data <- read_csv("combined_1Ma_events_results.csv") #

# 2. 筛选并处理数据
df_processed <- raw_data %>%
  # 核心修改：只筛选 In_situ 类型
  # 快速修改成 Dispersal
  filter(type == "In_situ") %>%   # 修改
  # filter(type == "Dispersal") %>%   # 修改
  
  # 根据 time_bin 定义地质年代阶段
  mutate(Period = case_when(
    time_bin >= 23 & time_bin < 66 ~ "Paleogene",
    time_bin >= 5.3 & time_bin < 23 ~ "Miocene",
    time_bin >= 0 & time_bin < 5.3 ~ "Plio-Pleistocene",
    TRUE ~ "Other"
  )) %>%
  
  # 按阶段汇总 In_situ 事件的 Mean 值总和
  group_by(Period) %>%
  summarise(Total_Events = sum(Mean, na.rm = TRUE)) %>%
  
  # 计算在该类型内部的百分比
  mutate(Percentage = round(Total_Events / sum(Total_Events) * 100, 2)) %>%
  
  # 排序
  mutate(Period = factor(Period, levels = c("Paleogene", "Miocene", "Plio-Pleistocene"))) %>%
  arrange(Period)

# 3. 格式化标签
df_plot <- df_processed %>%
  mutate(Label = paste0(Period, "\n(", Percentage, "%)"))

# 4. 绘图
p_insitu <- ggplot(df_plot, aes(x = "", y = Total_Events, fill = Period)) +
  geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.6,
           position = position_stack(reverse = FALSE)) + 
  coord_polar("y", start = 0, direction = -1) + 
  
  scale_fill_manual(values = c("Paleogene" = "#E69F00",      
                               "Miocene" = "#009E73",        
                               "Plio-Pleistocene" = "#56B4E9")) + 
  theme_void() +
  
  geom_text(aes(label = Label), 
            position = position_stack(vjust = 0.5, reverse = FALSE), 
            size = 9 / 2.83465, 
            family = "sans") + 
  # labs(title = "In situ speciation events by Period") + # 加上标题以示区分
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "italic", size = 12),
        plot.margin = margin(10, 10, 10, 10))

print(p_insitu)

# 5. 保存
ggsave("Fig. S3.pdf", plot = p_insitu, width = 8, height = 8, 
       units = "cm", device = cairo_pdf)



