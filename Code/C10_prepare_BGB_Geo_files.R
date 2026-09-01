
library(tidyverse)
library(readxl)
library(stringr)

# 读取Excel文件
# 第一行是全名的地名名称，需要跳过
data <- read_excel("../Result/Geo_comparison_result.xlsx", skip=1, sheet=3)

# 获取所有Clade名称
clades <- unique(data$Clade)


# 处理每个Clade
for(clade in clades) {
  # clade <- clades[1]
  print(clade)
  # 筛选当前Clade的数据
  clade_data <- data %>% 
    filter(Clade == clade) %>%
    select(-Clade)
  
  # 获取物种数量
  species_count <- nrow(clade_data)
  
  # 获取有分布的列(字母列)，字符长度为1则表示是区域
  region_cols <- names(clade_data)[str_length(names(clade_data))==1]
  present_regions <- region_cols %>%
    map(~ any(!is.na(clade_data[[.x]]))) %>%
    unlist()
  present_regions <- region_cols[present_regions]
  
  # 获取有分布的字母数量
  region_count <- length(present_regions)
  
  # 准备输出内容
  output <- c()
  
  # 第一行: 物种数 区域数 (区域字母列表)
  header_line <- paste(
    species_count,
    region_count,
    paste0("(", paste(present_regions, collapse = " "), ")")
  )
  output <- c(output, header_line)
  
  # 处理每个物种的行
  for(i in 1:nrow(clade_data)) {
    species <- clade_data$Species[i]
    presence <- map_chr(present_regions, ~ ifelse(is.na(clade_data[i, .x]), "0", "1")) %>%
      paste(collapse = "")
    species_line <- paste(species, presence)
    output <- c(output, species_line)
  }
  
  # 写入文件
  write_lines(output, paste0(clade, "_geo.txt"))
}
