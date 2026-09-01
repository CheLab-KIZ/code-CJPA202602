
library(tidyverse)

# 读取数据
data_tree <- read_csv("../Result/Clade_species_4114.csv")
data_tree <- data_tree[data_tree$InTree==1, ]

# 读取GBIF数据并筛选匹配物种
gbif_data <- read_csv("../Result/GBIF_species_biogeo_overlap.csv") %>%
  mutate(species = str_replace_all(species, " ", "_")) %>%
  filter(species %in% data_tree$Species)

# 转换分布矩阵为0/1 (≥5% GBIF_num)
gbif_geo <- gbif_data %>%
  mutate(across(-c(species, GBIF_num), 
                ~ ifelse(.x / GBIF_num >= 0.05, 1, 0))) %>%
  select(-GBIF_num)  # 移除GBIF_num列



# 读取IUCN数据并筛选匹配物种
iucn_data <- read_csv("../Result/iucn_species_biogeo_overlap.csv") %>%
  mutate(species = str_replace_all(species, " ", "_")) %>%
  filter(species %in% data_tree$Species)

# 转换分布矩阵为0/1 (≥5% IUCN_area)
iucn_geo <- iucn_data %>%
  mutate(across(-c(species, IUCN_area), 
                ~ ifelse(.x / IUCN_area >= 0.2, 1, 0))) %>%
  select(-IUCN_area)  # 移除GBIF_num列



sum(gbif_geo$species %in% iucn_geo$species)


# 5. 精确比较矩阵
comparison_result <- gbif_geo %>%
  inner_join(iucn_geo, by = "species", suffix = c("_gbif", "_iucn")) %>%
  rowwise() %>%
  mutate(
    total_mismatches = sum(c_across(ends_with("_gbif")) != c_across(ends_with("_iucn"))),
    perfect_match = ifelse(total_mismatches == 0, TRUE, FALSE)
  ) %>%
  select(species, perfect_match, total_mismatches, everything())

table(comparison_result$perfect_match) 

write_csv(comparison_result, 'Geo_comparison_result.csv', na='')


ma_com <- gbif_geo == iucn_geo
mark <- apply(ma_com, 1, all)
sum(mark)
