# E:\Data\PhD_project
library(tidyverse)
library(terra)
library(readxl)

# 0. 参数设置 ---------------------------------------------------------------
# ESRI:54017  Behrmann
# target_crs <- "+proj=cea +lat_ts=30 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs +type=crs"  # 等面积投影
biogeo_shp <- "BioGeoUnits/Final/BioGeoUnits_Behrmann.shp"  # 生物地理分区shp路径
IUCN_shp1 <- "Distribution/IUCN/Data/AMPHIBIANS/AMPHIBIANS_PART1.shp"  # 物种分布shp路径
IUCN_shp2 <- "Distribution/IUCN/Data/AMPHIBIANS/AMPHIBIANS_PART2.shp"  # 物种分布shp路径
GBIF_occ <- 'Distribution/GBIF/V1清洗/GBIF_AMHN_sp5603_2.5min_PS.csv'
# species list
species_path <- 'GBIF_IUCN基于AMHN的共享物种_5422.xlsx'
output_file <- "GBIF_species_biogeo_overlap.csv"  # 修改 输出文件路径


# 1. 读取并预处理生物地理分区数据 ---------------------------------------------
zones <- vect(biogeo_shp)
plot(zones, col='gray')
GBIF_data <- read_csv(GBIF_occ)

# 2. 读取IUCN边界/GBIF分布点数据 -----------------------------------------------
shp1 <- vect(IUCN_shp1)
shp2 <- vect(IUCN_shp2)

# 合并两个shapefile
iucn <- rbind(shp1, shp2) %>% 
  project(zones)
# 清理内存
rm(shp1, shp2)
gc()


# 3. 读取物种名单 ------------------------------------------------
data <- read_excel(species_path)

species <- data %>% 
  # 筛选 Count 列等于 1 的行
  filter(Count_PS == 1) %>% 
  # 提取 GBIF 物种名列并去重
  pull(GBIF_PRESERVED_SPECIMEN) %>% 
  unique()


# 4. 定义面积计算函数 ---------------------------------------------
# 获取所有分区的名称（确保顺序一致）
zone_names <- unique(zones$Name) %>% sort()
# 预先生成包含所有分区列的空骨架（防止某些分区无交集时缺少列）
base_tibble <- tibble(species = character()) %>% 
  bind_cols(setNames(rep(list(numeric()), 14), zone_names))

calculate_overlap <- function(sp_name, zones, data_type='GBIF') {
  print(sp_name)
  if (data_type == 'IUCN') {
    species_poly <- iucn[iucn[['sci_name']] == sp_name, ]
  } else if (data_type == 'GBIF') {
    sp_gbif <- subset(GBIF_data, species == sp_name)
    species_poly <- vect(sp_gbif, geom = c("x", "y"), crs = 'EPSG:4326', keepgeom=T) %>% project(zones)
  } else {
    stop('data_type 只能输入 IUCN或GBIF')
  }
  
  
  # 计算每个分区的面积
  area_values <- map_dbl(zone_names, ~ {
    zone_subset <- zones[zones[['Name']] == .x, ]
    # zone_subset <- zones[zones[['Name']] == sp_name, ]
    intersection <- terra::intersect(species_poly, zone_subset)
    # plot(zone_subset, col='red')
    if (nrow(intersection) > 0) {
      if (data_type == 'IUCN') {
        sum(expanse(intersection, unit = "km"))
      } else if (data_type == 'GBIF') {
        nrow(intersection)
      }
    } else {
      0
    }
  })
  
  # 组合结果（自动处理列名特殊字符）
  result <- base_tibble %>%
    add_row(
      species = sp_name,
      !!!setNames(as.list(area_values), zone_names)
    )
  
  if (data_type == 'IUCN') {
    result$IUCN_area <- sum(expanse(species_poly, unit = "km"))
  } else if (data_type == 'GBIF') {
    result$GBIF_num <- nrow(species_poly)
  }
  
  gc()
  
  return(result)
}


# 函数测试
# sp_name <- species[1]
# result <- calculate_overlap(sp_name, zones)


# 5. 批量处理所有物种 --------------------------------------------------------
results <- species %>%
  purrr::map_dfr(.x = ., .f = ~ {
    result <- calculate_overlap(sp_name = .x,
                                zones = zones,
                                data_type = 'GBIF')   # 修改 data_type
    
    # 进度打印（每处理10个物种提示一次）
    if (match(.x, species) %% 10 == 0) {
      message("Processing ", match(.x, species), "/", length(species))
    }
    
    result
  })

# 6. 结果保存 --------------------------------------------------------------
write_csv(results, output_file)

