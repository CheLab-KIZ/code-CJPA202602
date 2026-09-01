# ============================================================================
# run_downstream_all.R  依次运行 C15/C16/C20/C28 全部下游脚本
# 顺序与依赖：
#   C15_Fig.2C   -> combined_5Ma_smooth_events_results.csv + Fig. 2C
#   C15_prep_1Ma -> combined_1Ma_events_results.csv（2AB 与 C28 的输入）
#   C15_Fig.2D   -> Asia_in_situ_dispersal_sim0.csv + Fig. 2D
#   (sim10 = sim0 的副本，供 C15_Fig.2AB 读取)
#   C15_Fig.2AB  -> Fig. 2AB
#   C16          -> Fig. 4
#   C20          -> Fig. 3
#   C28          -> Fig. S3
# 各脚本写出的 csv/pdf 落在本目录（Code/）。
# ============================================================================

step <- function(msg) cat(sprintf("\n%s [%s]\n", msg, format(Sys.time())))

step("== C15_Fig.2C ==")
source('C15_Fig.2C_in_situ_dispersal_Asia_V2.R')

step("== C15_prep_1Ma ==")
source('C15_prep_1Ma_events.R')

step("== C15_Fig.2D ==")
source('C15_Fig.2D_in_situ_10_region_V2.R')
file.copy('Asia_in_situ_dispersal_sim0.csv', 'Asia_in_situ_dispersal_sim10.csv', overwrite = TRUE)
cat("已复制 sim0 -> sim10\n")

step("== C15_Fig.2AB ==")
source('C15_Fig.2AB_event_pie.R')

step("== C16 ==")
source('C16_Fig.4_dispersal_Indochina_V2.R')

step("== C20 ==")
source('C20_Fig.3_species_migration_map_2X2_V3.R')

step("== C28 ==")
source('C28_Fig.S3.R')

step("全部完成")
