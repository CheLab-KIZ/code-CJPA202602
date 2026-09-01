# ============================================================================
# C15_prep_1Ma_events.R  生成 combined_1Ma_events_results.csv（中间文件）
#
# 背景：C15_Fig.2C_in_situ_dispersal_Asia_V2.R 只写出 5 Ma 平滑版
#       (combined_5Ma_smooth_events_results.csv)；但 C15_Fig.2AB 与 C28_Fig.S3
#       需要读 1 Ma 未平滑版 combined_1Ma_events_results.csv（原始 V1 工作流
#       由旧版 C15_Fig.2C 生成，现行脚本未保留该输出）。
#
# 本脚本完全复刻 C15_Fig.2C 第 98-102 行的计算逻辑（process_data 与
# filter_tail_low_sim），在平滑之前把 1 Ma 未平滑的合并结果写出。
# ============================================================================

suppressMessages({library(dplyr); library(tidyr); library(readr)})

BASE <- "C:/Users/xuwei/Desktop/亚洲两栖类演化/Asian amphibian ms 20260810/02_数据与结果/Code"
setwd(BASE)

dispersal <- read.csv('../BGB_Work/Amphibian/BSM_14/dispersal_transition_data.csv')
in_situ <- read.csv('../BGB_Work/Amphibian/BSM_14/in_situ_transition_data.csv')

region_asia = c("A", "B", "C", "D", "H", "I", "J", "P", "S", "T")

Dispersal_asia <- dispersal %>%
  filter(Sink_new %in% region_asia, Source_New %in% region_asia)

In_situ_asia <- in_situ %>%
  filter(region %in% region_asia)

# ---- 以下逻辑与 C15_Fig.2C 一致 ----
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

  filter_tail_low_sim <- function(data, sim_inner = sim_th) {
    data_sorted <- data %>% arrange(time_bin)
    last_valid_index <- which(rev(data_sorted$sim_count) >= sim_inner)[1]
    if (is.na(last_valid_index)) {
      return(data_sorted[0, ])
    } else {
      forward_index <- nrow(data_sorted) - last_valid_index + 1
      return(data_sorted[1:forward_index, ])
    }
  }

  results_filtered <- filter_tail_low_sim(results)
  return(results_filtered)
}

Dispersal_results <- process_data(Dispersal_asia, "Dispersal", sim_th=0)
in_situ_results <- process_data(In_situ_asia, "In_situ", region_col = "region")

combined_results <- bind_rows(Dispersal_results, in_situ_results)

write_csv(combined_results, 'combined_1Ma_events_results.csv')
cat("已写出 combined_1Ma_events_results.csv，行数:", nrow(combined_results), "\n")
