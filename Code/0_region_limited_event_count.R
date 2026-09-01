# 加载必要的包
library(dplyr)
library(stringr)



# Fun 1: 本地分化事件 -----------------------------------------------------------

#' 计算亚洲相关的本地分化事件。包括了in_situ_speciation和in_situ_speciation_WIDE。
#' in_situ_speciation_WIDE 多字母按等概率处理
#'
#' @df transitions_table
#' @return 添加了 event_time, region, event_count 的数据框
count_in_situ <- function(df) {
  df <- filter(df, grepl(paste0("\\b(in_situ_speciation|in_situ_speciation_WIDE)\\b"), transitionCladogType))
  
  # 使用 rowwise 计算每行的平均值
  df <- df %>%
    rowwise() %>%
    mutate(event_time = mean(c(ageStart, ageEnd))) %>%
    ungroup()
  
  result <- df %>%
    rowwise() %>%
    mutate(
      # 拆分rangeAncestor为字符向量
      all_letters = list(str_split(rangeAncestor, "")[[1]]),
      # 计算总字母数
      total_letters = length(all_letters)
    ) %>%
    ungroup() %>%
    # 将字母列表展开成多行
    unnest(all_letters) %>%
    # 每个字母的event_count为1/total_letters（这样所有字母的event_count之和为1）
    mutate(
      event_count = 1 / total_letters
    ) %>%
    # 重命名字母列
    rename(region = all_letters) %>%
    # 移除不需要的列
    select(-total_letters)
  
  return(result)
}


if (sys.nframe() == 0L){
  # 函数使用示例
  in_situ <- count_in_situ(combined_data)
}



# Fun 2: 扩散事件 -----------------------------------------------------------

#' 计算亚洲相关的扩散事件。包括了 founder_event_speciation 和 expansion 。
#'
#' @df transitions_table
#' @return 添加了event_count字段的data_spec


# 处理
count_dispersal <- function(df, branch='Cladog') {
  if (branch == 'Cladog'){
    df <- filter(df, grepl(paste0("\\bfounder_event_speciation\\b"), transitionCladogType))
    # 使用 rowwise 计算每行的平均值
    df <- df %>%
      rowwise() %>%
      mutate(event_time = as.numeric(mean(c(ageStart, ageEnd)))) %>%
      ungroup()
    
    # df$event_time <- mean(df$ageStart, df$ageEnd)
    source = "rangeAncestor"
    sink = "rangeStart"
  } else if (branch == 'Anag'){
    df <- filter(df, grepl(paste0("\\bdispersal\\b"), transitionAnagType))
    df$event_time <- as.numeric(df$transitionTime)
    source = "rangeStart"
    sink = "rangeEnd"
  }
  
  # 处理每行数据，考虑同字母情况
  result <- df %>%
    rowwise() %>%
    mutate(
      
      # 拆分Source和Sink为字符向量
      source_chars = list(str_split(.data[[source]], "")[[1]]),
      sink_chars = list(str_split(.data[[sink]], "")[[1]]),
      
      # 去除两边相同的字母
      filtered_sink = list(setdiff(sink_chars, source_chars)),
      
      # 计算有效组合数
      valid_combinations = length(source_chars) * length(filtered_sink),
      
      # 计算每个有效组合的权重
      event_count = 1/valid_combinations
    ) %>%
    ungroup() %>%
    unnest(source_chars) %>% 
    unnest(filtered_sink) %>%
    rename(Source_New=source_chars, Sink_new=filtered_sink) %>%
    select(-sink_chars, -valid_combinations)
  
  return(result)
}


if (sys.nframe() == 0L){
  # 函数使用示例
  d1 <- count_dispersal(combined_data, branch = 'Anag')
  d2 <- count_dispersal(combined_data, branch = 'Cladog')
  dispersal <- bind_rows(d1, d2)
}

