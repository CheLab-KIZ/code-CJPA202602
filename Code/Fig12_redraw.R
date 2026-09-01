# ============================================================================
# 重绘 Figure 1（静态组成）与 Figure 2（时间动态）
# 数据全部来自 BSM_14 的 transition 数据（C14 重跑后）
# ============================================================================
suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(patchwork); library(zoo)
})

BASE <- "C:/Users/xuwei/Desktop/亚洲两栖类演化/Asian amphibian ms 20260810/02_数据与结果"
OUT  <- "C:/Users/xuwei/Desktop/亚洲两栖类演化/Asian amphibian ms 20260810/01_手稿与图表/Figures"
setwd(BASE)

ASIA <- c("A","B","C","D","H","I","J","P","S","T")
REG_NAMES <- c(A="India", B="Borneo", C="Southern China", D="Hengduan Mountains",
               H="Himalaya", I="Indochina", J="Japan", P="Philippines",
               S="Sumatra-Java", T="Thai-Malay Peninsula")
REG_COLS <- c(A="#D1D1D1", B="#0D47A1", C="#2E7D32", D="#66BB6A", H="#A5D6A7",
              I="#00441B", J="#E0E0E0", P="#1976D2", S="#64B5F6", T="#BBDEFB")

# ============ 数据准备 ============
insitu <- read_csv("Data/BSM_14/in_situ_transition_data.csv", show_col_types = FALSE) %>%
  filter(region %in% ASIA)
disp <- read_csv("Data/BSM_14/dispersal_transition_data.csv", show_col_types = FALSE) %>%
  filter(Source_New %in% ASIA, Sink_new %in% ASIA)

# ---- Figure 1 数据 ----
# 1A: 总体 in-situ vs dispersal（亚洲内部）
ins_tot <- sum(insitu$event_count)
disp_tot <- sum(disp$event_count)
pieA <- data.frame(
  type = c("In situ speciation", "Dispersal"),
  n = c(ins_tot, disp_tot),
  pct = c(ins_tot, disp_tot) / (ins_tot + disp_tot) * 100
)

# 1B: in-situ 地区构成
reg_ins <- insitu %>% group_by(region) %>%
  summarise(n = sum(event_count), .groups = "drop") %>%
  mutate(pct = n / sum(n) * 100, region = factor(region, levels = ASIA))

# 1C: dispersal 地区构成（迁出+迁入总和）
d_out <- disp %>% group_by(region = Source_New) %>% summarise(n = sum(event_count), .groups = "drop")
d_in  <- disp %>% group_by(region = Sink_new)   %>% summarise(n = sum(event_count), .groups = "drop")
reg_disp <- bind_rows(d_out, d_in) %>% group_by(region) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  mutate(pct = n / sum(n) * 100, region = factor(region, levels = ASIA))

# 1D: 各地区 in-situ 比例 = in-situ/(in-situ+immigration)
# 用矩阵（C20 输出）
loadm <- function(fn) {
  m <- read_csv(file.path("Code", fn), show_col_types = FALSE)
  as.data.frame(m)
}
Tm <- as.data.frame(read_csv("Code/Total_matrix.csv", show_col_types = FALSE))
rownames(Tm) <- Tm[[1]]; Tm[[1]] <- NULL
reg_share <- sapply(ASIA, function(k) {
  ins_k <- Tm[k, k]
  imm_k <- sum(Tm[setdiff(ASIA, k), k])
  ins_k / (ins_k + imm_k) * 100
})
dfD <- data.frame(region = factor(ASIA, levels = ASIA),
                  share = as.numeric(reg_share))

# ---- Figure 2 数据（时间序列，1-Myr bins；除以 100 = 均值 per Myr）----
NBSM <- 100
bins <- 0:44
bin_f <- function(et) pmin(floor(et), 44)
ins_ts <- insitu %>% mutate(bin = bin_f(event_time)) %>%
  group_by(bin) %>% summarise(ins = sum(event_count)/NBSM, .groups = "drop")
disp_ts <- disp %>% mutate(bin = bin_f(event_time)) %>%
  group_by(bin) %>% summarise(disp = sum(event_count)/NBSM, .groups = "drop")
tsA <- full_join(ins_ts, disp_ts, by = "bin") %>%
  mutate(ins = replace_na(ins, 0), disp = replace_na(disp, 0)) %>%
  pivot_longer(c(ins, disp), names_to = "type", values_to = "n") %>%
  mutate(type = ifelse(type == "ins", "In situ speciation", "Dispersal"))

# 2B/2C/2D: 各地区
tsB <- insitu %>% mutate(bin = bin_f(event_time)) %>%
  group_by(bin, region) %>% summarise(n = sum(event_count)/NBSM, .groups = "drop")
tsC <- disp %>% group_by(bin = bin_f(event_time), region = Source_New) %>%
  summarise(n = sum(event_count)/NBSM, .groups = "drop")
tsD <- disp %>% group_by(bin = bin_f(event_time), region = Sink_new) %>%
  summarise(n = sum(event_count)/NBSM, .groups = "drop")

# 5-Myr 平滑
sm5 <- function(x) rollapply(x, 5, mean, align = "center", fill = NA, partial = TRUE)
smooth_ts <- function(df) {
  df %>% group_by(region) %>% arrange(bin) %>%
    mutate(n_s = sm5(n)) %>% ungroup()
}
tsB_s <- smooth_ts(tsB); tsC_s <- smooth_ts(tsC); tsD_s <- smooth_ts(tsD)

# ============ Figure 1 绘图 ============
base_theme <- theme_minimal(base_size = 9) +
  theme(axis.text = element_text(color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.4),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray93", linewidth = 0.25),
        panel.border = element_rect(fill = NA, color = "gray85", linewidth = 0.3),
        legend.title = element_blank())

# 1A: 环形图（in-situ vs dispersal）
p1A <- ggplot(pieA, aes(x = 1.6, y = pct, fill = type)) +
  geom_col(width = 0.9, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c("In situ speciation" = "#5CA345", "Dispersal" = "#F28E2B")) +
  coord_polar(theta = "y") +
  xlim(c(0.5, 2.5)) +
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            position = position_stack(vjust = 0.5), size = 3) +
  theme_void() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8)) +
  labs(tag = "A")

# 1B: in-situ 地区环形图
p1B <- ggplot(reg_ins, aes(x = 2, y = pct, fill = region)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = REG_COLS, labels = REG_NAMES[levels(reg_ins$region)]) +
  coord_polar(theta = "y") +
  xlim(c(0.5, 2.5)) +
  theme_void() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7)) +
  labs(tag = "B")

# 1C: dispersal 地区环形图
p1C <- ggplot(reg_disp, aes(x = 2, y = pct, fill = region)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = REG_COLS, labels = REG_NAMES[levels(reg_disp$region)]) +
  coord_polar(theta = "y") +
  xlim(c(0.5, 2.5)) +
  theme_void() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7)) +
  labs(tag = "C")

# 1D: 各地区 in-situ 比例（水平条形图，按比例从高到低排序）
dfD$region_lab <- REG_NAMES[as.character(dfD$region)]
dfD$region_lab <- factor(dfD$region_lab, levels = REG_NAMES[ASIA[order(reg_share, decreasing = TRUE)]])
p1D <- ggplot(dfD, aes(x = share, y = region_lab, fill = region)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = REG_COLS, guide = "none") +
  geom_text(aes(label = sprintf("%.1f%%", share)), hjust = -0.1, size = 2.8) +
  scale_x_continuous(limits = c(0, 108), expand = expansion(mult = c(0, 0.02))) +
  xlab("Share of species accumulation from in situ speciation (%)") +
  base_theme +
  labs(tag = "D")

fig1 <- (p1A | p1B) / (p1C | p1D)
ggsave(file.path(OUT, "Fig. 1_NEW.pdf"), fig1, width = 17, height = 14, units = "cm",
       device = cairo_pdf)
cat("Fig. 1_NEW.pdf 已写出\n")

# ============ Figure 2 绘图 ============
# 2A: 总体 in-situ vs dispersal 时间序列
tsA$type <- factor(tsA$type, levels = c("In situ speciation", "Dispersal"))
p2A <- ggplot(tsA, aes(x = bin, y = n, color = type)) +
  geom_line(linewidth = 0.7) +
  scale_color_manual(values = c("In situ speciation" = "#5CA345", "Dispersal" = "#F28E2B")) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  labs(x = "Age (Ma)", y = "Events per Myr") +
  base_theme +
  theme(legend.position = c(0.05, 0.95), legend.justification = c(0, 1)) +
  labs(tag = "A")

# 2B: 各地区 in-situ 时间序列
tsB_s$region_lab <- REG_NAMES[as.character(tsB_s$region)]
tsB_s$region_lab <- factor(tsB_s$region_lab, levels = REG_NAMES[ASIA])
p2B <- ggplot(tsB_s, aes(x = bin, y = n_s, color = region_lab)) +
  geom_line(linewidth = 0.5) +
  scale_color_manual(values = setNames(REG_COLS[ASIA], REG_NAMES[ASIA])) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  labs(x = "Age (Ma)", y = "In situ speciation (per Myr)") +
  base_theme +
  theme(legend.position = "right", legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm")) +
  labs(tag = "B")

# 2C: 各地区 emigration
tsC_s$region_lab <- REG_NAMES[as.character(tsC_s$region)]
tsC_s$region_lab <- factor(tsC_s$region_lab, levels = REG_NAMES[ASIA])
p2C <- ggplot(tsC_s, aes(x = bin, y = n_s, color = region_lab)) +
  geom_line(linewidth = 0.5) +
  scale_color_manual(values = setNames(REG_COLS[ASIA], REG_NAMES[ASIA])) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  labs(x = "Age (Ma)", y = "Emigration (per Myr)") +
  base_theme +
  theme(legend.position = "right", legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm")) +
  labs(tag = "C")

# 2D: 各地区 immigration
tsD_s$region_lab <- REG_NAMES[as.character(tsD_s$region)]
tsD_s$region_lab <- factor(tsD_s$region_lab, levels = REG_NAMES[ASIA])
p2D <- ggplot(tsD_s, aes(x = bin, y = n_s, color = region_lab)) +
  geom_line(linewidth = 0.5) +
  scale_color_manual(values = setNames(REG_COLS[ASIA], REG_NAMES[ASIA])) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  labs(x = "Age (Ma)", y = "Immigration (per Myr)") +
  base_theme +
  theme(legend.position = "right", legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm")) +
  labs(tag = "D")

fig2 <- (p2A | p2B) / (p2C | p2D)
# 若目标文件被占用则写到临时名
fig2_out <- file.path(OUT, "Fig. 2_NEW.pdf")
if (file.exists(fig2_out)) {
  tmp <- tryCatch({f <- file(fig2_out, "wb"); close(f); NULL},
                  error = function(e) TRUE)
  if (is.null(tmp)) {
    ggsave(fig2_out, fig2, width = 17, height = 14, units = "cm", device = cairo_pdf)
    cat("Fig. 2_NEW.pdf 已写出\n")
  } else {
    alt <- file.path(OUT, "Fig. 2_NEW_v2.pdf")
    ggsave(alt, fig2, width = 17, height = 14, units = "cm", device = cairo_pdf)
    cat("目标被占用，已写出", alt, "\n")
  }
} else {
  ggsave(fig2_out, fig2, width = 17, height = 14, units = "cm", device = cairo_pdf)
  cat("Fig. 2_NEW.pdf 已写出\n")
}
