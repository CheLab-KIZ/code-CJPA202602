# ============================================================================
# Fig12b_redraw_20260820.R  —  Fig. 1 与 Fig. 2 新版（不覆盖 Fig12_redraw.R）
#
# 相对旧版的改动：
#   1  Japan 由 #E0E0E0 改为 #7A7A7A。旧配色里 India(#D1D1D1) 与 Japan(#E0E0E0)
#      肉眼几乎不可分辨，色盲读者更难。两者同属"外围"灰系，只是需要明度差。
#   2  Fig 2A 补做 5 Myr 平滑。旧版只有 B/C/D 过了 sm5()，A 是未平滑的，
#      与图注声称的 "5-Myr moving average" 不符。
#   3  Fig 2 全部面板去掉 0-1 Ma 分箱。该分箱的 in-situ 只有 76.1 次，
#      是相邻分箱均值(约 164)的 46%，属于末端截断假象：正在发生的分化事件
#      在现生树上看不到。dispersal 不受影响(0.92 倍)，因为沿枝扩散不被截断。
#      旧图里所有曲线在 0 Ma 处的急坠即由此而来，看上去像"近期衰退"。
#   4  Fig 1 的两个成分环加上百分比标签（旧版无任何数值，只能目测）。
#
# 输出 Fig. 1_NEW_20260820.pdf / Fig. 2_NEW_20260820.pdf
# 注意：正文的 Fig. 1 是在 Illustrator 里把本脚本的 A/B/C/D 四块重新拼版而成
#      （一个主环 + 两个子环 + 引导线 + 条形图）。本脚本只负责把底图和配色改对，
#      拼版需要按新版重做一次。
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
# 绿系 = 大陆北方，蓝系 = 岛屿南方，灰系 = 外围（India / Japan）
REG_COLS <- c(A="#D1D1D1", B="#0D47A1", C="#2E7D32", D="#66BB6A", H="#A5D6A7",
              I="#00441B", J="#7A7A7A", P="#1976D2", S="#64B5F6", T="#BBDEFB")

DROP_BIN0 <- TRUE   # 见文件头说明 3

insitu <- read_csv("Data/BSM_14/in_situ_transition_data.csv", show_col_types = FALSE) %>%
  filter(region %in% ASIA)
disp <- read_csv("Data/BSM_14/dispersal_transition_data.csv", show_col_types = FALSE) %>%
  filter(Source_New %in% ASIA, Sink_new %in% ASIA)

# ============ Figure 1 数据 ============
ins_tot <- sum(insitu$event_count); disp_tot <- sum(disp$event_count)
pieA <- data.frame(type = c("In situ speciation", "Dispersal"),
                   n = c(ins_tot, disp_tot),
                   pct = c(ins_tot, disp_tot) / (ins_tot + disp_tot) * 100)

reg_ins <- insitu %>% group_by(region) %>%
  summarise(n = sum(event_count), .groups = "drop") %>%
  mutate(pct = n / sum(n) * 100, region = factor(region, levels = ASIA))

d_out <- disp %>% group_by(region = Source_New) %>% summarise(n = sum(event_count), .groups = "drop")
d_in  <- disp %>% group_by(region = Sink_new)   %>% summarise(n = sum(event_count), .groups = "drop")
reg_disp <- bind_rows(d_out, d_in) %>% group_by(region) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  mutate(pct = n / sum(n) * 100, region = factor(region, levels = ASIA))

Tm <- as.data.frame(read_csv("Code/Total_matrix.csv", show_col_types = FALSE))
rownames(Tm) <- Tm[[1]]; Tm[[1]] <- NULL
reg_share <- sapply(ASIA, function(k) Tm[k, k] / (Tm[k, k] + sum(Tm[setdiff(ASIA, k), k])) * 100)
dfD <- data.frame(region = factor(ASIA, levels = ASIA), share = as.numeric(reg_share))

# ============ Figure 2 数据 ============
NBSM <- 100
bin_f <- function(et) pmin(floor(et), 44)
keep_bins <- if (DROP_BIN0) 1:44 else 0:44

ins_ts <- insitu %>% mutate(bin = bin_f(event_time)) %>%
  group_by(bin) %>% summarise(ins = sum(event_count)/NBSM, .groups = "drop")
disp_ts <- disp %>% mutate(bin = bin_f(event_time)) %>%
  group_by(bin) %>% summarise(disp = sum(event_count)/NBSM, .groups = "drop")

sm5 <- function(x) rollapply(x, 5, mean, align = "center", fill = NA, partial = TRUE)

tsA <- full_join(ins_ts, disp_ts, by = "bin") %>%
  mutate(ins = replace_na(ins, 0), disp = replace_na(disp, 0)) %>%
  filter(bin %in% keep_bins) %>% arrange(bin) %>%
  mutate(ins = sm5(ins), disp = sm5(disp)) %>%          # <<< 旧版缺这一步
  pivot_longer(c(ins, disp), names_to = "type", values_to = "n") %>%
  mutate(type = ifelse(type == "ins", "In situ speciation", "Dispersal"))

mk <- function(df) df %>% filter(bin %in% keep_bins) %>%
  group_by(region) %>% arrange(bin) %>% mutate(n_s = sm5(n)) %>% ungroup()

tsB_s <- mk(insitu %>% mutate(bin = bin_f(event_time)) %>%
              group_by(bin, region) %>% summarise(n = sum(event_count)/NBSM, .groups = "drop"))
tsC_s <- mk(disp %>% group_by(bin = bin_f(event_time), region = Source_New) %>%
              summarise(n = sum(event_count)/NBSM, .groups = "drop"))
tsD_s <- mk(disp %>% group_by(bin = bin_f(event_time), region = Sink_new) %>%
              summarise(n = sum(event_count)/NBSM, .groups = "drop"))

# ============ 主题 ============
base_theme <- theme_minimal(base_size = 9) +
  theme(axis.text = element_text(color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.4),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray93", linewidth = 0.25),
        panel.border = element_rect(fill = NA, color = "gray85", linewidth = 0.3),
        legend.title = element_blank())

XLIM <- if (DROP_BIN0) c(45, 1) else c(45, 0)

# ============ Figure 1 ============
p1A <- ggplot(pieA, aes(x = 1.6, y = pct, fill = type)) +
  geom_col(width = 0.9, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c("In situ speciation" = "#5CA345", "Dispersal" = "#F28E2B"), name = NULL) +
  coord_polar(theta = "y") + xlim(c(0.5, 2.5)) +
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            position = position_stack(vjust = 0.5), size = 3) +
  theme_void() + theme(legend.position = "none") +
  labs(tag = "A")

# 成分环加百分比标签：只标 >=5% 的区，避免小扇区文字互相叠压
lab_ring <- function(df) df %>% arrange(region) %>%
  mutate(lab = ifelse(pct >= 5, sprintf("%.1f%%", pct), ""))

ring <- function(df, tag) {
  d <- lab_ring(df)
  ggplot(d, aes(x = 2, y = pct, fill = region)) +
    geom_col(width = 0.8, color = "white", linewidth = 0.2) +
    geom_text(aes(label = lab), position = position_stack(vjust = 0.5),
              size = 2.4, color = "white", fontface = "bold") +
    scale_fill_manual(values = REG_COLS, labels = REG_NAMES[levels(d$region)],
                      name = NULL) +
    coord_polar(theta = "y") + xlim(c(0.5, 2.5)) +
    theme_void() +
    theme(legend.position = "bottom", legend.text = element_text(size = 7),
          legend.key.size = unit(0.32, "cm")) +
    guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
    labs(tag = tag)
}
p1B <- ring(reg_ins,  "B")
p1C <- ring(reg_disp, "C")

dfD$region_lab <- factor(REG_NAMES[as.character(dfD$region)],
                         levels = REG_NAMES[ASIA[order(reg_share, decreasing = TRUE)]])
p1D <- ggplot(dfD, aes(x = share, y = region_lab, fill = region)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = REG_COLS, guide = "none") +
  geom_text(aes(label = sprintf("%.1f%%", share)), hjust = -0.1, size = 2.8) +
  scale_x_continuous(limits = c(0, 108), expand = expansion(mult = c(0, 0.02))) +
  xlab("Share of species accumulation from in situ speciation (%)") +
  ylab(NULL) +
  base_theme + labs(tag = "D")

fig1 <- ((p1A | p1B) / (p1C | p1D)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
ggsave(file.path(OUT, "Fig. 1_NEW_20260820.pdf"), fig1,
       width = 18, height = 15.5, units = "cm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig. 1_NEW_20260820.png"), fig1,
       width = 18, height = 15.5, units = "cm", dpi = 200)
cat("Fig. 1_NEW_20260820 已写出\n")

# ============ Figure 2 ============
tsA$type <- factor(tsA$type, levels = c("In situ speciation", "Dispersal"))
p2A <- ggplot(tsA, aes(x = bin, y = n, color = type)) +
  geom_line(linewidth = 0.7) +
  scale_color_manual(values = c("In situ speciation" = "#5CA345", "Dispersal" = "#F28E2B")) +
  scale_x_reverse(limits = XLIM, breaks = seq(0, 45, 5)) +
  labs(x = "Age (Ma)", y = "Events per Myr") +
  base_theme + theme(legend.position = c(0.05, 0.95), legend.justification = c(0, 1)) +
  labs(tag = "A")

panel <- function(df, ylab, tag) {
  df$region_lab <- factor(REG_NAMES[as.character(df$region)], levels = REG_NAMES[ASIA])
  ggplot(df, aes(x = bin, y = n_s, color = region_lab)) +
    geom_line(linewidth = 0.5) +
    scale_color_manual(values = setNames(REG_COLS[ASIA], REG_NAMES[ASIA])) +
    scale_x_reverse(limits = XLIM, breaks = seq(0, 45, 5)) +
    labs(x = "Age (Ma)", y = ylab) +
    base_theme +
    theme(legend.position = "right", legend.text = element_text(size = 6.5),
          legend.key.size = unit(0.3, "cm")) +
    labs(tag = tag)
}
p2B <- panel(tsB_s, "In situ speciation (per Myr)", "B")
p2C <- panel(tsC_s, "Emigration (per Myr)",        "C")
p2D <- panel(tsD_s, "Immigration (per Myr)",       "D")

ggsave(file.path(OUT, "Fig. 2_NEW_20260820.pdf"), (p2A | p2B) / (p2C | p2D),
       width = 17, height = 14, units = "cm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig. 2_NEW_20260820.png"), (p2A | p2B) / (p2C | p2D),
       width = 17, height = 14, units = "cm", dpi = 200)
cat("Fig. 2_NEW_20260820 已写出\n")
