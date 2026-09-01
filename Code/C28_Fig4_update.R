# ============================================================================
# Fig.4_update.R — 四面板整合图（上游/下游扩散反转 + 气候 + 古地理）
#
# A: 上游（Indochina → C/D/H）和下游（I → T/S/B/P）扩散曲线
#    5 Ma 滑动平滑 + BSM 分位区间 + 反转年龄 95% CI 灰带
# B: 每张 BSM 的反转年龄直方图
# C: Benthic δ18O 气候曲线 + 气候断点（分段线性，~16.4 Ma）
# D: PALEOMAP 古地理重建 4 时间片（15/10/5/0 Ma）
#
# 输出: Figures/Fig_4_NEW.pdf (CMYK, cairo_pdf)
# ============================================================================

suppressMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
  library(zoo); library(patchwork); library(terra); library(segmented)
})

# ---- 路径 ----
MAIN  <- "C:/Users/xuwei/Desktop/亚洲两栖类演化/Asian amphibian ms 20260810"
BP_DIR <- file.path(MAIN, "02_数据与结果/补充分析_断点与时序_20260810")
PG_DIR <- file.path(MAIN, "02_数据与结果/补充分析_古地理_20260810")
FIG_DIR <- file.path(MAIN, "01_手稿与图表/Figures")

# ---- 加载预计算数据 ----
bp   <- readRDS(file.path(BP_DIR, "results/breakpoint_v2.rds"))
agg  <- bp$agg; per <- bp$per; cnt <- bp$cnt
d    <- read_csv(file.path(BP_DIR, "results/series_with_climate.csv"), show_col_types = FALSE)
clim_bp <- readRDS(file.path(BP_DIR, "results/climate_bp.rds"))

a50  <- per$age50[!is.na(per$age50)]
A50  <- median(a50); LO <- quantile(a50, .025); HI <- quantile(a50, .975)

# ---- 颜色 & 主题 ----
COL_U  <- "#2166AC"   # upstream: 蓝（向高处/内陆）
COL_D  <- "#B2182B"   # downstream: 红（向低处/岛屿）
COL_CI <- "#636363"
sm5    <- function(x) rollapply(x, 5, mean, align = "center", fill = NA, partial = TRUE)

base_theme <- theme_minimal(base_size = 8.5) +
  theme(
    axis.text       = element_text(color = "black"),
    axis.line       = element_line(color = "black", linewidth = 0.35),
    axis.ticks      = element_line(color = "black", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.2),
    panel.border    = element_rect(fill = NA, color = "gray70", linewidth = 0.3),
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.key       = element_blank(),
    legend.title     = element_blank(),
    legend.key.size  = unit(0.3, "cm"),
    plot.title       = element_text(size = 9, face = "bold")
  )

# 反转年龄标注
band_rev <- function() list(
  annotate("rect", xmin = LO, xmax = HI, ymin = -Inf, ymax = Inf,
           fill = COL_CI, alpha = 0.08),
  geom_vline(xintercept = A50, linetype = "22", color = COL_CI, linewidth = 0.45)
)

# ===========================================================================
# Panel A: 上游 / 下游 扩散曲线
# ===========================================================================
qs <- cnt %>% group_by(bin) %>%
  summarise(U_lo = quantile(N, .025), U_hi = quantile(N, .975),
            D_lo = quantile(S, .025), D_hi = quantile(S, .975),
            .groups = "drop")
pa_dat <- agg %>% arrange(bin) %>% left_join(qs, by = "bin") %>%
  mutate(across(c(N, S, U_lo, U_hi, D_lo, D_hi), sm5))

pA <- ggplot(pa_dat, aes(x = age)) + band_rev() +
  geom_ribbon(aes(ymin = U_lo, ymax = U_hi), fill = COL_U, alpha = .13) +
  geom_ribbon(aes(ymin = D_lo, ymax = D_hi), fill = COL_D, alpha = .13) +
  geom_line(aes(y = N, color = "Upstream (I \u2192 C+D+H)"), linewidth = .7) +
  geom_line(aes(y = S, color = "Downstream (I \u2192 T+S+B+P)"), linewidth = .7) +
  scale_color_manual(values = c(
    "Upstream (I \u2192 C+D+H)"   = COL_U,
    "Downstream (I \u2192 T+S+B+P)" = COL_D)) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  labs(x = NULL, y = "Dispersal events per Ma", title = "A") +
  base_theme

# ===========================================================================
# Panel B: BSM 反转年龄直方图
# ===========================================================================
pB <- ggplot(data.frame(a = a50), aes(a)) + band_rev() +
  geom_histogram(binwidth = 0.75, fill = "gray60", color = "white", linewidth = .15) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  labs(x = NULL, y = "No. of BSMs",
       title = sprintf("B    reversal median = %.1f Ma  [%.1f \u2013 %.1f]", A50, LO, HI)) +
  base_theme

# ===========================================================================
# Panel C: 气候曲线 (δ18O + 分段断点，从 rds 加载)
# ===========================================================================
msc  <- clim_bp$ms; cic <- clim_bp$ci
psic <- msc$psi[1, "Est."]; ci_lo <- cic[1, 2]; ci_hi <- cic[1, 3]
cw <- d %>% filter(age < 30)
# fitted() 可能对 loaded segmented 对象失效，改用 predict
cw$fit <- predict(msc)

pC <- ggplot(d, aes(age, d18O)) + band_rev() +
  annotate("rect", xmin = ci_lo, xmax = ci_hi, ymin = -Inf, ymax = Inf,
           fill = "#E6AB02", alpha = .18) +
  geom_line(color = "gray35", linewidth = .5) +
  geom_line(data = cw, aes(age, fit), color = "#E6AB02", linewidth = .7) +
  geom_vline(xintercept = psic, linetype = "22", color = "#E6AB02", linewidth = .45) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  scale_y_reverse() +
  labs(x = NULL,
       y = expression(paste(delta^18, "O (\u2030)  [warmer \u2191]")),
       title = sprintf("C    d18O breakpoint = %.1f Ma  [%.1f \u2013 %.1f]", psic, ci_lo, ci_hi)) +
  base_theme

# ===========================================================================
# Panel D: 古地理重建条带 (15 / 10 / 5 / 0 Ma)
# ===========================================================================
pg_data <- file.path(PG_DIR, "data/nc6")
ages_pg  <- c(15, 10, 5, 0)
nc_files <- c(
  "15" = "Map06_PALEOMAP_6min_Middle_Miocene_15Ma.nc",
  "10" = "Map05_PALEOMAP_6min_middle_Late_Miocene_10Ma.nc",
  "5"  = "Map03_PALEOMAP_6min_Pliocene_5Ma.nc",
  "0"  = "Map01_PALEOMAP_6min_Holocene_0Ma.nc"
)
ext_asia <- ext(70, 145, -12, 45)

# 高程分级色板
pal_col <- c(
  "< -3000"      = "#08306B",
  "-3000 \u2013 -1000" = "#2171B5",
  "-1000 \u2013 -200"  = "#6BAED6",
  "-200 \u2013 0"      = "#C6DBEF",
  "0 \u2013 500"       = "#A8CFA0",
  "500 \u2013 1500"    = "#D9C79A",
  "1500 \u2013 3000"   = "#B08560",
  "> 3000"             = "#F2F2F2"
)

df_list <- list()
for (a in ages_pg) {
  fn <- file.path(pg_data, nc_files[as.character(a)])
  message("  读取 ", fn)
  r <- crop(rast(fn), ext_asia)
  df <- as.data.frame(r, xy = TRUE)
  names(df)[3] <- "elev"
  df$elev_cat <- cut(df$elev,
    breaks = c(-Inf, -3000, -1000, -200, 0, 500, 1500, 3000, Inf),
    labels = names(pal_col))
  df$age <- a
  df$strip <- paste0(a, " Ma")
  df_list[[as.character(a)]] <- df
}
df_all <- bind_rows(df_list)
df_all$strip <- factor(df_all$strip, levels = paste0(ages_pg, " Ma"))

pD <- ggplot(df_all, aes(x, y, fill = elev_cat)) +
  geom_raster() +
  geom_contour(aes(z = elev), breaks = 0, color = "gray20", linewidth = 0.15) +
  scale_fill_manual(values = pal_col, drop = FALSE) +
  facet_wrap(~strip, nrow = 1) +
  coord_fixed(1.05) +
  labs(x = NULL, y = NULL, title = "D") +
  theme_minimal(base_size = 7.5) +
  theme(
    axis.text       = element_blank(),
    axis.ticks      = element_blank(),
    panel.grid      = element_blank(),
    panel.border    = element_rect(fill = NA, color = "gray60", linewidth = 0.25),
    strip.text      = element_text(size = 7, face = "bold"),
    legend.position = "bottom",
    legend.title    = element_text(size = 7),
    legend.text     = element_text(size = 6.5),
    legend.key.size = unit(0.25, "cm"),
    plot.title      = element_text(size = 9, face = "bold")
  ) +
  guides(fill = guide_legend(
    title = "Elevation (m)", nrow = 1, override.aes = list(size = 0.5)))

# ===========================================================================
# 拼合 & 输出
# ===========================================================================
layout <- "
A
B
C
D
"

p_final <- pA + pB + pC + pD +
  plot_layout(design = layout, heights = c(2.0, 1.5, 1.5, 1.0))

out_pdf <- file.path(FIG_DIR, "Fig_4_NEW.pdf")
ggsave(out_pdf, p_final, width = 16, height = 24, units = "cm", device = cairo_pdf)
out_png <- file.path(FIG_DIR, "Fig_4_NEW.png")
ggsave(out_png, p_final, width = 16, height = 24, units = "cm", dpi = 300)
message("图已保存: ", out_pdf)
