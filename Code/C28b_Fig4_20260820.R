# ============================================================================
# C28b_Fig4_20260820.R  —  Fig. 4 新版（不覆盖 C28_Fig4_update.R）
#
# 相对旧版的改动：
#   A  改画「上游占比」及其 BSM 分位带，横线 0.5。这正是 logistic 分析建模的量，
#      比两条计数曲线更能显示方向反转（旧版红蓝置信带全程重叠）。
#   B  逐 BSM 反转年龄直方图（沿用）。
#   C  上下游计数曲线（原 A 面板），配色改为与 Fig 1/2 一致：
#      绿 = 北向大陆（C+D+H），蓝 = 南向岛屿（T+S+B+P）。
#   D  δ18O 与分段断点（沿用）。
#   E  古地理 30 / 15 / 10 Ma，独立成排并标出年龄，不再作为 A 的无标签插图。
#   全部面板补 x 轴标题；"per Ma" 改 "per Myr"；面板标题里的 d18O 改 δ18O。
#
# 输出 Figures/Fig_4_NEW_20260820.pdf/.png，旧图保留在 Figures/历史版本_20260820/
# ============================================================================

suppressMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
  library(zoo); library(patchwork); library(terra); library(segmented)
})

MAIN    <- "C:/Users/xuwei/Desktop/亚洲两栖类演化/Asian amphibian ms 20260810"
BP_DIR  <- file.path(MAIN, "02_数据与结果/补充分析_断点与时序_20260810")
PG_DIR  <- file.path(MAIN, "02_数据与结果/补充分析_古地理_20260810")
FIG_DIR <- file.path(MAIN, "01_手稿与图表/Figures")

bp   <- readRDS(file.path(BP_DIR, "results/breakpoint_v2.rds"))
agg  <- bp$agg; per <- bp$per; cnt <- bp$cnt
d    <- read_csv(file.path(BP_DIR, "results/series_with_climate.csv"), show_col_types = FALSE)
clim_bp <- readRDS(file.path(BP_DIR, "results/climate_bp.rds"))

a50 <- per$age50[!is.na(per$age50)]
A50 <- median(a50); LO <- quantile(a50, .025); HI <- quantile(a50, .975)

# ---- 配色：与 Fig 1/2 一致 ----
COL_UP   <- "#2E7D32"   # 北向大陆（Southern China / Hengduan / Himalaya 的绿系）
COL_DOWN <- "#1976D2"   # 南向岛屿（Thai-Malay / Sumatra-Java / Borneo / Philippines 的蓝系）
COL_CI   <- "#636363"
COL_CLIM <- "#E6AB02"

sm5 <- function(x) rollapply(x, 5, mean, align = "center", fill = NA, partial = TRUE)

base_theme <- theme_minimal(base_size = 8.5) +
  theme(
    axis.text        = element_text(color = "black"),
    axis.line        = element_line(color = "black", linewidth = 0.35),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.2),
    panel.border     = element_rect(fill = NA, color = "gray70", linewidth = 0.3),
    legend.position  = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.key       = element_blank(),
    legend.title     = element_blank(),
    legend.key.size  = unit(0.3, "cm"),
    plot.title       = element_text(size = 9, face = "bold")
  )

band_rev <- function() list(
  annotate("rect", xmin = LO, xmax = HI, ymin = -Inf, ymax = Inf,
           fill = COL_CI, alpha = 0.08),
  geom_vline(xintercept = A50, linetype = "22", color = COL_CI, linewidth = 0.45)
)

XAX <- list(scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)),
            labs(x = "Age (Ma)"))

# ===========================================================================
# Panel A  上游占比
#   逐 BSM 先做 5 Myr 平滑，再算 p = N/(N+S)，最后跨 BSM 取中位数与 2.5-97.5%。
#   事件密度过低的分箱（平滑后 < 0.5 次/Myr，约早于 31 Ma）不予绘制，
#   因为那里的占比由个位数事件决定，取值只在 0 与 1 之间跳动。
# ===========================================================================
MINDENS <- 0.5
prop <- cnt %>% group_by(bsm) %>% arrange(bin) %>%
  mutate(Ns = sm5(N), Ss = sm5(S),
         p  = ifelse(Ns + Ss > 0, Ns / (Ns + Ss), NA_real_)) %>%
  ungroup() %>%
  group_by(bin) %>%
  summarise(p_med = median(p, na.rm = TRUE),
            p_lo  = quantile(p, .025, na.rm = TRUE),
            p_hi  = quantile(p, .975, na.rm = TRUE),
            dens  = mean(Ns + Ss, na.rm = TRUE), .groups = "drop") %>%
  mutate(age = bin + 0.5) %>%
  filter(dens >= MINDENS)

cat(sprintf("A 面板绘制区间: %.1f - %.1f Ma (共 %d 个分箱)\n",
            min(prop$age), max(prop$age), nrow(prop)))

pA <- ggplot(prop, aes(age)) +
  annotate("rect", xmin = Inf, xmax = -Inf, ymin = 0.5, ymax = 1,
           fill = COL_UP, alpha = 0.04) +
  annotate("rect", xmin = Inf, xmax = -Inf, ymin = 0, ymax = 0.5,
           fill = COL_DOWN, alpha = 0.04) +
  band_rev() +
  geom_hline(yintercept = 0.5, linetype = "solid", color = "gray45", linewidth = 0.35) +
  geom_ribbon(aes(ymin = p_lo, ymax = p_hi), fill = COL_UP, alpha = 0.15) +
  geom_line(aes(y = p_med), color = COL_UP, linewidth = 0.8) +
  annotate("text", x = 43, y = 0.93, hjust = 0, size = 2.5, color = COL_UP,
           label = "upstream-dominated") +
  annotate("text", x = 43, y = 0.07, hjust = 0, size = 2.5, color = COL_DOWN,
           label = "downstream-dominated") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  XAX +
  labs(y = "Proportion of emigration\ndirected upstream", title = "A") +
  base_theme + theme(legend.position = "none")

# ===========================================================================
# Panel B  逐 BSM 反转年龄
# ===========================================================================
pB <- ggplot(data.frame(a = a50), aes(a)) + band_rev() +
  geom_histogram(binwidth = 0.75, fill = "gray60", color = "white", linewidth = .15) +
  XAX +
  labs(y = "No. of BSMs",
       title = sprintf("B    reversal median = %.1f Ma  [%.1f \u2013 %.1f]", A50, LO, HI)) +
  base_theme

# ===========================================================================
# Panel C  上下游计数曲线（原 A 面板，重新配色）
# ===========================================================================
qs <- cnt %>% group_by(bin) %>%
  summarise(U_lo = quantile(N, .025), U_hi = quantile(N, .975),
            D_lo = quantile(S, .025), D_hi = quantile(S, .975), .groups = "drop")
pc_dat <- agg %>% arrange(bin) %>% left_join(qs, by = "bin") %>%
  mutate(across(c(N, S, U_lo, U_hi, D_lo, D_hi), sm5))

pC <- ggplot(pc_dat, aes(x = age)) + band_rev() +
  geom_ribbon(aes(ymin = U_lo, ymax = U_hi), fill = COL_UP,   alpha = .13) +
  geom_ribbon(aes(ymin = D_lo, ymax = D_hi), fill = COL_DOWN, alpha = .13) +
  geom_line(aes(y = N, color = "Upstream (I \u2192 C+D+H)"),     linewidth = .7) +
  geom_line(aes(y = S, color = "Downstream (I \u2192 T+S+B+P)"), linewidth = .7) +
  scale_color_manual(values = c("Upstream (I \u2192 C+D+H)"     = COL_UP,
                                "Downstream (I \u2192 T+S+B+P)" = COL_DOWN)) +
  XAX +
  labs(y = "Dispersal events per Myr", title = "C") +
  base_theme

# ===========================================================================
# Panel D  δ18O
# ===========================================================================
msc  <- clim_bp$ms; cic <- clim_bp$ci
psic <- msc$psi[1, "Est."]; ci_lo <- cic[1, 2]; ci_hi <- cic[1, 3]
cw <- d %>% filter(age < 30); cw$fit <- predict(msc)

pD <- ggplot(d, aes(age, d18O)) + band_rev() +
  annotate("rect", xmin = ci_lo, xmax = ci_hi, ymin = -Inf, ymax = Inf,
           fill = COL_CLIM, alpha = .18) +
  geom_line(color = "gray35", linewidth = .5) +
  geom_line(data = cw, aes(age, fit), color = COL_CLIM, linewidth = .7) +
  geom_vline(xintercept = psic, linetype = "22", color = COL_CLIM, linewidth = .45) +
  scale_x_reverse(limits = c(45, 0), breaks = seq(0, 45, 5)) +
  scale_y_reverse() +
  labs(x = "Age (Ma)",
       y = expression(paste(delta^18, "O (\u2030)  [warmer \u2191]")),
       title = sprintf("D    %s breakpoint = %.1f Ma  [%.1f \u2013 %.1f]",
                       "\u03b4\u00b9\u2078O", psic, ci_lo, ci_hi)) +
  base_theme

# ===========================================================================
# Panel E  古地理 30 / 15 / 10 Ma，独立成排并标出年龄
# ===========================================================================
pg_data <- file.path(PG_DIR, "data/nc6")
ages_pg <- c(30, 15, 10)
nc_files <- c(
  "30" = "Map08_PALEOMAP_6min_Late_Oligocene_30Ma.nc",
  "15" = "Map06_PALEOMAP_6min_Middle_Miocene_15Ma.nc",
  "10" = "Map05_PALEOMAP_6min_middle_Late_Miocene_10Ma.nc"
)
avail <- list.files(pg_data)
for (a in names(nc_files)) if (!nc_files[a] %in% avail) {
  hit <- grep(paste0("_", a, "Ma\\.nc$"), avail, value = TRUE)
  if (length(hit)) nc_files[a] <- hit[1] else stop("找不到 ", a, " Ma 的 nc 文件")
}
cat("使用的古地理文件:\n"); print(nc_files)

ext_asia <- ext(70, 145, -12, 45)
pal_col <- c("< -3000" = "#08306B", "-3000 \u2013 -1000" = "#2171B5",
             "-1000 \u2013 -200" = "#6BAED6", "-200 \u2013 0" = "#C6DBEF",
             "0 \u2013 500" = "#A8CFA0", "500 \u2013 1500" = "#D9C79A",
             "1500 \u2013 3000" = "#B08560", "> 3000" = "#F2F2F2")

df_list <- list()
for (a in ages_pg) {
  r <- crop(rast(file.path(pg_data, nc_files[as.character(a)])), ext_asia)
  df <- as.data.frame(r, xy = TRUE); names(df)[3] <- "elev"
  df$elev_cat <- cut(df$elev, breaks = c(-Inf, -3000, -1000, -200, 0, 500, 1500, 3000, Inf),
                     labels = names(pal_col))
  df$strip <- paste0(a, " Ma"); df_list[[as.character(a)]] <- df
}
df_all <- bind_rows(df_list)
df_all$strip <- factor(df_all$strip, levels = paste0(ages_pg, " Ma"))

pE <- ggplot(df_all, aes(x, y, fill = elev_cat)) +
  geom_raster() +
  geom_contour(aes(z = elev), breaks = 0, color = "gray20", linewidth = 0.15) +
  scale_fill_manual(values = pal_col, drop = FALSE) +
  facet_wrap(~strip, nrow = 1) +
  coord_fixed(1.05) +
  labs(x = NULL, y = NULL, title = "E") +
  theme_minimal(base_size = 7.5) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "gray60", linewidth = 0.25),
        strip.text = element_text(size = 8, face = "bold"),
        legend.position = "bottom",
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.25, "cm"),
        plot.title = element_text(size = 9, face = "bold")) +
  guides(fill = guide_legend(title = "Elevation (m)", nrow = 1,
                             override.aes = list(size = 0.5)))

# ===========================================================================
p_final <- pA + pB + pC + pD + pE +
  plot_layout(design = "A\nB\nC\nD\nE", heights = c(2.0, 1.1, 1.6, 1.5, 1.5))

out_pdf <- file.path(FIG_DIR, "Fig_4_NEW_20260820.pdf")
ggsave(out_pdf, p_final, width = 16, height = 23, units = "cm", device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig_4_NEW_20260820.png"), p_final,
       width = 16, height = 23, units = "cm", dpi = 200)
message("图已保存: ", out_pdf)
