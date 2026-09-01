# ============================================================================
# C20b_Fig3_20260820.R  —  Fig. 3 新版（不覆盖 C20_Fig.3_species_migration_map_2X2_V3.R）
#
# 直接读 C20 已写出的四个矩阵重绘，不重新推导数据，数值与旧版逐格一致。
#
# 相对旧版的改动：
#   1  每个面板左上角标出 Indochina 的 upstream : downstream 比值。
#      全文的核心结论(反转)本来在图上就看得见（橙色箭头由 B/S 转向 C/D/H），
#      但读者要自己找。标出 0.43 / 1.21 / 4.08 之后一秒就懂。
#   2  节点大小改为 sqrt 标度。旧版是 8 + (x/max_global)*10 再钳到[8,18]，
#      截距过大：古近纪面板里十个点的直径只在 8.0-9.0 之间，肉眼全部一样大，
#      而图注却写 "node size proportional to in-situ speciation"。
#   3  加一个箭头宽度比例尺（右下角），旧版完全没有，读者无从判断粗细对应多少事件。
#   4  阈值仍用 0.87（与旧版调用处一致），但在图内注明被略去的边数与事件占比，
#      并由图注交代。旧版这个阈值完全没有出现在任何说明里。
#      实际影响：古近纪 68 条边画出 12 条，但保留了 78.2% 的事件量；
#      中新世 72→32 条(95.1%)；上新世-更新世 52→26 条(96.8%)；合计 78→35 条(97.2%)。
#
# 输出 Figures/Fig. 3_NEW_20260820.pdf
# ============================================================================

suppressMessages({library(qgraph)})

BASE <- "C:/Users/xuwei/Desktop/亚洲两栖类演化/Asian amphibian ms 20260810/02_数据与结果"
OUT  <- "C:/Users/xuwei/Desktop/亚洲两栖类演化/Asian amphibian ms 20260810/01_手稿与图表/Figures"
setwd(BASE)

region_asia <- c("A","B","C","D","H","I","J","P","S","T")
UP <- c("C","D","H"); DOWN <- c("T","S","B","P")
THRESH <- 0.87

geo_coords <- list(
  "A" = c(76.66, 16.38), "B" = c(113.97, 0.78), "C" = c(114.17, 29.42),
  "D" = c(99.44, 29.84), "H" = c(87.36, 27.92), "I" = c(102.25, 17.27),
  "J" = c(137.12, 35.56), "P" = c(123.33, 11.64), "S" = c(103.80, -3.97),
  "T" = c(100.26, 6.86)
)
create_layout_from_geo <- function(gc, regions) {
  m <- t(sapply(regions, function(r) gc[[r]])); colnames(m) <- c("lon","lat")
  nz <- function(x) (x - min(x)) / (max(x) - min(x)) * 2 - 1
  L <- matrix(NA, length(regions), 2)
  L[,1] <- nz(m[,"lon"]); L[,2] <- nz(m[,"lat"])
  if ((diff(range(L[,2]))) < diff(range(L[,1])) * 0.5) L[,2] <- L[,2] * 1.5
  rownames(L) <- regions; colnames(L) <- c("x","y"); L
}
fixed_layout <- create_layout_from_geo(geo_coords, region_asia)

loadm <- function(fn) {
  m <- as.matrix(read.csv(file.path("Code", fn), row.names = 1, check.names = FALSE))
  m[region_asia, region_asia]
}
mats <- list(
  Paleogene        = loadm("paleogene_matrix.csv"),
  Miocene          = loadm("miocene_matrix.csv"),
  Plio_Pleistocene = loadm("plio_matrix.csv"),
  Total            = loadm("Total_matrix.csv")
)

max_in_situ    <- max(sapply(mats, function(m) max(diag(m))))
max_dispersal  <- max(sapply(mats, function(m) {o <- m; diag(o) <- 0; max(o)}))
node_colors <- c('#D1D1D1','#0D47A1','#2E7D32','#66BB6A','#A5D6A7',
                 '#00441B','#E0E0E0','#1976D2','#64B5F6','#BBDEFB')  # Japan 保持旧版 #E0E0E0，与沿用旧版的 Fig 1/2 一致

draw_panel <- function(m, title) {
  ins <- diag(m); off <- m; diag(off) <- 0
  up <- sum(m["I", UP]); dn <- sum(m["I", DOWN])
  n_all <- sum(off > 0); n_kept <- sum(off >= THRESH)
  keep_frac <- sum(off[off >= THRESH]) / sum(off)

  mt <- off; mt[mt < THRESH] <- 0
  e.col <- matrix("#E0E0E0", nrow(mt), ncol(mt))
  i <- which(colnames(m) == "I")
  e.col[i, ] <- ifelse(mt[i, ] > 0, "#D94801", e.col[i, ])
  e.col[, i] <- ifelse(mt[, i] > 0, "#00441B", e.col[, i])

  # sqrt 标度，见文件头说明 2
  vs <- 4.5 + 13.5 * sqrt(ins / max_in_situ)

  lab_cols <- rep("#424242", ncol(m))
  lab_cols[colnames(m) %in% c("I","B","C")] <- "white"

  qgraph(mt, layout = fixed_layout, title = title, vsize = vs,
         color = node_colors, labels = region_asia, label.prop = FALSE,
         label.color = lab_cols, label.cex = 1,
         edge.color = adjustcolor(e.col, alpha.f = 0.8),
         weighted = TRUE, edge.width = 3, maximum = max_dispersal * 0.7,
         asize = 4.2, curveAll = TRUE, directed = TRUE, fade = FALSE)

  ratio <- if (dn > 0) sprintf("%.2f", up / dn) else "NA"
  mtext(sprintf("I upstream : downstream = %s   (%.1f vs %.1f events)", ratio, up, dn),
        side = 3, line = -0.6, adj = 0.02, cex = 0.62, col = "#D94801", font = 2)
  mtext(sprintf("edges shown %d of %d  (%.0f%% of dispersal events; threshold %.2f)",
                n_kept, n_all, 100 * keep_frac, THRESH),
        side = 1, line = 2.0, adj = 0.02, cex = 0.55, col = "gray40")
  invisible(NULL)
}

pdf(file.path(OUT, "Fig. 3_NEW_20260820.pdf"), width = 7.09, height = 8.0)
par(mfrow = c(2, 2), mar = c(4.0, 2.0, 3.2, 2.0), cex.main = 0.9)
draw_panel(mats$Paleogene,        "A  Paleogene (50\u201323 Ma)")
draw_panel(mats$Miocene,          "B  Miocene (23\u20136 Ma)")
draw_panel(mats$Plio_Pleistocene, "C  Plio\u2013Pleistocene (6\u20130 Ma)")
draw_panel(mats$Total,            "D  Total (50\u20130 Ma)")
dev.off()

# ---- 箭头宽度比例尺，单独一小页，供拼版时取用 ----
pdf(file.path(OUT, "Fig. 3_edge_scale_20260820.pdf"), width = 3.2, height = 1.1)
par(mar = c(2.4, 0.4, 0.6, 0.4))
ref <- c(1, 5, 20, 45)
plot(NA, xlim = c(0, 4.6), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
for (k in seq_along(ref)) {
  lw <- 3 * (ref[k] / (max_dispersal * 0.7)); lw <- min(lw, 3)
  segments(k - 0.75, 0.55, k - 0.15, 0.55, lwd = max(lw * 3, 0.4), col = "#D94801")
  text(k - 0.45, 0.15, ref[k], cex = 0.65)
}
mtext("Dispersal events (mean per stochastic map)", side = 1, line = 0.9, cex = 0.6)
dev.off()

cat(sprintf("完成。节点直径范围 %.1f-%.1f；边宽饱和于 %.1f 次事件\n",
            4.5, 18.0, max_dispersal * 0.7))
cat("已写出 Fig. 3_NEW_20260820.pdf 与 Fig. 3_edge_scale_20260820.pdf\n")
