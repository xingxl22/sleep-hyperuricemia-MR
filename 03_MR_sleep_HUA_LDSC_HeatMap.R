table_LDSC <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/Table_1_LDSC_Results_0413.csv")

# ===== LDSC 遗传相关热图 (revised_version) =====
library(ggplot2)
library(dplyr)
library(cowplot)

# --------------------------------------------------
# 1. 数据准备
# --------------------------------------------------
traits <- c("Short Sleep", "BMI", "eGFR", "Urate")

# Lower triangle data
rg_df <- data.frame(
  Trait1 = c("BMI",        "eGFR",       "eGFR",      "Urate",     "Urate",      "Urate"),
  Trait2 = c("Short Sleep","Short Sleep", "BMI",       "Short Sleep","BMI",        "eGFR"),
  rg     = c(0.1421,        0.0238,       -0.0394,      0.0805,      0.3311,      -0.2484),
  se     = c(0.0266,        0.0254,        0.0206,      0.0335,      0.0350,       0.0448),
  p      = c(8.76e-8,       3.48e-1,       5.56e-2,     1.61e-2,     3.16e-21,     2.91e-8),
  is_diag = FALSE,
  stringsAsFactors = FALSE
)

# Add diagonal entries
diag_df <- data.frame(
  Trait1  = traits,
  Trait2  = traits,
  rg      = NA,
  se      = NA,
  p       = NA,
  is_diag = TRUE,
  stringsAsFactors = FALSE
)

rg_df <- rbind(rg_df, diag_df)

# 设置 factor 顺序
rg_df$Trait1 <- factor(rg_df$Trait1, levels = traits)
rg_df$Trait2 <- factor(rg_df$Trait2, levels = traits)

# 遗传度
h2_df <- data.frame(
  Trait = factor(traits, levels = traits),
  h2    = c(0.0501, 0.1257, 0.0769, 0.0999),
  se    = c(0.0022, 0.0052, 0.0052, 0.0099),
  p     = c("8.97e-113", "2.85e-130", "1.23e-49", "7.30e-24"),
  stringsAsFactors = FALSE
)

# --------------------------------------------------
# 2. 格式化标签
# --------------------------------------------------
# 显著性星号
rg_df$stars <- ifelse(is.na(rg_df$p), "",
                      ifelse(rg_df$p < 0.001, "***",
                             ifelse(rg_df$p < 0.01,  "**",
                                    ifelse(rg_df$p < 0.05,  "*", ""))))

# P 值科学计数法
format_p <- function(p) {
  if (is.na(p)) return("")
  if (p >= 0.01) {
    return(paste0("P=", formatC(p, format = "f", digits = 3)))
  } else {
    exp_val <- floor(log10(p))
    mantissa <- p / 10^exp_val
    return(paste0("P=", formatC(mantissa, format = "f", digits = 1), "e", exp_val))
  }
}
rg_df$p_label <- sapply(rg_df$p, format_p)

# rg 标签（带星号）
rg_df$rg_label <- ifelse(rg_df$is_diag, "1",
                         paste0(formatC(rg_df$rg, format = "f", digits = 3), rg_df$stars))

# SE 标签
rg_df$se_label <- ifelse(rg_df$is_diag, "",
                         paste0("(", formatC(rg_df$se, format = "f", digits = 3), ")"))

# 文字颜色
rg_df$text_color <- ifelse(rg_df$is_diag, "#999999",
                           ifelse(abs(rg_df$rg) > 0.22, "white", "grey10"))
rg_df$sub_color  <- ifelse(rg_df$is_diag, "#999999",
                           ifelse(abs(rg_df$rg) > 0.22, "white", "grey30"))

# 遗传度标签（百分数）
h2_df$h2_label <- paste0(formatC(h2_df$h2 * 100, format = "f", digits = 2), "%",
                         " \u00b1 ", 
                         formatC(h2_df$se * 100, format = "f", digits = 2), "%")

# --------------------------------------------------
# 3. 绘制热图（含对角线）
# --------------------------------------------------
# 分离对角线和非对角线数据
df_off  <- rg_df %>% filter(!is_diag)
df_diag <- rg_df %>% filter(is_diag)

p_heatmap <- ggplot() +
  # 对角线格子：灰色填充
  geom_tile(data = df_diag, aes(x = Trait2, y = Trait1),
            fill = "#E8E8E8", color = "white", linewidth = 1.2) +
  # 对角线文字
  geom_text(data = df_diag, aes(x = Trait2, y = Trait1, label = "1"),
            size = 4, color = "#999999", family = "sans") +
  # 下三角格子：按 rg 值填色
  geom_tile(data = df_off, aes(x = Trait2, y = Trait1, fill = rg),
            color = "white", linewidth = 1.2) +
  # rg 值 + 星号
  geom_text(data = df_off, aes(x = Trait2, y = Trait1, label = rg_label),
            size = 4.5, fontface = "bold", color = df_off$text_color,
            vjust = -0.6, family = "sans") +
  # SE
  geom_text(data = df_off, aes(x = Trait2, y = Trait1, label = se_label),
            size = 3.5, color = df_off$sub_color,
            vjust = 0.8, family = "sans") +
  # P 值
  geom_text(data = df_off, aes(x = Trait2, y = Trait1, label = p_label),
            size = 3, color = df_off$sub_color, fontface = "italic",
            vjust = 3, family = "sans") +
  # 配色
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-0.4, 0.4),
    name = expression(italic(r)[g]),
    breaks = seq(-0.4, 0.4, 0.2),
    guide = guide_colorbar(
      barwidth = 1.2, barheight = 10,
      title.position = "top",
      title.hjust = 0.5,
      frame.colour = "grey60",
      ticks.colour = "grey60"
    )
  ) +
  # 确保所有4个变量都显示
  scale_x_discrete(drop = FALSE, position = "bottom") +
  scale_y_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  coord_fixed() +
  theme_minimal(base_size = 13) +
  theme(
    text = element_text(family = "sans"),
    axis.text.x = element_text(size = 12, face = "bold", color = "grey20",
                               angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 12, face = "bold", color = "grey20"),
    panel.grid = element_blank(),
    # 图例不在这里显示，后面单独提取
    legend.position = "none",
    plot.margin = margin(10, 0, 10, 0)
  )

p_heatmap
# --------------------------------------------------
# 4. 右侧 h2 面板（与热图 y 轴对齐）
# --------------------------------------------------

p_h2 <- ggplot(h2_df, aes(y = Trait)) +
  geom_text(aes(x = 0.3, label = h2_label), size = 4, hjust = 0.5,
            family = "sans", color = "black") +
  geom_text(aes(x = 0.8, label = p), size = 4, hjust = 0.5,
            family = "sans", color = "black") +
  annotate("text", x = 0.3, y = 4.55,
           label = expression(italic(h)^2 ~ "\u00b1" ~ SE),
           size = 4, fontface = "bold", family = "sans", hjust = 0.5) +
  annotate("text", x = 0.8, y = 4.55,
           label = expression(italic(P)[italic(h)^2]),
           size = 4, fontface = "bold", family = "sans", hjust = 0.5) +
  scale_x_continuous(limits = c(0.02, 0.98), expand = c(0, 0)) +
  scale_y_discrete(drop = FALSE, limits = traits) +  # 关键：强制与热图相同顺序
  coord_cartesian(clip = "off") +
  theme_void(base_family = "sans") +
  theme(
    axis.text.y = element_blank(),
    plot.margin = margin(9, 0, 29, 0)    # 与热图的 plot.margin 上下一致
  )

p_h2

# --------------------------------------------------
# 5. 单独提取图例
# --------------------------------------------------
p_legend_src <- ggplot(df_off, aes(x = Trait2, y = Trait1, fill = rg)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-0.4, 0.4),
    name = expression(italic(r)[g]),
    breaks = seq(-0.4, 0.4, 0.2),
    guide = guide_colorbar(
      barwidth = 1.2, barheight = 10,
      title.position = "top",
      title.hjust = 0.5,
      frame.colour = "grey60",
      ticks.colour = "grey60"
    )
  ) +
  theme(
    legend.text = element_text(size = 10, family = "sans"),
    legend.title = element_text(size = 12, face = "bold", family = "sans")
  )

p_legend <- cowplot::get_legend(p_legend_src)

# --------------------------------------------------
# 6. 组合：热图（左） + h2面板（中） + 图例（右）
# --------------------------------------------------
p_combined <- plot_grid(
  p_h2,
  p_heatmap,
  p_legend,
  nrow = 1,
  rel_widths = c(0.35, 0.8, 0.15),
  align = "v",
  axis = "tb"
)
p_combined
# 添加标题和脚注
p_final <- ggdraw() +
  draw_plot(p_combined, 0, 0.05, 1, 0.88) +
  draw_label("Genetic Correlation Matrix (LDSC)",
             x = 0.42, y = 0.96,
             size = 15, fontface = "bold", fontfamily = "sans",
             hjust = 0.5) 

p_final
# --------------------------------------------------
# 7. 保存
# --------------------------------------------------
ggsave("ldsc_heatmap.pdf", p_final, width = 10, height = 4.5, dpi = 600)
