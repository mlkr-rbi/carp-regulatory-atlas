library(ggplot2)
library(patchwork)

# Colors
col_A <- "#967db1"  # purple - Subgenome A
col_B <- "#7bb1a2"  # teal   - Subgenome B

# Data
stages <- c("DO", "SH", "ES", "MS", "LS", "PH")
df <- data.frame(
  Stage = factor(stages, levels = stages),
  Enh_A = c(4500, 4500, 3500, 9500, 8000, 5500),
  Enh_B = c(5000, 5000, 4500, 10000, 8500, 6000),
  TSS_A = c(10500, 10500, 10000, 10500, 10000, 10000),
  TSS_B = c(12000, 12000, 11500, 12500, 12000, 11500),
  Enh_A_pct = c(11, 11, 4.5, 4.5, 4, 2.5),
  Enh_B_pct = c(14, 13, 8, 7.5, 7, 5.5),
  TSS_A_pct = c(6.5, 7.5, 6.5, 6.5, 5.5, 4.5),
  TSS_B_pct = c(10, 10.5, 9.5, 10, 8.5, 8)
)

# --- Dodged bar plots for total numbers ---

# Reshape for enhancers
df_enh <- data.frame(
  Stage = rep(df$Stage, 2),
  Subgenome = rep(c("A", "B"), each = nrow(df)),
  Total = c(df$Enh_A, df$Enh_B)
)

p1 <- ggplot(df_enh, aes(x = Stage, y = Total, fill = Subgenome)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c("A" = col_A, "B" = col_B)) +
  scale_y_continuous(limits = c(0, 15000), breaks = seq(0, 15000, 5000),
                     labels = scales::comma) +
  labs(y = "Enhancers", title = "Total number of homeologous\nPADREs and regions") +
  theme_classic() +
  theme(legend.position = c(0.15, 0.85),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        plot.title = element_text(size = 10))

# Reshape for TSS
df_tss <- data.frame(
  Stage = rep(df$Stage, 2),
  Subgenome = rep(c("A", "B"), each = nrow(df)),
  Total = c(df$TSS_A, df$TSS_B)
)

p2 <- ggplot(df_tss, aes(x = Stage, y = Total, fill = Subgenome)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c("A" = col_A, "B" = col_B)) +
  scale_y_continuous(limits = c(0, 15000), breaks = seq(0, 15000, 5000),
                     labels = scales::comma) +
  labs(y = "TSS") +
  theme_classic() +
  theme(legend.position = "none",
        axis.title.x = element_blank())

# --- Area plots for % of homeologous regions ---
# A plotted on top of B (A in front, B behind)

p3 <- ggplot(df) +
  geom_area(aes(x = as.numeric(Stage), y = Enh_B_pct, fill = "B"), alpha = 0.5) +
  geom_area(aes(x = as.numeric(Stage), y = Enh_A_pct, fill = "A"), alpha = 0.5) +
  scale_fill_manual(values = c("A" = col_A, "B" = col_B)) +
  scale_x_continuous(breaks = 1:6, labels = stages) +
  scale_y_continuous(limits = c(0, 15), breaks = seq(0, 15, 5)) +
  labs(y = "Enhancers", title = "% of homeologous regions") +
  theme_classic() +
  theme(legend.position = "none",
        axis.title.x = element_blank(),
        plot.title = element_text(size = 10))

p4 <- ggplot(df) +
  geom_area(aes(x = as.numeric(Stage), y = TSS_B_pct, fill = "B"), alpha = 0.5) +
  geom_area(aes(x = as.numeric(Stage), y = TSS_A_pct, fill = "A"), alpha = 0.5) +
  scale_fill_manual(values = c("A" = col_A, "B" = col_B)) +
  scale_x_continuous(breaks = 1:6, labels = stages) +
  scale_y_continuous(limits = c(0, 15), breaks = seq(0, 15, 5)) +
  labs(y = "TSS") +
  theme_classic() +
  theme(legend.position = "none",
        axis.title.x = element_blank())

# Combine: 2x2 layout
combined <- (p1 | p3) / (p2 | p4)

ggsave("Figure4f_replot.pdf", combined, width = 7, height = 5)
ggsave("Figure4f_replot.png", combined, width = 7, height = 5, dpi = 300)
message("Saved Figure4f_replot.pdf and .png")
