library(ggplot2)
library(cowplot)

df <- data.frame(
  subgenome = rep(c("A", "B"), each = 4),
  category = rep(c("Non-orthologous PADREs",
                   "Orthologous regions",
                   "Orthologous PADREs",
                   "Orthologous &\nhomologous PADREs"), 2),
  count = c(40777, 28968, 17922, 34335,
            43234, 32888, 21866, 34286)
)

df$category <- factor(df$category, levels = c(
  "Non-orthologous PADREs",
  "Orthologous regions",
  "Orthologous PADREs",
  "Orthologous &\nhomologous PADREs"
))

df$total <- ifelse(df$subgenome == "A",
                   sum(df$count[df$subgenome == "A"]),
                   sum(df$count[df$subgenome == "B"]))
df$pct <- df$count / df$total * 100

cols <- c("Non-orthologous PADREs"            = "#5B4B9E",
          "Orthologous regions"               = "#2E86C1",
          "Orthologous PADREs"                = "#27AE60",
          "Orthologous &\nhomologous PADREs"  = "#F39C12")

col_A <- "#967db1"
col_B <- "#7bb1a2"

p_stack <- ggplot(df, aes(x = subgenome, y = count, fill = category)) +
  geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.3) +
  geom_text(aes(label = paste0(formatC(count, format = "d", big.mark = ","),
                               "\n(", round(pct, 1), "%)")),
            position = position_stack(vjust = 0.5), size = 3) +
  scale_fill_manual(values = cols) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Number of PADREs", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

diff_df <- data.frame(
  category = levels(df$category),
  diff = df$pct[df$subgenome == "B"] - df$pct[df$subgenome == "A"]
)
diff_df$category <- factor(diff_df$category, levels = levels(df$category))
diff_df$direction <- ifelse(diff_df$diff > 0, "B > A", "A > B")

p_diff <- ggplot(diff_df, aes(x = diff, y = category, fill = direction)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0, linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.1f pp", diff),
                hjust = ifelse(diff > 0, -0.1, 1.1)),
            size = 3.5) +
  scale_fill_manual(values = c("B > A" = col_B, "A > B" = col_A)) +
  labs(x = "Difference (B% - A%)", y = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom") +
  xlim(-3.5, 3)

p1 <- plot_grid(p_stack, p_diff, ncol = 2, rel_widths = c(1, 1.3),
                align = "h", axis = "tb")

ggsave("Figure5_option1_v2.pdf", p1, width = 10, height = 5)
ggsave("Figure5_option1_v2.png", p1, width = 10, height = 5, dpi = 300, bg = "white")
