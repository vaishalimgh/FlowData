# Peter van Galen and Vaishali Kaushal, 261216
# Between-patient coefficient of variation (CV) of cell type proportions, as in Burel et al. 2017
# CV = SD / mean, expressed as a percentage

# Load libraries
library(ggplot2)
library(patchwork)
library(ggrepel)

# Set working directory & clear environment
repo_root <- system("git rev-parse --show-toplevel", intern = T)
setwd(paste0(repo_root, "/AnalysisVaishali"))
rm(list = ls())

# Load flow results & define cell types of interest
flow_df <- read.csv("../Merged_Flow_Data.csv", check.names = F)
all_cells <- colnames(flow_df)[c(25,26,29:31,33,36:39,41:59)]

# Define columns
cd45_col  <- "CD45"
cell_cols <- setdiff(all_cells, "CD45")

# Calculate proportions (cell count / CD45 count)
prop_data <- flow_df
for (col in cell_cols) {
  prop_data[, col] <- as.numeric(flow_df[, col]) / as.numeric(flow_df[, cd45_col])
}


# Coefficient of variation -----------------------------------------------------

cv_df <- do.call(rbind, lapply(cell_cols, function(cell) {
  x <- prop_data[, cell]
  data.frame(Cell  = cell,
             N     = sum(!is.na(x)),
             Mean  = mean(x, na.rm = TRUE),
             SD    = sd(x, na.rm = TRUE),
             CV    = 100 * sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE))
}))

# Summary across cell types
message("CV range: ", round(min(cv_df$CV), 1), "-", round(max(cv_df$CV), 1), "%")
message("CV median: ", round(median(cv_df$CV), 1), "%")


# Bar plot ---------------------------------------------------------------------

# Order cell types by CV
cv_df$Cell <- factor(cv_df$Cell, levels = cv_df$Cell[order(cv_df$CV)])

# Top panel: CV per cell type
p_cv <- ggplot(cv_df, aes(x = Cell, y = CV)) +
  geom_col(fill = "#457B9D") +
  ylab("Coefficient of\nVariation (%)") +
  ggtitle("Between-Patient Variability of Cell Type Proportions") +
  theme_bw() +
  theme(
    plot.title       = element_text(size = 18, hjust = 0.5, face = "bold"),
    axis.title       = element_text(size = 14, face = "bold"),
    axis.title.x     = element_blank(),
    axis.text.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# Bottom panel: mean frequency per cell type (log scale)
p_mean <- ggplot(cv_df, aes(x = Cell, y = Mean * 100)) +
  geom_point(colour = "#E63946", size = 3) +
  scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  xlab("Cell Type") +
  ylab("Mean frequency\n(% of CD45+)") +
  theme_bw() +
  theme(
    axis.title       = element_text(size = 14, face = "bold"),
    axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 10),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# Combine panels
p <- p_cv / p_mean + plot_layout(heights = c(2, 1))


# CV vs. mean frequency --------------------------------------------------------

# Rarer populations tend to vary more. Fit log10(CV) ~ log10(mean) and flag cell types that deviate from the trend
cv_df$Mean_pct <- cv_df$Mean * 100
fit <- lm(log10(CV) ~ log10(Mean_pct), data = cv_df)
cv_df$Ratio <- cv_df$CV / 10^fitted(fit)

# Classify (symmetric on the log scale: <0.75x or >1/0.75 = 1.33x the trend)
cv_df$Stability <- ifelse(cv_df$Ratio < 0.75, "More stable than expected",
                          ifelse(cv_df$Ratio > 1 / 0.75, "Less stable than expected", "Near trend"))
cv_df$label <- ifelse(cv_df$Stability != "Near trend", gsub("_", " ", cv_df$Cell), "")

p_fit <- ggplot(cv_df, aes(x = Mean_pct, y = CV, colour = Stability)) +
  geom_abline(intercept = coef(fit)[1], slope = coef(fit)[2], linetype = "dashed", colour = "grey40") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = label), size = 4, max.overlaps = Inf, box.padding = 0.5,
                  segment.color = "grey50", segment.size = 0.3, show.legend = FALSE) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_manual(values = c(
    "More stable than expected" = "#457B9D",
    "Less stable than expected" = "#E63946",
    "Near trend"                = "grey60"
  )) +
  xlab("Mean frequency (% of CD45+)") +
  ylab("Coefficient of Variation (%)") +
  ggtitle(paste0("CV vs. Mean Frequency (R² = ", round(summary(fit)$r.squared, 2), ")")) +
  theme_bw() +
  theme(
    plot.title       = element_text(size = 16, hjust = 0.5, face = "bold"),
    axis.title       = element_text(size = 14, face = "bold"),
    aspect.ratio     = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.title     = element_blank()
  )


# Save outputs -----------------------------------------------------------------

out_dir <- "06_Coefficient_of_Variation"
dir.create(out_dir, showWarnings = FALSE)
ggsave(file.path(out_dir, "CV_Barplot.pdf"), p, device = "pdf", width = 8, height = 8)
ggsave(file.path(out_dir, "CV_vs_Mean.pdf"), p_fit, device = "pdf", width = 9, height = 6)
write.csv(cv_df[order(cv_df$CV), c("Cell", "N", "Mean", "SD", "CV")], file.path(out_dir, "CV_Table.csv"), row.names = FALSE)
