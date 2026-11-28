#R script for both DP15,AF<0.3 (with and without rsID) and DP15,AF<0.3 without rsID
#DP15,AF<0.3 (with and without rsID)

library(readxl)
library(dplyr)
library(ggplot2)

# ---- Read data ----
input_path <- "/path/sample_DP15_0.3bed_substitution_consequence.xlsx"
output_dir <- "/path/"

df <- read_excel(input_path) %>%
  filter(Consequence != "TOTAL")   # drop the per-substitution summary rows

# ---- Order categories to match the reference figure ----
consequence_order <- c(consequence_order[consequence_order %in% unique(df$Consequence)],
                       setdiff(unique(df$Consequence), consequence_order))

# keep only the ones actually present in this dataset, same order
consequence_order <- consequence_order[consequence_order %in% unique(df$Consequence)]
df$Consequence <- factor(df$Consequence, levels = rev(consequence_order))  # rev() so top-to-bottom matches image

substitution_order <- c("A>C","A>G","A>T","C>A","C>G","C>T",
                        "G>A","G>C","G>T","T>A","T>C","T>G")
df$Substitution <- factor(df$Substitution, levels = substitution_order)

# ---- Build the bubble plot ----
p <- ggplot(df, aes(x = Substitution, y = Consequence,
                    size = n_variants, fill = Total_read_count)) +
  geom_point(shape = 21, color = "grey30", stroke = 0.3) +
  scale_fill_viridis_c(name = "Total\nread count") +
  scale_size_continuous(name = "n_variants", range = c(1, 12)) +
  labs(
    title = "ClairS-TO (somatic+AF<0.3+ BED genes) (Ts/Tv ratio= 1.80)",
    x = "Substitution",
    y = "Consequence"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# ---- Save ----
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
  filename = file.path(output_dir, "ClairS-TO_bubble_plot.png"),
  plot = p, width = 9, height = 6, dpi = 300
)

#DP15,AF<0.3 without rsID


library(readxl)
library(dplyr)
library(ggplot2)

# ---- Read data ----
input_path <- "/path/sample_norsid_substitution_consequence.xlsx"
output_dir <- "/path"

raw <- read_excel(input_path)

df <- raw %>%
  filter(Consequence != "TOTAL")   # drop the per-substitution summary rows

# ---- Ts/Tv ratio ----
# Using the known value directly rather than recomputing from this sheet's
# TOTAL rows, since that recomputation didn't match your reference figure.
ts_tv_ratio <- 2.2581

plot_title <- paste0("ClairS-TO (somatic+AF<0.3+ BED genes+No_rsID) (Ts/Tv ratio) = ", ts_tv_ratio)

# ---- Order categories to match the reference figure ----
consequence_order <- c(consequence_order[consequence_order %in% unique(df$Consequence)],
                       setdiff(unique(df$Consequence), consequence_order))

# keep only the ones actually present in this dataset, same order
consequence_order <- consequence_order[consequence_order %in% unique(df$Consequence)]
df$Consequence <- factor(df$Consequence, levels = rev(consequence_order))  # rev() so top-to-bottom matches image

substitution_order <- c("A>C","A>G","A>T","C>A","C>G","C>T",
                        "G>A","G>C","G>T","T>A","T>C","T>G")
df$Substitution <- factor(df$Substitution, levels = substitution_order)

# ---- Build the bubble plot ----
p <- ggplot(df, aes(x = Substitution, y = Consequence,
                    size = n_variants, fill = Total_read_count)) +
  geom_point(shape = 21, color = "grey30", stroke = 0.3) +
  scale_fill_viridis_c(name = "Total\nread count") +
  scale_size_continuous(name = "n_variants", range = c(1, 12)) +
  labs(
    title = plot_title,
    x = "Substitution",
    y = "Consequence"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# ---- Save ----
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Confirm the folder is actually there and writable before drawing anything
stopifnot(
  "Output directory does not exist / could not be created" = dir.exists(output_dir)
)

png_path <- file.path(output_dir, "ClairS-TO_norsid_bubble_plot.png")
pdf_path <- file.path(output_dir, "ClairS-TO_norsid_bubble_plot.pdf")

ggsave(
  filename = png_path,
  plot = p, width = 9, height = 6, dpi = 300,
  device = "png"     # force base grDevices png instead of ragg (fixes "agg could not write" errors)
)

# Optional: also save as PDF
ggsave(
  filename = pdf_path,
  plot = p, width = 9, height = 6,
  device = "pdf"
)

cat("Saved:\n", png_path, "\n", pdf_path, "\n")

#R script for alt depth Haplotypecaller Bubble plot

## ============================================================
## Bubble plot: Substitution types — HaplotypeCaller (germline) variants
## File: haplo_substitution_altdepth.xlsx
## Columns: Substitution | n_variants | Total_ALT_allele_depth
## size = n_variants (white legend bubbles, top legend)
## color = Total read depth (colour bar, bottom legend)
## Ts/Tv ratio = 2.03
## ============================================================

# install.packages(c("readxl", "ggplot2", "dplyr", "stringr"))
library(readxl)
library(ggplot2)
library(dplyr)
library(stringr)

## ---- 1. Config ----
input_file <- "/path/haplo_substitution_altdepth.xlsx"
output_dir <- "/path"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

tstv_ratio <- 2.03

sub_order <- c("A>C", "A>G", "A>T", "C>A", "C>G", "C>T",
               "G>A", "G>C", "G>T", "T>A", "T>C", "T>G")

## ---- 2. Read data ----
df <- read_excel(input_file, sheet = 1) %>%
  filter(Substitution != "TOTAL") %>%
  select(Substitution, n_variants, Total_ALT_allele_depth) %>%
  mutate(Substitution = toupper(str_trim(as.character(Substitution))))

## ---- 3. Flag unexpected labels instead of silently dropping them ----
unexpected <- setdiff(df$Substitution, sub_order)
if (length(unexpected) > 0) {
  warning("Unexpected substitution labels (dropped from plot): ",
          paste(unexpected, collapse = ", "))
}
df <- df %>% filter(Substitution %in% sub_order)
df$Substitution <- factor(df$Substitution, levels = sub_order[sub_order %in% df$Substitution])

## ---- 4. Bubble plot ----
# Bubbles are drawn with the default point shape and mapped to `colour`.
# Only the size-legend keys are switched to white circles with a black outline.
p <- ggplot(df, aes(x = Substitution, y = "Substitution type",
                    size = n_variants, colour = Total_ALT_allele_depth)) +
  geom_point(alpha = 0.9) +
  scale_size_area(max_size = 22, name = "n_variants") +
  scale_colour_viridis_c(
    name   = "Total read depth",
    labels = scales::label_number(scale_cut = scales::cut_short_scale())
  ) +
  guides(
    # size legend first (top): white bubbles with a thin black outline
    size = guide_legend(order = 1,
                        override.aes = list(shape = 21, fill = "white",
                                            colour = "black", alpha = 1)),
    # colour bar second (below)
    colour = guide_colourbar(order = 2)
  ) +
  labs(
    title = paste0("HaplotypeCaller — (Germline Variants) (Ts/Tv ratio = ", tstv_ratio, ")"),
    x = "Substitution type",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold", size = 24),   # larger heading (figure is shrunk in the A/B/C composite)
    legend.box = "vertical",
    legend.box.just = "left"
  )

# Height raised from 4.5 to 5.5 in so the two stacked legends fit
# (the "n_variants" legend title was being clipped at the top)
out_file <- file.path(output_dir, "bubble_haplo_substitution_altdepth.png")
ggsave(out_file, p, width = 11, height = 5.5, dpi = 300)

message("Saved: ", out_file)
