# Vaishali Kaushal and Peter van Galen, 261202
# Generate a demographic table for the merged flow data, and save as PDF via Word.


# Load libraries
library(tidyverse)
library(flextable)
library(officer)

# Set working directory
repo_root <- system("git rev-parse --show-toplevel", intern = T)
setwd(paste0(repo_root, "/AnalysisVaishali"))

# Clear environment variables
rm(list = ls())

# Load flow data
merged_data <- read.csv("../Merged_Flow_Data.csv")
n_total <- nrow(merged_data)
cat("Loaded", n_total, "rows and", ncol(merged_data), "columns\n")

#  Helper functions 
find_col <- function(pattern) {
  hits <- grep(pattern, names(merged_data), ignore.case = TRUE, value = TRUE)
  if (length(hits) != 1) {
    stop("Pattern '", pattern, "' matched ", length(hits), " columns: ",
         paste(hits, collapse = ", "),
         "\nAvailable columns:\n", paste(names(merged_data), collapse = "\n"))
  }
  hits
}

# Count Yes/No (or Checked/Unchecked) in a column, ignoring case and stray spaces.
# Warns if Yes + No does not add up to the number of patients.
count_yes_no <- function(col) {
  x <- tolower(trimws(merged_data[[col]]))
  yes <- sum(x %in% c("yes", "checked"))
  no  <- sum(x %in% c("no", "unchecked"))
  if (yes + no != n_total) {
    warning("Column '", col, "': ", n_total - yes - no,
            " value(s) are neither Yes/No nor Checked/Unchecked. Values found: ",
            paste(unique(merged_data[[col]]), collapse = ", "))
  }
  c(yes = yes, no = no)
}

# -- Continuous variables
age_col <- find_col("^Age$")
bmi_col <- find_col("^BMI$")

age_mean <- round(mean(merged_data[[age_col]], na.rm = TRUE), 1)
age_sd   <- round(sd(merged_data[[age_col]],   na.rm = TRUE), 1)
bmi_mean <- round(mean(merged_data[[bmi_col]], na.rm = TRUE), 1)
bmi_sd   <- round(sd(merged_data[[bmi_col]],   na.rm = TRUE), 1)

# -- Sex 
sex_col <- find_col("^Sex$")
sex_x   <- tolower(trimws(merged_data[[sex_col]]))
sex_female <- sum(sex_x == "female")
sex_male   <- sum(sex_x == "male")
if (sex_female + sex_male != n_total) {
  warning("Sex column has unexpected values: ",
          paste(unique(merged_data[[sex_col]]), collapse = ", "))
}

# -- Binary variables: label, column pattern 
binary_vars <- tribble(
  ~label,                                        ~pattern,
  "Smoking",                                     "^Smoking$",
  "Diabetes",                                    "^Diabetes$",
  "Hypertension",                                "^Hypertension$",
  "Hyperlipidemia",                              "^Hyperlipidemia$",
  "Hypothyroidism",                              "^Hypothyroidism$",
  "Peripheral Vascular Disease",                 "^Peripheral.vascular.disease$",
  "Stroke",                                      "^Stroke$",
  "History of Cancer",                           "^History.of.cancer$",
  "Autoimmune Disease",                          "^Autoimmune.disease$",
  "History of Thrombosis / Pulmonary Embolism",  "^History.of.thrombosis",
  "Coronary Artery Disease",                     "^Coronary.artery.disease$",
  "Valve Disease",                               "^Valve.disease$",
  "Heart Failure",                               "^Heart.failure$",
  "Endocarditis",                                "^Endocarditis$",
  "Atherosclerosis",                             "^Atherosclerosis$"
)

counts <- t(sapply(binary_vars$pattern, function(p) count_yes_no(find_col(p))))

# -- Build data frame 
table1 <- data.frame(
  num      = as.character(1:(3 + nrow(binary_vars))),
  variable = c("Sex Assigned at Birth", "Age at Enrollment", "BMI",
               binary_vars$label),
  yes      = c(paste0(sex_female, " (Female)"),
               paste0(age_mean, " \u00b1 ", age_sd, " years"),
               paste0(format(bmi_mean, nsmall = 1), " \u00b1 ",
                      format(bmi_sd, nsmall = 1)),
               as.character(counts[, "yes"])),
  no       = c(paste0(sex_male, " (Male)"),
               "",   # will be merged
               "",   # will be merged
               as.character(counts[, "no"])),
  stringsAsFactors = FALSE
)
n_rows <- nrow(table1)

print(table1)

# -- Build flextable 
ft <- flextable(table1) %>%
  
  # Column headers
  set_header_labels(
    num      = "Variable No.",
    variable = "Variable",
    yes      = "Number \u201cYes\u201d",
    no       = "Number \u201cNo\u201d"
  ) %>%
  
  # TRUE cell merge for Age and BMI rows (rows 2 and 3) across yes+no columns
  merge_at(i = 2, j = 3:4) %>%
  merge_at(i = 3, j = 3:4) %>%
  
  # Font - Times New Roman throughout
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 12, part = "all") %>%
  
  # Header styling: dark blue background, white bold text
  bg(bg = "#2E4057", part = "header") %>%
  color(color = "white", part = "header") %>%
  bold(part = "header") %>%
  
  # Alternating row shading
  bg(i = seq(1, n_rows, 2), bg = "#EAF2F8", part = "body") %>%
  bg(i = seq(2, n_rows, 2), bg = "#D6E4F0", part = "body") %>%
  
  # Center-align merged Age/BMI cells
  align(i = 2:3, j = 3, align = "center", part = "body") %>%
  
  # General alignment
  align(j = 1,   align = "center", part = "all") %>%
  align(j = 2,   align = "left",   part = "body") %>%
  align(j = 3:4, align = "center", part = "body") %>%
  align(j = 2:4, align = "center", part = "header") %>%
  
  # Column widths (inches)
  width(j = 1, width = 0.8) %>%
  width(j = 2, width = 3.2) %>%
  width(j = 3, width = 1.6) %>%
  width(j = 4, width = 1.6) %>%
  
  # Row height
  height_all(height = 0.3) %>%
  
  # Clean border styling
  border_outer(part = "all",
               fp_border(color = "#2E4057", width = 1.5)) %>%
  border_inner_h(part = "body", fp_border(color = "#AAAAAA", width = 0.5)) %>%
  border_inner_v(part = "all",  fp_border(color = "#2E4057", width = 1))

# Save as Word document --------------------------------------------------------
doc <- read_docx() %>%
  body_add_flextable(ft)

print(doc, target = "Demographic_Table2.docx")
