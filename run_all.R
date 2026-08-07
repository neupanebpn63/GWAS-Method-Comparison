##############################################################
# Systematic Comparison of GWAS Methods in Wheat
#
# Bipin Neupane
# Washington State University
#
# R version: 4.3.1
#
# This script reproduces all analyses and figures
# presented in the accompanying manuscript.
##############################################################

# Load required libraries
library(zoo)
library(tidyr)
library(ggplot2)
library(dplyr)
library(agricolae)
library(gridExtra)  
library(pracma)
library(writexl)
library(data.table)

# Source GAPIT and lab functions
source("http://zzlab.net/GAPIT/gapit_functions.txt")
source("http://zzlab.net/StaGen/2020/R/G2P.R")

# Set working directory
setwd("path/to/directory")

# Read VCF file (replace with your file path)
vcf_file <- "C:/path/to/gen.vcf"
vcf <- fread(vcf_file, header = TRUE, skip = "#CHROM")  # Skip comments if present

# Extract map info (GM)
myGM <- vcf[, .(SNP = ID, Chromosome = `#CHROM`, Position = POS)]

# Extract genotype data
geno_cols <- names(vcf)[10:ncol(vcf)]  # Sample columns (SD07W041, etc.)
geno <- vcf[, ..geno_cols]  # Subset genotype columns

# Convert genotypes to numeric (0, 1, 2, NA)
convert_geno <- function(x) {
  sapply(strsplit(x, "/"), function(g) {
    if (length(g) == 1 || g[1] == ".") return(NA)  # Missing data
    sum(as.numeric(g))  # 0/0 = 0, 0/1 = 1, 1/1 = 2
  })
}

myGD_numeric <- as.data.frame(lapply(geno, convert_geno))
rownames(myGD_numeric) <- myGM$SNP  # Optional: for reference

# Add Taxa column (first column required by GAPIT)
myGD <- data.frame(Taxa = geno_cols, t(myGD_numeric), stringsAsFactors = FALSE)

# Save files
write.table(myGM, "myGM.txt", row.names = FALSE, quote = FALSE, sep = "\t")
write.table(myGD, "myGD.txt", row.names = FALSE, quote = FALSE, sep = "\t")

# Step 1: Load and Clean Data
myGD <- read.table("myGD.txt", header = TRUE, check.names = FALSE)
myGM <- read.table("myGM.txt", header = TRUE)

# Filter SNPs with >50% missingness
missing_rate <- colMeans(is.na(myGD[,-1]))
keep_snps <- names(missing_rate)[missing_rate <= 0.5]
myGD <- myGD[, c("Taxa", keep_snps)]
myGM <- myGM[myGM$SNP %in% keep_snps, ]

# Impute NAs in myGD
myGD[,-1][is.na(myGD[,-1])] <- 1

# Fix myGM Chromosomes (1A, 1B, 1D to 7A, 7B, 7D)
myGM$Chromosome <- as.character(myGM$Chromosome)
unique_chrs <- unique(myGM$Chromosome)
chr_map <- c("1A", "1B", "1D", "2A", "2B", "2D", "3A", "3B", "3D", "4A", "4B", "4D", 
             "5A", "5B", "5D", "6A", "6B", "6D", "7A", "7B", "7D")
for (i in 1:length(unique_chrs)) {
  myGM$Chromosome[myGM$Chromosome == unique_chrs[i]] <- chr_map[i]
}
myGM$Chromosome <- factor(myGM$Chromosome, levels = chr_map[1:length(unique_chrs)])
myGM$Position <- as.numeric(myGM$Position)
myGD <- myGD[, c("Taxa", keep_snps)]

# Define GWAS methods
methods <- c("GLM", "MLM", "CMLM", "SUPER", "MLMM", "ECMLM", "FarmCPU", "BLINK")

# Number of replications
num_reps <- 12  

# Window sizes for mapping resolution
window_sizes <- c(1e0, 1e3, 1e4, 1e5)

# Step 2: Run Replicates 
set.seed(99164)

# Storage for results
statRep <- list()
gwas_results <- list()
timing <- list()
trueQTNs <- list()

for (method in methods) {
  statRep[[method]] <- list()
  gwas_results[[method]] <- list()
  timing[[method]] <- numeric(num_reps)
  trueQTNs[[method]] <- list()
  
  for (rep in 1:num_reps) {
    # Simulate phenotype
    mySim <- G2P(X = myGD[,-1], h2 = 0.7, alpha = 1, NQTN = 10, distribution = "norm")
    Y <- data.frame(Taxa = myGD$Taxa, Trait = mySim$y)
    
    # Run GWAS using GAPIT
    start_time <- Sys.time()
    myGAPIT <- GAPIT(
      Y = Y,
      GD = myGD,
      GM = myGM,
      PCA.total = 3,
      model = method,
      file.output = FALSE
    )
    end_time <- Sys.time()
    
    # Store timing
    timing[[method]][rep] <- as.numeric(difftime(end_time, start_time, units = "secs"))
    
    # Prepare GWAS results for GAPIT.FDR.TypeI
    myGWAS <- myGAPIT$GWAS
    
    # Calculate power, FDR, Type I error, and AUC
    stat <- GAPIT.FDR.TypeI(
      WS = window_sizes,
      GM = myGM,
      seqQTN = mySim$QTN.position,
      GWAS = myGWAS,
      maxOut = 100,
      MaxBP = 1e10
    )
    
    statRep[[method]][[rep]] <- stat
    gwas_results[[method]][[rep]] <- myGWAS
    trueQTNs[[method]][[rep]] <- myGM$SNP[mySim$QTN.position]
  }
}

# Step 3: Extract Power, FDR, Type I Error, and AUC
metrics_data_full <- data.frame(
  Method = character(),
  Window_Size = numeric(),
  Replicate = integer(),
  Threshold = integer(),
  Power = numeric(),
  FDR = numeric(),
  Type1_Error = numeric(),
  AUC_FDR = numeric(),
  AUC_Type1 = numeric(),
  stringsAsFactors = FALSE
)

for (method in methods) {
  for (rep in 1:num_reps) {
    stat <- statRep[[method]][[rep]]
    for (w in 1:length(window_sizes)) {
      ws <- window_sizes[w]
      
      # Extract Power, FDR, TypeI
      power <- if (is.matrix(stat$Power) || is.data.frame(stat$Power)) {
        stat$Power[, w, drop = TRUE]
      } else {
        stat$Power
      }
      
      fdr <- if (is.matrix(stat$FDR) || is.data.frame(stat$FDR)) {
        stat$FDR[, w, drop = TRUE]
      } else {
        stat$FDR
      }
      
      type1 <- if (is.matrix(stat$TypeI) || is.data.frame(stat$TypeI)) {
        stat$TypeI[, w, drop = TRUE]
      } else {
        stat$TypeI
      }
      
      auc_fdr <- stat$AUC.FDR[w]
      auc_type1 <- stat$AUC.T1[w]
      
      actual_length <- min(length(power), length(fdr), length(type1))
      
      # Add to metrics_data_full
      for (i in 1:actual_length) {
        metrics_data_full <- rbind(metrics_data_full, data.frame(
          Method = method,
          Window_Size = ws,
          Replicate = rep,
          Threshold = i,
          Power = power[i],
          FDR = fdr[i],
          Type1_Error = type1[i],
          AUC_FDR = auc_fdr,
          AUC_Type1 = auc_type1,
          stringsAsFactors = FALSE
        ))
      }
    }
  }
}

# Aggregate metrics for AUC plots
metrics_agg <- metrics_data_full %>%
  group_by(Method, Replicate, Window_Size) %>%
  summarise(
    Power = mean(Power, na.rm = TRUE),
    FDR = mean(FDR, na.rm = TRUE),
    Type1_Error = mean(Type1_Error, na.rm = TRUE),
    AUC_FDR = mean(AUC_FDR, na.rm = TRUE),
    AUC_Type1 = mean(AUC_Type1, na.rm = TRUE),
    .groups = "drop"
  )

# Step 4: T-tests and Mean Separation for AUCs
auc_fdr_subset <- metrics_agg %>% 
  filter(abs(Window_Size - 1e0) < 1e-6) %>%
  group_by(Method, Replicate) %>%
  summarise(AUC_FDR = mean(AUC_FDR, na.rm = TRUE), .groups = "drop")

auc_type1_subset <- metrics_agg %>% 
  filter(abs(Window_Size - 1e0) < 1e-6) %>%
  group_by(Method, Replicate) %>%
  summarise(AUC_Type1 = mean(AUC_Type1, na.rm = TRUE), .groups = "drop")

# T-tests for AUC_FDR
t_test_results_auc_fdr <- combn(methods, 2, FUN = function(pair) {
  method1 <- pair[1]
  method2 <- pair[2]
  data1 <- auc_fdr_subset$AUC_FDR[auc_fdr_subset$Method == method1]
  data2 <- auc_fdr_subset$AUC_FDR[auc_fdr_subset$Method == method2]
  
  t_result <- t.test(data1, data2)
  data.frame(Method1 = method1, Method2 = method2, P_Value = t_result$p.value)
}, simplify = FALSE)

t_test_results_auc_fdr <- bind_rows(t_test_results_auc_fdr[!sapply(t_test_results_auc_fdr, is.null)])

# ANOVA and Tukey's test for AUC_FDR
auc_fdr_aov <- aov(AUC_FDR ~ Method, data = auc_fdr_subset)
auc_fdr_tukey <- HSD.test(auc_fdr_aov, "Method", alpha = 0.05)

# T-tests for AUC_Type1
t_test_results_auc_type1 <- combn(methods, 2, FUN = function(pair) {
  method1 <- pair[1]
  method2 <- pair[2]
  data1 <- auc_type1_subset$AUC_Type1[auc_type1_subset$Method == method1]
  data2 <- auc_type1_subset$AUC_Type1[auc_type1_subset$Method == method2]
  
  t_result <- t.test(data1, data2)
  data.frame(Method1 = method1, Method2 = method2, P_Value = t_result$p.value)
}, simplify = FALSE)

t_test_results_auc_type1 <- bind_rows(t_test_results_auc_type1[!sapply(t_test_results_auc_type1, is.null)])

# ANOVA and Tukey's test for AUC_Type1
auc_type1_aov <- aov(AUC_Type1 ~ Method, data = auc_type1_subset)
auc_type1_tukey <- HSD.test(auc_type1_aov, "Method", alpha = 0.05)

# Step 5: AUC Boxplots with Mean Separation
# Calculate mean AUC for sorting
auc_fdr_means <- auc_fdr_subset %>%
  group_by(Method) %>%
  summarise(Mean_AUC_FDR = mean(AUC_FDR, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(Mean_AUC_FDR))

auc_type1_means <- auc_type1_subset %>%
  group_by(Method) %>%
  summarise(Mean_AUC_Type1 = mean(AUC_Type1, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(Mean_AUC_Type1))

# Reorder Method factor levels
auc_fdr_subset$Method <- factor(auc_fdr_subset$Method, levels = auc_fdr_means$Method)
auc_type1_subset$Method <- factor(auc_type1_subset$Method, levels = auc_type1_means$Method)

# AUC_FDR Boxplot
auc_fdr_summary <- auc_fdr_subset %>%
  group_by(Method) %>%
  summarise(Mean_AUC_FDR = mean(AUC_FDR, na.rm = TRUE), .groups = "drop") %>%
  left_join(data.frame(Method = rownames(auc_fdr_tukey$groups), Group = auc_fdr_tukey$groups$groups), by = "Method")

fdr_label_data <- auc_fdr_subset %>%
  group_by(Method) %>%
  summarise(Max_AUC = max(AUC_FDR, na.rm = TRUE)) %>%
  left_join(auc_fdr_summary, by = "Method") %>%
  mutate(Label_Pos = Max_AUC + 0.05 * (max(Max_AUC, na.rm = TRUE) - min(Max_AUC, na.rm = TRUE)))

auc_fdr_plot <- ggplot(auc_fdr_subset, aes(x = Method, y = AUC_FDR, fill = Method)) +
  geom_boxplot() +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 3, fill = "white") +
  geom_text(data = fdr_label_data, aes(x = Method, y = Label_Pos, label = Group), 
            vjust = -0.5, color = "red", size = 5) +
  labs(title = "AUC: Power vs FDR", x = "Method", y = "AUC") +
  theme_minimal() +
  scale_fill_manual(values = rainbow(length(methods))) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_cartesian(ylim = c(0, max(fdr_label_data$Label_Pos, na.rm = TRUE) + 0.1))

ggsave("AUC_PowerFDR_BoxPlot.png", auc_fdr_plot, width = 10, height = 6)

# AUC_Type1 Boxplot
auc_type1_summary <- auc_type1_subset %>%
  group_by(Method) %>%
  summarise(Mean_AUC_Type1 = mean(AUC_Type1, na.rm = TRUE), .groups = "drop") %>%
  left_join(data.frame(Method = rownames(auc_type1_tukey$groups), Group = auc_type1_tukey$groups$groups), by = "Method")

type1_label_data <- auc_type1_subset %>%
  group_by(Method) %>%
  summarise(Max_AUC = max(AUC_Type1, na.rm = TRUE)) %>%
  left_join(auc_type1_summary, by = "Method") %>%
  mutate(Label_Pos = Max_AUC + 0.05 * (max(Max_AUC, na.rm = TRUE) - min(Max_AUC, na.rm = TRUE)))

auc_type1_plot <- ggplot(auc_type1_subset, aes(x = Method, y = AUC_Type1, fill = Method)) +
  geom_boxplot() +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 3, fill = "white") +
  geom_text(data = type1_label_data, aes(x = Method, y = Label_Pos, label = Group), 
            vjust = -0.5, color = "red", size = 5) +
  labs(title = "AUC: Power vs Type I Error", x = "Method", y = "AUC") +
  theme_minimal() +
  scale_fill_manual(values = rainbow(length(methods))) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_cartesian(ylim = c(0, max(type1_label_data$Label_Pos, na.rm = TRUE) + 0.1))

ggsave("AUC_PowerType1_BoxPlot.png", auc_type1_plot, width = 10, height = 6)

# Step 6: Timing Bar Graph with Error Bars and Mean Separation
timing_df <- data.frame(
  Method = rep(methods, each = num_reps),
  Time = unlist(timing)
)

# T-tests for timing
t_test_results_time <- combn(methods, 2, FUN = function(pair) {
  method1 <- pair[1]
  method2 <- pair[2]
  data1 <- timing_df$Time[timing_df$Method == method1]
  data2 <- timing_df$Time[timing_df$Method == method2]
  
  t_result <- t.test(data1, data2)
  data.frame(Method1 = method1, Method2 = method2, P_Value = t_result$p.value)
}, simplify = FALSE)

t_test_results_time <- bind_rows(t_test_results_time[!sapply(t_test_results_time, is.null)])

# Calculate means and standard deviations
timing_summary <- timing_df %>%
  group_by(Method) %>%
  summarize(mean_time = mean(Time, na.rm = TRUE),
            sd_time = sd(Time, na.rm = TRUE), .groups = "drop")

# ANOVA and Tukey's test for timing
time_aov <- aov(Time ~ Method, data = timing_df)
time_tukey <- HSD.test(time_aov, "Method", alpha = 0.05)

# Extract mean separation letters
timing_summary$group <- time_tukey$groups[order(rownames(time_tukey$groups)), "groups"]
timing_summary <- timing_summary %>% arrange(desc(mean_time))

# Create time bar graph
time_plot <- ggplot(timing_summary, aes(x = Method, y = mean_time, fill = Method)) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = mean_time - sd_time, ymax = mean_time + sd_time), width = 0.2) +
  geom_text(aes(label = group, y = mean_time + sd_time + 1), size = 5, color = "red") +
  theme_minimal() +
  scale_fill_manual(values = rainbow(length(methods))) +
  labs(title = "Computational Time by GWAS Method", y = "Time (seconds)") +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("Time_Bar_Graph.png", time_plot, width = 10, height = 6)

# Step 7: FDR vs Power and Type I Error vs Power Plots
# Subset for window size = 1e0 and average across replicates
metrics_subset_full <- metrics_data_full %>%
  filter(abs(Window_Size - 1e0) < 1e-6) %>%
  group_by(Method, Threshold) %>%
  summarise(
    Power = mean(Power, na.rm = TRUE),
    FDR = mean(FDR, na.rm = TRUE),
    Type1_Error = mean(Type1_Error, na.rm = TRUE),
    .groups = "drop"
  )

# Sort Method factor levels by AUC_FDR and AUC_Type1
metrics_subset_full$Method_FDR <- factor(metrics_subset_full$Method, levels = auc_fdr_means$Method)
metrics_subset_full$Method_Type1 <- factor(metrics_subset_full$Method, levels = auc_type1_means$Method)

# Create plotting function
create_plot <- function(data, x_var, y_var, color_var, title, x_label, y_label) {
  ggplot(data, aes(x = !!x_var, y = !!y_var, color = !!color_var)) +
    geom_line() +
    geom_point() +
    labs(title = title, x = x_label, y = y_label) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5), legend.position = "right") +
    scale_color_manual(values = rainbow(length(methods)))
}

# Create Power vs FDR plot
power_fdr_plot <- create_plot(metrics_subset_full, quo(FDR), quo(Power), quo(Method_FDR),
                              "Power vs FDR", "FDR", "Power")
ggsave("Power_vs_FDR.png", power_fdr_plot, width = 8, height = 6)

# Create Power vs Type I Error plot
power_type1_plot <- create_plot(metrics_subset_full, quo(Type1_Error), quo(Power), quo(Method_Type1),
                                "Power vs Type I Error", "Type I Error", "Power")
ggsave("Power_vs_Type1.png", power_type1_plot, width = 8, height = 6)

# Step 8: Stacked Manhattan Plots 
m <- nrow(myGM)
color_vector <- rep(c('#EC5f67', '#FAC863', '#99C794', '#6699CC', '#C594C5'), length.out = length(unique(myGM$Chromosome)))

# Individual Manhattan Plots
for (method in methods) {
  gwas_df <- gwas_results[[method]][[1]]
  if (!is.null(gwas_df) && nrow(gwas_df) > 0) {
    p_vals <- gwas_df$P.value
    p_vals <- pmax(p_vals, 1e-10)
    log_p <- -log10(p_vals)
    
    png(filename = paste0("Manhattan_", method, ".png"), width = 12, height = 8, units = "in", res = 300)
    plot(log_p ~ seq(1:m), col = color_vector[as.numeric(factor(myGM$Chromosome))], 
         xlab = "Chromosome", ylab = "-log10(P)", main = paste("Manhattan Plot -", method),
         xaxt = "n", pch = 20)
    abline(h = -log10(0.05/nrow(myGM)), lty = "dashed", col = "red")
    
    chr_midpoints <- tapply(seq(1:m), myGM$Chromosome, function(x) mean(x))
    axis(1, at = chr_midpoints, labels = names(chr_midpoints), las = 2)
    
    qtn_pos <- trueQTNs[[method]][[1]]
    abline(v = which(myGM$SNP %in% qtn_pos), lty = 2, col = "gray")
    dev.off()
  }
}

# Stacked Manhattan Plot
png("Comparative_Manhattan.png", width = 12, height = 8 * 2, units = "in", res = 300)
par(mfrow = c(length(methods), 1), mar = c(3, 4, 2, 1))  
for (method in rev(methods)) {
  gwas_df <- gwas_results[[method]][[1]]
  if (!is.null(gwas_df) && nrow(gwas_df) > 0) {
    p_vals <- gwas_df$P.value
    p_vals <- pmax(p_vals, 1e-10)
    log_p <- -log10(p_vals)
    
    plot(log_p ~ seq(1:m), col = color_vector[as.numeric(factor(myGM$Chromosome))], 
         xlab = "Chromosome", ylab = "-log10(P)", main = method,
         xaxt = "n", pch = 20)
    abline(h = -log10(0.05/nrow(myGM)), lty = "dashed", col = "red")
    axis(1, at = chr_midpoints, labels = names(chr_midpoints), las = 2)
    qtn_pos <- trueQTNs[[method]][[1]]
    abline(v = which(myGM$SNP %in% qtn_pos), lty = 2, col = "gray")
  }
}
dev.off()

# Step 9: Stacked QQ Plots
create_qqplot <- function(gwas_df, method_name) {
  p_vals <- gwas_df$P.value
  p_vals <- p_vals[!is.na(p_vals)]
  
  observed <- sort(p_vals)
  expected <- ppoints(length(observed))
  
  qq_df <- data.frame(
    observed = -log10(observed),
    expected = -log10(expected)
  )
  
  ggplot(qq_df, aes(x = expected, y = observed)) +
    geom_point(alpha = 0.7) +
    geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
    labs(x = "Expected -log10(p)", y = "Observed -log10(p)", title = paste("QQ Plot -", method_name)) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}

qq_plots <- list()
for (method in methods) {
  gwas_df <- gwas_results[[method]][[1]]
  qq_plots[[method]] <- create_qqplot(gwas_df, method)
}

qq_grid <- gridExtra::grid.arrange(grobs = qq_plots[!sapply(qq_plots, is.null)], ncol = 2)
ggsave("QQ_Plots_Grid.png", qq_grid, width = 12, height = 12, dpi = 300)

# Export data to Excel
data_to_export <- list(
  "AUC_FDR" = auc_fdr_subset,
  "AUC_Type1" = auc_type1_subset,
  "Timing" = timing_df,
  "Metrics_Subset_Full" = metrics_subset_full
)

write_xlsx(data_to_export, path = "metrics_data_extended.xlsx")
