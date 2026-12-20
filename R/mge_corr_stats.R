df_mge=mge_tables%>%
  mutate(Class=case_when(
    grepl("tnp|transpos|nt|insertion sequence|IS", Gene,ignore.case = TRUE)~ "Transposons",
    grepl("Plasmid", Copy, ignore.case = TRUE )~ "Plasmids",
    grepl("integrase|intI|recombinase|xer|excision", Category, ignore.case = TRUE )~ "Integrases", 
    TRUE~"Other Group"
  ))
df_mge$Genome2=df_mge$Genome
df_mge= df_mge%>%
  select(-Genome)

df_mge_unique <- df_mge %>% distinct(Genome2, .keep_all = TRUE)
system_subset_unique <- system_subset %>% distinct(Genome2, .keep_all = TRUE)

mge_phage=inner_join(x =df_mge_unique,
                     y =system_subset_unique, 
                     by=c("Genome2"))


classes=c("Plasmids", "Transposons", "Integrases")
stats= data.frame()
target_classes <- c("Plasmids", "Transposons", "Integrases")

# 2. Process everything in one efficient block
stats_results <- mge_phage %>%
  # Filter to your specific classes and remove NAs
  filter(Class %in% target_classes) %>%
  filter(!is.na(phage_pr), !is.na(presence)) %>%
  # Group by Class to perform the test on each subset automatically
  group_by(Class) %>%
  # Ensure each group has both levels of 'presence' and enough rows
  filter(n_distinct(presence) == 2, n() >= 3) %>%
  # Calculate the results
  summarise(
    n_samples = n(),
    # Using Wilcoxon as it handles the N > 5000 limit and non-normal data
    p_val = wilcox.test(phage_pr ~ presence)$p.value,
    median_phage = median(phage_pr),
    mean_phage = mean(phage_pr)
  )

# 3. View your final table
print(stats_results)

for (i in target_classes) {
  
  # 1. Filter and clean
  test_data <- mge_phage %>%
    filter(Class == i) %>%
    filter(!is.na(phage_pr), !is.na(presence)) %>%
    mutate(presence_num = as.numeric(as.factor(presence)))
  
  if (nrow(test_data) < 3) next
  
  # 2. Downsample for plotting (50k is perfect for a 6M row dataset)
  plot_sub <- test_data %>% sample_n(min(nrow(test_data), 50000))
  
  # 3. Open a PNG file "device"
  # This tells R: "Don't show this on screen, send it to this file."
  png_filename <- paste0("Regression_Plot_", i, ".png")
  png(filename = png_filename, width = 800, height = 600, res = 120)
}
#Define the bootstrap function
boot_mean <- function(data, indices) {
  # We use drop = TRUE to ensure we get a simple numeric vector
  return(mean(data[indices, "phage_score", drop = TRUE]))
}

# 2. Initialize results list
boot_results_list <- list()

# 3. Loop using your EXACT labels: "Presence" and "Absence"
target_classes <- c("Integrases", "Plasmids", "Transposons")
target_presence <- c("Presence", "Absence")

for (cl in target_classes) {
  for (pres in target_presence) {
    
    # Filtering with exact string matching
    sub_data <- mge_genome_summary %>% 
      filter(Class == cl, presence == pres)
    
    # Diagnostic message to track progress
    message(paste("Processing:", cl, "-", pres, "| Genomes found:", nrow(sub_data)))
    
    if(nrow(sub_data) >= 5) {
      # Run the bootstrap
      b <- boot(data = sub_data, statistic = boot_mean, R = 1000)
      
      # Calculate Percentile Confidence Interval
      boot_ci <- boot.ci(b, type = "perc")
      
      # Store in a clean data frame
      boot_results_list[[paste(cl, pres)]] <- data.frame(
        Class = cl, 
        Presence = pres, 
        Mean = b$t0, 
        Lower_CI = boot_ci$percent[4], 
        Upper_CI = boot_ci$percent[5]
      )
    }
  }
}

# 4. Combine and Plot
boot_results_final <- bind_rows(boot_results_list)

if (nrow(boot_results_final) > 0) {
  ggplot(boot_results_final, aes(x = Presence, y = Mean, fill = Presence)) +
    geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
    geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), width = 0.2, size = 0.8) +
    facet_wrap(~Class) +
    theme_minimal() +
    scale_fill_manual(values = c("Absence" = "#FFFFCC", "Presence" = "#99D8C9")) +
    labs(
      title = "Mean Phage Scores by MGE Class",
      subtitle = "Bootstrap 95% Confidence Intervals (Genome-Level)",
      y = "Mean Phage Abundance",
      x = ""
    )
} else {
  print("Check your console messages; something is still preventing matches.")
}


library(boot)
# 1. Summarize by SUM instead of Mean
mge_genome_sum <- mge_phage %>%
  filter(Class %in% c("Plasmids", "Transposons", "Integrases")) %>%
  filter(!is.na(phage_pr), !is.na(presence)) %>%
  group_by(Genome2, Class, presence) %>%
  summarise(total_phage = sum(phage_pr, na.rm = TRUE), .groups = "drop")

# 2. Bootstrap Function for Sum
boot_sum <- function(data, indices) {
  return(mean(data[indices, "total_phage", drop = TRUE]))
}

boot_results_list <- list()
p_label_list <- list()

for (cl in unique(mge_genome_sum$Class)) {
  # Calculate P-value for this class using SUM
  class_data <- mge_genome_sum %>% filter(Class == cl)
  p_val <- wilcox.test(total_phage ~ presence, data = class_data)$p.value
  
  # Convert p-value to stars
  sig_label <- case_when(p_val < 0.001 ~ "***", p_val < 0.01 ~ "**", 
                         p_val < 0.05 ~ "*", TRUE ~ "ns")
  
  p_label_list[[cl]] <- data.frame(Class = cl, label = sig_label)
  
  for (pres in c("Presence", "Absence")) {
    sub_data <- class_data %>% filter(presence == pres)
    
    if(nrow(sub_data) >= 5) {
      b <- boot(data = sub_data, statistic = boot_sum, R = 1000)
      ci <- boot.ci(b, type = "perc")
      
      boot_results_list[[paste(cl, pres)]] <- data.frame(
        Class = cl, Presence = pres,
        Mean_Sum = b$t0,
        Lower_CI = ci$percent[4], Upper_CI = ci$percent[5]
      )
    }
  }
}

boot_final <- bind_rows(boot_results_list)
p_labels <- bind_rows(p_label_list)


# Determine y-position for labels (slightly above the highest error bar)
y_max <- max(boot_final$Upper_CI) * 1.1

ggplot(boot_final, aes(x = Presence, y = Mean_Sum, fill = Presence)) +
  geom_bar(stat = "identity", alpha = 0.8, width = 0.7, color = "white") +
  geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), width = 0.2, size = 0.8) +
  facet_wrap(~Class) +
  theme_minimal() +
  scale_fill_manual(values = c("Absence" = "maroon", "Presence" = "#008080")) +
  
  # Add the Significance Stars
  geom_text(data = p_labels, aes(x = 1.5, y = y_max, label = label), 
            inherit.aes = FALSE, size = 7, fontface = "bold") +
  
  labs(
    y = "Total Phage Count (Sum per Genome)",
    x = ""
  ) +
  theme(legend.position = "none")

mge_density=mge_phage %>%
  filter(Class %in% c("Plasmids", "Transposons", "Integrases")) %>%
  group_by(Genome2, Class) %>%
  summarise(mge_count = n(), .groups = "drop")


genome_phage <- mge_phage %>%
  group_by(Genome2) %>%
  summarise(total_phage = sum(phage_pr, na.rm = TRUE), .groups = "drop")

library(ggpubr)
density_df <- left_join(mge_density, genome_phage, by = "Genome2")
ggplot(density_df, aes(x = mge_count, y = total_phage)) +
  geom_point(alpha = 0.3, color = "navyblue", size = 1.5) +
  geom_smooth(method = "lm", color = "#FFFFCC", fill = "darkcyan", alpha = 0.2) +
  facet_wrap(~Class, scales = "free_x") +
  # This line adds the R and p-value automatically
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top") +
  theme_bw() +
  scale_y_continuous(labels = scales::scientific) + # Makes the large numbers readable
  labs(
    x = "Count per Genome",
    y = "Total Phage Score"
  ) +
  theme(strip.background = element_rect(fill = "#FFFFCC"),
        strip.text = element_text(face = "bold"))