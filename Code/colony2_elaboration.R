# Greece paternity analysis
# COLONY2 output elaboration

library(dplyr)
library(tidyr)
library(purrr)
library(writexl)
library(ggplot2) 
library(stringr)
library(paletteer)
library(lme4)


setwd('/Users/riccardopiccinno/Library/CloudStorage/GoogleDrive-riccardo.piccinno@unipv.it/Il mio Drive/PostDoc/zanzare_grecia/paternity_analysis/greece_4ssr/')

############################################################
# input generation: removing umatched alleles with mothers #
############################################################

col_names <- c("ID", "Ae16_a", "Ae16_b", "Ae9_a", "Ae9_b", "Ae3_a", "Ae3_b")
mothers <- read.table("../mothers_genotype_results.txt", header = FALSE, col.names = col_names, stringsAsFactors = FALSE)
offspring <- read.table("../offspring_genotypes.txt", header = FALSE, col.names = col_names, stringsAsFactors = FALSE)

mothers <- mothers %>%
  mutate(across(-ID, ~ ifelse(. == 137, 136, .)))

offspring <- offspring %>%
  mutate(across(-ID, ~ ifelse(. == 137, 136, .)))

offspring <- offspring %>%
  mutate(BaseID = sub("_n$", "", ID)) %>%
  arrange(BaseID, desc(ID)) %>%
  distinct(BaseID, .keep_all = TRUE) %>%
  dplyr::select(-BaseID)

offspring <- offspring %>%
  mutate(MotherID = str_extract(ID, "^[^_]+"))

mothers$ID <- as.character(mothers$ID)
offspring$MotherID <- as.character(offspring$MotherID)

corrected_offspring <- offspring %>%
  # Merge mother genotypes to the offspring rows based on MotherID
  left_join(mothers, by = c("MotherID" = "ID"), suffix = c("_off", "_mom")) %>%
  
  # Locus Ae16 Check
  mutate(
    Ae16_match = (Ae16_a_off == Ae16_a_mom) | (Ae16_a_off == Ae16_b_mom) |
      (Ae16_b_off == Ae16_a_mom) | (Ae16_b_off == Ae16_b_mom),
    # If no match is found, replace both alleles with 0, otherwise keep original
    Ae16_a_off = ifelse(!Ae16_match, 0, Ae16_a_off),
    Ae16_b_off = ifelse(!Ae16_match, 0, Ae16_b_off)
  ) %>%
  
  # Locus Ae9 Check
  mutate(
    Ae9_match = (Ae9_a_off == Ae9_a_mom) | (Ae9_a_off == Ae9_b_mom) |
      (Ae9_b_off == Ae9_a_mom) | (Ae9_b_off == Ae9_b_mom),
    Ae9_a_off = ifelse(!Ae9_match, 0, Ae9_a_off),
    Ae9_b_off = ifelse(!Ae9_match, 0, Ae9_b_off)
  ) %>%
  
  # Locus Ae3 Check
  mutate(
    Ae3_match = (Ae3_a_off == Ae3_a_mom) | (Ae3_a_off == Ae3_b_mom) |
      (Ae3_b_off == Ae3_a_mom) | (Ae3_b_off == Ae3_b_mom),
    Ae3_a_off = ifelse(!Ae3_match, 0, Ae3_a_off),
    Ae3_b_off = ifelse(!Ae3_match, 0, Ae3_b_off)
  )

final_offspring_table <- corrected_offspring %>%
  dplyr::select(ID, Ae16_a_off, Ae16_b_off, Ae9_a_off, Ae9_b_off, Ae3_a_off, Ae3_b_off)

write.table(
  final_offspring_table, 
  "corrected_offspring_genotypes.txt", 
  sep = "\t", 
  quote = FALSE, 
  row.names = FALSE, 
  col.names = FALSE
)

#########################################
### output processing and elaboration ###
#########################################

df <- read.csv("greece_4ssr.DadGenotype", check.names = FALSE, stringsAsFactors = FALSE)

df$FatherID <- gsub("^\\*", "", df$FatherID)

df <- bind_rows(
  lapply(1:5, function(i) {
    df %>%
      dplyr::select(
        FatherID,
        MarkerID,
        Allele1 = paste0("Est", i, "-Allele1"),
        Allele2 = paste0("Est", i, "-Allele2"),
        Prob = paste0("Prob", i)
      ) %>%
      filter(!is.na(Prob))
  })
)

df_filtered <- df %>%
  filter(Prob > 0.2) %>%
  mutate(Genotype = paste(Allele1, Allele2, sep = "/")) %>%
  dplyr::select(FatherID, MarkerID, Genotype)

final_combinations <- df_filtered %>%
  split(.$FatherID) %>%
  map_dfr(function(sub_df) {
    marker_list <- split(sub_df$Genotype, sub_df$MarkerID)
    combos <- expand.grid(marker_list, stringsAsFactors = FALSE)
    combos$FatherID <- sub_df$FatherID[1]
    return(combos)
  }) %>%
  relocate(FatherID) %>%
  arrange(as.numeric(FatherID))

# produce most likely father estimate
final_most_heterozygous <- final_combinations %>%
  rowwise() %>%
  mutate(
    Het_Count = sum(!grepl("^([0-9]+)/\\1$", c_across(-FatherID)) & !is.na(c_across(-FatherID)))
  ) %>%
  ungroup() %>%
  group_by(FatherID) %>%
  slice_max(order_by = Het_Count, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(-Het_Count)

df_config <- read.table("greece_4ssr.BestConfig_Ordered", header = TRUE, stringsAsFactors = FALSE, comment.char = "")
df_config$FatherID <- gsub("^\\*", "", df_config$FatherID)

valid_fathers <- df_config %>%
  count(FatherID, name = "Total_Offspring") %>%
  filter(Total_Offspring > 1) %>%
  pull(FatherID)

final_most_heterozygous <- final_most_heterozygous %>%
  filter(FatherID %in% valid_fathers)

df_config <- df_config %>%
  filter(FatherID %in% valid_fathers)

write_xlsx(final_most_heterozygous, path = "estimated_father_genotypes.xlsx")

father_contributions <- df_config %>%
  separate(
    col = OffspringID, 
    into = c("Extracted_MotherID", "EggCycle", "Individual_OffspringID"), 
    sep = "_", 
    extra = "merge", 
    remove = FALSE
  ) %>%
  group_by(Extracted_MotherID, EggCycle, FatherID) %>%
  summarise(
    Progeny_Contributed = n(),
    .groups = "drop"
  ) %>%
  group_by(Extracted_MotherID) %>%
  mutate(
    Father_Index = as.character(as.numeric(factor(FatherID)))
  ) %>%
  ungroup()

father_contributions$Extracted_MotherID <- as.character(father_contributions$Extracted_MotherID)

mother_levels <- unique(father_contributions$Extracted_MotherID)
mother_levels <- mother_levels[order(as.numeric(mother_levels))]

father_contributions$Extracted_MotherID <- factor(
  father_contributions$Extracted_MotherID,
  levels = mother_levels
)

father_contributions$EggCycle <- as.factor(father_contributions$EggCycle)

father_contributions$Father_Index <- factor(
  father_contributions$Father_Index,
  levels = sort(as.numeric(unique(father_contributions$Father_Index)))
)

contribution_plot <- ggplot(father_contributions, aes(x = EggCycle, y = Progeny_Contributed, fill = Father_Index)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", linewidth = 0.2) +
  facet_wrap(~ Extracted_MotherID, ncol = 3, nrow = 2, scales = "free", 
             labeller = labeller(Extracted_MotherID = function(x) paste("Family", x))) +
  theme_bw() +
  scale_fill_paletteer_d("rcartocolor::Pastel") +
  labs(
    title = "",
    x = "Egg Cycle",
    y = "Number of Progeny Contributed",
    fill = "Assigned Father Index" 
  ) +
  theme(
    legend.position = c(1/(3*2+1)*3*2, 0.25), 
    legend.justification = c(0.5, 0.5),
    legend.background = element_rect(fill = "white", color = "white", linewidth = 0.3),
    strip.background = element_rect(fill = "lightgray"),
    strip.text = element_text(size = 11, face = "bold"),
  ) 

png("fig_4.png", res=300, width = 270, height = 150, units = "mm")
print(contribution_plot)
dev.off() 

write_xlsx(father_contributions, path="father_contributions.xlsx")
ggsave("Father_Contributions_Grid.png", plot = contribution_plot, width = 10, height = 7, dpi = 300)

# percentage version

father_contributions_rel <- father_contributions %>%
  group_by(Extracted_MotherID) %>%
  mutate(
    Total_Progeny_Family = sum(Progeny_Contributed),
    Pct_of_Family = 100 * Progeny_Contributed / Total_Progeny_Family
  ) %>%
  group_by(Extracted_MotherID, EggCycle) %>%
  mutate(
    Total_Progeny_Family_Cycle = sum(Progeny_Contributed),
    Pct_of_Family_Cycle = 100 * Progeny_Contributed / Total_Progeny_Family_Cycle
  ) %>%
  ungroup()

# % on the total progeny of the family over all cycles

contribution_plot_pct_family <- ggplot(father_contributions_rel,
                                       aes(x = EggCycle, y = Pct_of_Family, fill = Father_Index)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", linewidth = 0.2) +
  facet_wrap(~ Extracted_MotherID, ncol = 3, nrow = 2, scales = "free",
             labeller = labeller(Extracted_MotherID = function(x) paste("Family", x))) +
  theme_bw() +
  scale_fill_paletteer_d("rcartocolor::Pastel") +
  labs(x = "Egg Cycle", y = "% of Total Family Progeny",
       fill = "Assigned Father Index") +
  theme(
    legend.position = c(1/(3*2+1)*3*2, 0.25),
    legend.justification = c(0.5, 0.5),
    legend.background = element_rect(fill = "white", color = "white", linewidth = 0.3),
    strip.background = element_rect(fill = "lightgray"),
    strip.text = element_text(size = 11, face = "bold")
  )

ggsave("Father_Contributions_Grid_pct_of_family.png",
       plot = contribution_plot_pct_family, width = 10, height = 7, dpi = 300)

# % of the offspring of THAT cycle (each cycle sums up to 100%) 

contribution_plot_pct_cycle <- ggplot(father_contributions_rel,
                                      aes(x = EggCycle, y = Pct_of_Family_Cycle, fill = Father_Index)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", linewidth = 0.2) +
  facet_wrap(~ Extracted_MotherID, ncol = 3, nrow = 2, scales = "free",
             labeller = labeller(Extracted_MotherID = function(x) paste("Family", x))) +
  theme_bw() +
  scale_fill_paletteer_d("rcartocolor::Pastel") +
  labs(x = "Egg Cycle", y = "% of Progeny in that Cycle",
       fill = "Assigned Father Index") +
  theme(
    legend.position = c(1/(3*2+1)*3*2, 0.25),
    legend.justification = c(0.5, 0.5),
    legend.background = element_rect(fill = "white", color = "white", linewidth = 0.3),
    strip.background = element_rect(fill = "lightgray"),
    strip.text = element_text(size = 11, face = "bold")
  )

ggsave("Father_Contributions_Grid_pct_of_cycle.png",
       plot = contribution_plot_pct_cycle, width = 12, height = 7, dpi = 300)

# unified barplot among the 5 families 

father_totals_by_family <- father_contributions %>%
  group_by(Extracted_MotherID, Father_Index) %>%
  summarise(Total_Progeny = sum(Progeny_Contributed), .groups = "drop")

father_summary_merged <- father_totals_by_family %>%
  group_by(Father_Index) %>%
  summarise(
    Mean_Progeny = mean(Total_Progeny),
    SE_Progeny   = sd(Total_Progeny) / sqrt(n()),
    N_Families   = n(),
    .groups = "drop"
  )

merged_barplot <- ggplot() +
  geom_col(data = father_summary_merged,
           aes(x = Father_Index, y = Mean_Progeny, fill = Father_Index),
           width = 0.6, color = "black", linewidth = 0.2) +
  geom_errorbar(data = father_summary_merged,
                aes(x = Father_Index, ymin = Mean_Progeny - SE_Progeny,
                    ymax = Mean_Progeny + SE_Progeny),
                width = 0.2, linewidth = 0.5) +
  geom_jitter(data = father_totals_by_family,
              aes(x = Father_Index, y = Total_Progeny),
              width = 0.15, size = 2, alpha = 0.7,
              shape = 21, fill = "white", color = "black") +
  theme_bw() +
  scale_fill_paletteer_d("rcartocolor::Pastel") +
  labs(x = "Assigned Father Index",
       y = "Total Progeny Contributed (mean \u00b1 SE, n = 5 families)",
       fill = "Assigned Father Index") +
  theme(legend.position = "none")

kw_test_abs <- kruskal.test(Total_Progeny ~ Father_Index, data = father_totals_by_family)
print(kw_test_abs)

if (kw_test_abs$p.value < 0.05) {
  pairwise_abs <- pairwise.wilcox.test(
    father_totals_by_family$Total_Progeny,
    father_totals_by_family$Father_Index,
    p.adjust.method = "BH",
    exact = FALSE  # necessario con pochi dati/pari
  )
  print(pairwise_abs)
}

merged_barplot <- merged_barplot +
  labs(subtitle = paste0("Kruskal-Wallis, p = ", signif(kw_test_abs$p.value, 3)))

ggsave("Father_Contributions_Merged_barplot.png",
       plot = merged_barplot, width = 12, height = 6, dpi = 300)

# unified barplot by father index 

father_pct_by_family <- father_contributions_rel %>%
  group_by(Extracted_MotherID, Father_Index) %>%
  summarise(Mean_Pct_of_Cycle = mean(Pct_of_Family_Cycle), .groups = "drop")

father_pct_summary_merged <- father_pct_by_family %>%
  group_by(Father_Index) %>%
  summarise(
    Mean_Pct = mean(Mean_Pct_of_Cycle),
    SE_Pct   = sd(Mean_Pct_of_Cycle) / sqrt(n()),
    N_Families = n(),
    .groups = "drop"
  )

merged_barplot_pct <- ggplot() +
  geom_col(data = father_pct_summary_merged,
           aes(x = Father_Index, y = Mean_Pct, fill = Father_Index),
           width = 0.6, color = "black", linewidth = 0.2) +
  geom_errorbar(data = father_pct_summary_merged,
                aes(x = Father_Index, ymin = Mean_Pct - SE_Pct,
                    ymax = Mean_Pct + SE_Pct),
                width = 0.2, linewidth = 0.5) +
  geom_jitter(data = father_pct_by_family,
              aes(x = Father_Index, y = Mean_Pct_of_Cycle),
              width = 0.15, size = 2, alpha = 0.7,
              shape = 21, fill = "white", color = "black") +
  theme_bw() +
  scale_fill_paletteer_d("rcartocolor::Pastel") +
  labs(x = "Assigned Father Index",
       y = "% of Cycle Progeny (mean \u00b1 SE, n = 5 families)",
       fill = "Assigned Father Index") +
  theme(legend.position = "none")

kw_test_pct <- kruskal.test(Mean_Pct_of_Cycle ~ Father_Index, data = father_pct_by_family)
print(kw_test_pct)

if (kw_test_pct$p.value < 0.05) {
  pairwise_pct <- pairwise.wilcox.test(
    father_pct_by_family$Mean_Pct_of_Cycle,
    father_pct_by_family$Father_Index,
    p.adjust.method = "BH",
    exact = FALSE
  )
  print(pairwise_pct)
}

merged_barplot_pct <- merged_barplot_pct +
  labs(subtitle = paste0("Kruskal-Wallis, p = ", signif(kw_test_pct$p.value, 3)))

ggsave("Father_Contributions_Merged_barplot_pct.png",
       plot = merged_barplot_pct, width = 7, height = 6, dpi = 300)

merged_barplot <- merged_barplot +
  labs(subtitle = paste0("Kruskal-Wallis, p = ", signif(kw_test_abs$p.value, 3)))

ggsave("Father_Contributions_Merged_barplot_pct.png",
       plot = merged_barplot_pct, width = 7, height = 6, dpi = 300)

# full final table
df_config$FatherID <- gsub("^\\*", "", df_config$FatherID)
df_config$MotherID <- as.character(df_config$MotherID)

df_mothers <- read.table("FemaleGenotype.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

df_mothers_fmt <- df_mothers %>%
  mutate(
    MotherID = as.character(Female),
    Mother_Genotype = paste(
      paste(`Ae16-1`, `Ae16-2`, sep="/"),
      paste(`Ae9-1`, `Ae9-2`, sep="/"),
      paste(`Ae3-1`, `Ae3-2`, sep="/"),
      sep = " | "
    )
  ) %>%
  dplyr::select(MotherID, Mother_Genotype)

df_offspring <- read.table("OffspringGenotype.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

colnames(df_offspring)[1] <- "OffspringID"

df_offspring_fmt <- df_offspring %>%
  mutate(
    OffspringID = as.character(OffspringID),
    Offspring_Genotype = paste(
      paste(`Ae16-1`, `Ae16-2`, sep="/"),
      paste(`Ae9-1`, `Ae9-2`, sep="/"),
      paste(`Ae3-1`, `Ae3-2`, sep="/"),
      sep = " | "
    )
  ) %>%
  dplyr::select(OffspringID, Offspring_Genotype)

df_fathers_fmt <- final_most_heterozygous %>%
  mutate(
    FatherID = as.character(FatherID),
    Father_Genotype = paste(Ae16, Ae9, Ae3, sep = " | ")
  ) %>%
  dplyr::select(FatherID, Father_Genotype)

final_config_genotypes <- df_config %>%
  left_join(df_offspring_fmt, by = "OffspringID") %>%
  left_join(df_mothers_fmt, by = "MotherID") %>%
  left_join(df_fathers_fmt, by = "FatherID") %>%
  dplyr::select(
    OffspringID, Offspring_Genotype,
    MotherID, Mother_Genotype,
    FatherID, Father_Genotype,
    ClusterIndex
  )

print(head(final_config_genotypes))

write_xlsx(final_config_genotypes, path="Config_with_Genotypes.xlsx")

#### compute genetic varaibility per family ####

library(adegenet)
library(PopGenReport)

data <- read.table("OffspringGenotype.txt", header = TRUE)

data$Family <- sub("_.*", "", data$Offspring)

loci <- c("Ae16", "Ae3", "Ae5", "Ae9")

genotype_matrix <- matrix(NA, nrow = nrow(data), ncol = length(loci))
colnames(genotype_matrix) <- loci

for(i in 1:length(loci)) {
  locus <- loci[i]
  col1 <- paste0(locus, ".1")
  col2 <- paste0(locus, ".2")
  genotype_matrix[, i] <- paste(data[[col1]], data[[col2]], sep = "/")
  genotype_matrix[genotype_matrix[, i] == "0/0", i] <- NA
}
genind_obj <- df2genind(genotype_matrix, 
                        sep = "/", 
                        pop = data$Family,
                        ploidy = 2,
                        type = "codom")
results_list <- list()

for(fam in unique(data$Family)) {
  genind_fam <- genind_obj[pop(genind_obj) == fam]
  Ho <- summary(genind_fam)$Hobs
  He <- summary(genind_fam)$Hexp
  
  results_list[[fam]] <- data.frame(
    Family = fam,
    Locus = names(Ho),
    Ho = as.numeric(Ho),
    He = as.numeric(He)
  )
}

results <- do.call(rbind, results_list)
rownames(results) <- NULL

print(results)

family_summary <- aggregate(cbind(Ho, He) ~ Family, data = results, mean, na.rm = TRUE)
print("\nMedie per famiglia:")
print(family_summary)

locus_summary <- aggregate(cbind(Ho, He) ~ Locus, data = results, mean, na.rm = TRUE)
print("\nMedie per locus:")
print(locus_summary)

cat("\n=== Statistiche globali ===\n")
global_summary <- summary(genind_obj)
print(global_summary)

write.csv(results, "diversity_by_family_locus.csv", row.names = FALSE)
write.csv(family_summary, "diversity_by_family.csv", row.names = FALSE)

