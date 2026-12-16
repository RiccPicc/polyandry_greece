rm(list=ls(all=TRUE))
library(tidyverse)
library(ggplot2)
library(grid)
library(gridExtra)
library(openxlsx)
library(lubridate)
library(stringr)
library(ggcorrplot)
library(tidymodels)
library(RColorBrewer)
library(ggrepel)
library(MASS)
library(ggpmisc)  
library(patchwork)
library(lme4)
library(lmerTest)
library(glmmTMB)
library(ggeffects)
library(emmeans)
library(DHARMa)

setwd(".")

data <- read.xlsx("Ae.alb-Greece_Results_adult progeny_update.xlsx", sheet = "Some more data")

# adjust dates columns
data$collection_date <- dmy(paste(data$collection_date, "2024"))

date_columns <- c("ovi_date_1", "ovi_date_2", "ovi_date_3", "ovi_date_4")
data[date_columns] <- lapply(data[date_columns], function(x) {
  cleaned_dates <- str_extract(x, "^\\s*\\d{1,2}") |> 
    paste(str_extract(x, "[A-Za-z]+"))
  dmy(paste(cleaned_dates, "2024"))
})

data <- as_tibble(data)
str(data)
data$n_ovip <- rowSums(!is.na(data[date_columns]))

adult_columns <- c("Adult_1", "Adult_2", "Adult_3", "Adult_4")
data$n_gens <- rowSums(data[adult_columns] > 0)

data <- data %>% 
  mutate(success=ifelse(n_gens < n_ovip, F, T)) %>%
  filter(n_gens != 0) %>%
  mutate(Adult_avg = Adult_T/n_ovip)

# write.xlsx(data, "greece_polyandry_data.xlsx")

summary(data %>% dplyr::select(starts_with("Adult")), na.rm=T)
summary(data %>% dplyr::select(contains("days")), na.rm=T)
summary(data %>% dplyr::select(contains("period")), na.rm=T)

#### summary statistics presentation ####
start <- max(data$Mother)
bf1 <- dim(data %>% filter(days_bm_1_ov_1 != 0))[1]
op1 <- dim(data %>% filter(ovi_period_1 != 0))[1]
a1 <- dim(data %>% filter(Adult_1 != 0))[1]
bf2 <- dim(data %>% filter(days_bm_2_ov_2 != 0))[1]
op2 <- dim(data %>% filter(ovi_period_2 != 0))[1]
a2 <- dim(data %>% filter(Adult_2 != 0))[1]
bf3 <- dim(data %>% filter(days_bm_3_ov_3 != 0))[1]
op3 <- dim(data %>% filter(ovi_period_3 != 0))[1]
a3 <- dim(data %>% filter(Adult_3 != 0))[1]
bf4 <- dim(data %>% filter(days_bm_4_ov_4 != 0))[1]
op4 <- dim(data %>% filter(ovi_period_4 != 0))[1]
a4 <- dim(data %>% filter(Adult_4 != 0))[1]

data_stat <- data.frame(
  Cycle = c("1st", "2nd", "3rd", "4th"),
  Total_Females = c(start, op1, op2, op3),
  Females_Initiated = c(op1, op2, op3, op4),
  Females_Fed = c(bf1,bf2,bf3,bf4),
  Success_Rate_Pct = c(a1/op1, a2/op2, a3/op3, a4/op4)
) %>%
  mutate(
    Females_Not_Initiated = Total_Females - Females_Initiated
  ) %>%
  mutate(
    Success_Rate_Pct = round(Success_Rate_Pct,3)*100
  )

### plot 
pp1 <- ggplot(data_stat, aes(x = Cycle)) +
  geom_bar(
    aes(y = Females_Initiated, fill = Cycle),
    stat = "identity",
    color = "black", 
    linewidth = 0.2
  ) +
  labs(
    title = "",
    x = "Oviposition cycle",
    fill = "Oviposition cycle",
    y = "Females producing eggs"
  ) +
  theme_bw()+
  theme(
    legend.position = "top",
    # axis.title.y.right = element_text(color = "grey20"),
    # axis.text.y.right = element_text(color = "grey20"),
    # text = element_text(size = 20)
  )

n <- nrow(data_stat)
data_stat$Only_That_Cycle <- data_stat$Females_Initiated - c(data_stat$Females_Initiated[-1], 0)

pp2 <- ggplot(data_stat, aes(x = Cycle)) +
  geom_bar(
    aes(y = Only_That_Cycle, fill = Cycle),
    stat = "identity",
    color = "black", 
    linewidth = 0.2
  ) + 
  scale_fill_brewer() +
  labs(
    title = "",
    x = "Oviposition cycle",
    fill = "Oviposition cycle",
    y = "# Females stopped producing eggs after that cycle"
  ) +
  theme_bw()+
  theme(
    legend.position = "top",
    # axis.title.y.right = element_text(color = "grey20"),
    # axis.text.y.right = element_text(color = "grey20"),
    # text = element_text(size = 20)
  )

data_stacked <- pivot_longer(
  data_stat, 
  cols = c(Females_Initiated, Females_Not_Initiated),
  names_to = "Group", 
  values_to = "Count"
)

# png("initial_stats.png", res=300, width = 8, height = 6, units = "in")
p1 <- ggplot(data_stacked, aes(x = Cycle)) +
  # Stacked bars (sample size)
  geom_bar(
    aes(y = Count, fill = Group),
    stat = "identity",
    position = "stack", 
    color = "black", 
    linewidth = 0.2
  ) +
  # Line for success rate (secondary axis)
  geom_line(
    aes(y = Success_Rate_Pct * max(data_stacked$Total_Females) / 100, group = 1),
    color = "grey20", 
    linewidth = 1.5
  ) +
  geom_point(
    aes(y = Success_Rate_Pct * max(data_stacked$Total_Females) / 100),
    color = "grey20", 
    size = 3
  ) +
  # Secondary axis scaling
  scale_y_continuous(
    name = "Number of Females",
    sec.axis = sec_axis(
      ~ . * 100 / max(data_stacked$Total_Females),
      name = "Success Rate (%)"
    )
  ) +
  scale_fill_manual(
    values = c("Females_Initiated" = "goldenrod", "Females_Not_Initiated" = "grey"),
    labels = c("Oviposition", "No Oviposition")
  ) +
  labs(
    title = "",
    x = "Gonotrophic cycle",
    fill = "Group"
  ) +
  theme_bw()+
  theme(
    legend.position = "top",
    # axis.title.y.right = element_text(color = "grey20"),
    # axis.text.y.right = element_text(color = "grey20"),
    # text = element_text(size = 20)
  )
# dev.off()

pp3 <- ggplot(data_stacked, aes(x = Cycle)) +
  geom_line(
    aes(y = Success_Rate_Pct, group = 1),
    color = "grey20", 
    linewidth = 1.5
  ) +
  geom_point(
    aes(y = Success_Rate_Pct),
    color = "grey20", 
    size = 3
  ) +
  labs(
    title = "",
    x = "Oviposition cycle",
    y = "% Successful Egg-Laying Females"
  ) +
  theme_bw()+
  theme(
    legend.position = "top",
    # axis.title.y.right = element_text(color = "grey20"),
    # axis.text.y.right = element_text(color = "grey20"),
    # text = element_text(size = 20)
  )

#### correlation plot ####
cor_matrix <- data  %>%
  dplyr::select(contains("days"), contains("period"), starts_with("Adult"), -contains("4"), starts_with("n_")) %>%
  cor(use = "pairwise.complete.obs")

p2 <- ggcorrplot(cor_matrix, lab = TRUE, type="lower", method="circle")


#### generations vs bm_1_ov_1 ####
data$n_gens <- as.factor(data$n_gens)

p3 <- ggplot(data, aes(x = n_gens, y = days_bm_1_ov_1, color = n_gens)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(aes(shape = n_gens),position = position_jitter(width = 0.2), size = 2, alpha = 0.8) +
  labs(x = "Number of successful gonotrophic cycles", 
       y = "Days between blood meal and first oviposition",
       title = "") +
  theme_bw()+
  theme(plot.title = element_text(hjust = 0.5),
        text = element_text(size = 20))

#### plot of adults per cycle for each mother ####

data_long <- data %>%
  dplyr::select(Mother, Adult_1, Adult_2, Adult_3, Adult_4) %>%
  pivot_longer(cols = starts_with("Adult_"), 
               names_to = "Oviposition", 
               values_to = "Adult_Count") %>%
  mutate(Oviposition = factor(Oviposition, levels = c("Adult_1", "Adult_2", "Adult_3", "Adult_4")))

data_long_filtered <- data_long %>%
  group_by(Mother) %>%
  mutate(
    last_nonzero = max(which(Adult_Count > 0), na.rm = TRUE) # Find last nonzero index
  ) %>%
  filter(row_number() <= last_nonzero) %>%  # Keep rows up to the last nonzero value
  ungroup() %>%
  mutate()

data_long_filtered <- data_long_filtered %>%
  arrange(Mother, Oviposition) %>%
  group_by(Mother) %>%
  mutate(
    next_value = lead(Adult_Count),  # Get next value
    color_flag = case_when(
      next_value > Adult_Count ~ "Increase",  # Red for increase
      next_value < Adult_Count ~ "Decrease",  # Blue for decrease
      !is.na(next_value) & next_value == Adult_Count ~ "No Change"  # Black for no change
    )
  ) %>%
  ungroup()

# png("adults_nOvip_colored_fixed.png", res=300, width = 9, height = 6, units = "in")

p4 <- ggplot(data_long_filtered, aes(x = as.numeric(Oviposition), y = Adult_Count, group = Mother)) +
  geom_point(aes(color = factor(Mother)), size = 2) +  # Keep points colored by Mother
  geom_segment(aes(x = as.numeric(Oviposition),
                   xend = as.numeric(Oviposition) + 1, 
                   y = Adult_Count, 
                   yend = next_value,
                   color = color_flag,
                   group = Mother),  # Ensure segments stay within same Mother
               size = 1) +  
  scale_color_manual( breaks = c("Increase", "Decrease"),
                      values = c("Increase" = "salmon", "Decrease" = "steelblue", "No Change" = "black")) +
  scale_x_continuous(breaks = 1:4, labels = c("Cycle 1", "Cycle 2", "Cycle 3", "Cycle 4")) +  
  labs(# title = "Adults produced in each oviposition for mothers that had more than one cycle",
       x = "Oviposition cycle",
       y = "Number of adult progeny",
       color = "Trend type of number of\nadults produced per cycle") +
  lims(x=c("Cycle 1", "Cycle 2", "Cycle 3", "Cycle 4")) +
  theme_bw() + theme(legend.position="top")
# dev.off()

#### selected mothers ####
selected <- c(8,17,28,58,66)

data_mothers <- data %>%
  filter(Mother %in% selected) %>%
  dplyr::select(Mother,Adult_1,Adult_2,Adult_3,Adult_4) %>%
  pivot_longer(cols = starts_with("Adult_"), 
               names_to = "Oviposition", 
               values_to = "Adult_Count") %>%
  mutate(Oviposition = factor(Oviposition, 
                              levels = c("Adult_1", "Adult_2", "Adult_3", "Adult_4"),
                              labels = c("Cycle 1", "Cycle 2", "Cycle 3", "Cycle 4"))) %>%
  mutate(Mother = factor(paste("Mother ID:", Mother),
                         levels = paste("Mother ID:", sort(selected)))) %>%
  filter(Adult_Count > 0)
pastel_colors <- brewer.pal(4, "Pastel1")

# png("mothers_selected.png", res=300, width = 10, height = 5, units = "in")
p5 <- ggplot(data_mothers, aes(x = Oviposition, y = Adult_Count, fill = Oviposition)) +
  geom_col(color = "black", linewidth = 0.2) +  # Use geom_col() since data is already aggregated
  facet_wrap(~Mother, ncol = 3, scales = "free_x") +  # Create separate plots for each mother
  scale_fill_manual(values = pastel_colors, name = "Cycle") +  # Apply pastel colors & rename legend
  labs(title = "",
       x = "Oviposition Cycle",
       y = "Number of Adults") +
  theme_bw() +
  theme(
    legend.position = c(0.88, 0.25), 
    legend.justification = c(0.5, 0.5),
    legend.background = element_rect(fill = "white", color = "white", linewidth = 0.3),
    strip.background = element_rect(fill = "lightgray"),
    strip.text = element_text(size = 11, face = "bold"),
  )
# dev.off()

data_long_filtered_mothers <- data_long_filtered %>%
  mutate(
    color_flag = ifelse(Mother %in% selected, "Selected", color_flag)
    )
selected_labels <- data_long_filtered_mothers %>%
  filter(color_flag == "Selected") %>%
  group_by(Mother) %>%
  filter(last_nonzero == max(last_nonzero), is.na(next_value)) %>%
  ungroup()

# png("adults_nOvip_selected_mothers.png", res=300, width = 9, height = 6, units = "in")

p6 <- ggplot(data_long_filtered_mothers, aes(x = as.numeric(Oviposition), y = Adult_Count, group = Mother)) +
  geom_point(aes(color = factor(Mother)), size = 2) +  # Keep points colored by Mother
  geom_segment(aes(x = as.numeric(Oviposition),
                   xend = as.numeric(Oviposition) + 1, 
                   y = Adult_Count, 
                   yend = next_value,
                   color = color_flag,
                   group = Mother),  # Ensure segments stay within same Mother
               size = 1) +
  geom_label_repel(data = selected_labels, 
                   aes(x = as.numeric(Oviposition), 
                       y = Adult_Count, 
                       label = Mother), 
                   fill = "white",         # Box color
                   color = "black",         # Text color
                   fontface = "bold", 
                   size = 5, 
                   box.padding = 0.3,       # Space around label
                   point.padding = 0.5,     # Distance from point
                   segment.color = "black", # Line connecting label
                   nudge_x = 0.2,
                   min.segment.length = unit(0, 'lines')) + 
  scale_color_manual( breaks = c("Increase", "Decrease", "Selected"),
                      values = c("Increase" = "salmon", "Decrease" = "steelblue", "Selected" = "gold")) +
  scale_x_continuous(breaks = 1:4, labels = c("Cycle 1", "Cycle 2", "Cycle 3", "Cycle 4")) +  
  labs(title = "Adults produced in each oviposition for mothers that had more than one cycle",
       x = "Oviposition cycle",
       y = "Number of adult progeny",
       color = "Change of adults\nproduced per cycle") +
  lims(x=c("Cycle 1", "Cycle 2", "Cycle 3", "Cycle 4")) +
  theme_minimal()

# dev.off()
  

#### mothers genotype ####
genotype <- read.xlsx("GENOSCREEN-Project29427-260325-genotypes.xlsx", sheet = "Genotyping results", startRow = 10)

genotype <- genotype %>%
  dplyr::select(Sample.Name, Marker, Allele.1, Allele.2) %>%
  filter(!is.na(Sample.Name)) %>%
  mutate(Allele.2 = ifelse(is.na(Allele.2),Allele.1,Allele.2)) %>%
  mutate(Allele.1 = replace_na(Allele.1, 0), Allele.2 = replace_na(Allele.2, 0)) %>%
  unite("Genotype", Allele.1, Allele.2, sep = "/", remove = TRUE) %>%
  pivot_wider(names_from = Marker,
              values_from = Genotype,
              values_fn = first
              )

# current_cols <- colnames(genotype)
# markers <- unique(gsub("Allele.[12]_", "", current_cols[-1]))
# new_order <- c(
#   "Sample.Name",
#   as.vector(outer(c("Allele.1", "Allele.2"), markers, paste, sep = "_"))
# )
# genotype <- genotype %>% 
#   dplyr::select(all_of(new_order)) %>%
#   rename_with(
#     ~ str_replace(., "Allele.1_(.*)", "\\1_A"),  # Replace "Allele.1_Marker" → "Marker_A"
#     .cols = starts_with("Allele.1")
#   ) %>%
#   rename_with(
#     ~ str_replace(., "Allele.2_(.*)", "\\1_B"),  # Replace "Allele.2_Marker" → "Marker_B"
#     .cols = starts_with("Allele.2")
#   )

write.xlsx(genotype, "mothers_genotype.xlsx")
#### oviposition_2 vs bm_1_bm_2 vs Adults_2 ####
data_bm_ovi <-  data %>%
  # Pivot bloodmeal intervals
  pivot_longer(
    cols = starts_with("days_bm_"),
    names_to = "bloodmeal_interval",
    values_to = "days",
    names_prefix = "days_"
  ) %>%
  # Pivot oviposition periods
  pivot_longer(
    cols = starts_with("ovi_period_"),
    names_to = "period_num",
    values_to = "ovi_period",
    names_prefix = "ovi_period_"
  ) %>%
  # Pivot Adult counts
  pivot_longer(
    cols = starts_with("Adult_") & !ends_with("T"),
    names_to = "adult_num",
    values_to = "adult_count",
    names_prefix = "Adult_"
  ) %>%
  # Match all three components
  filter(
    (bloodmeal_interval == "bm_1_bm_2" & period_num == "2" & adult_num == "2") |
      (bloodmeal_interval == "bm_2_bm_3" & period_num == "3" & adult_num == "3") |
      (bloodmeal_interval == "bm_3_bm_4" & period_num == "4" & adult_num == "4")
  ) %>%
  # Clean up and select columns
  dplyr::select(
    Mother, 
    collection_date,
    bloodmeal = bloodmeal_interval,
    days,
    ovi_period,
    adult_count,
    n_ovip,
    n_gens,
    success
  ) %>%
  filter(!is.na(adult_count)) 

model <- lm(days_bm_1_bm_2 ~ ovi_period_2, data = data)
eq <- sprintf("y = %.2f + %.2fx", coef(model)[1], coef(model)[2])
r2 <- sprintf("R² = %.2f", summary(model)$r.squared)

# png("bm_ovip_2_plot.png", res=300, width = 8, height = 6, units = "in")
p7 <- ggplot(data, aes(y = days_bm_1_bm_2, x = ovi_period_2)) +
  geom_point() + 
  geom_smooth(method = "lm") +
  theme_bw()+ 
  labs(
    y = "Intermediate period between blood meals (days)",
    x = "Oviposition period (days)"
  ) +
  annotate("text", 
           x = max(data$ovi_period_2, na.rm = TRUE), 
           y = 14.5,
           label = paste(eq, r2, sep = "\n"),
           hjust = 1, vjust = 1, size=6)
# dev.off()

# look if overall bm time, ovi period and adults produced are associated with number of cycles
df_adults <- data %>%
  dplyr::select(Mother, Adult_1, Adult_2, Adult_3, Adult_4) %>%
  pivot_longer(cols = starts_with("Adult_"), 
               names_to = "Cycle", 
               values_to = "Adults") %>%
  mutate(Cycle = as.factor(gsub("Adult_", "", Cycle))) %>%
  drop_na(Adults) %>%
  mutate(Adults = na_if(Adults, 0))

df_ovi <- data %>%
  dplyr::select(Mother, ovi_period_1, ovi_period_2, ovi_period_3, ovi_period_4) %>%
  pivot_longer(cols = starts_with("ovi_period_"), 
               names_to = "Cycle", 
               values_to = "Ovi_period") %>%
  mutate(Cycle = as.factor(gsub("ovi_period_", "", Cycle))) %>%
  drop_na(Ovi_period)

df_bm <- data %>%
  dplyr::select(Mother, days_bm_1_ov_1, days_bm_2_ov_2, days_bm_3_ov_3, days_bm_4_ov_4) %>%
  pivot_longer(cols = starts_with("days_bm_"), 
               names_to = "Cycle", 
               values_to = "Days_bm_ov") %>%
  mutate(Cycle = as.factor(str_extract(Cycle, "\\d+"))) %>%
  drop_na(Days_bm_ov)

df_bm_bm <- data %>%
  dplyr::select(Mother, days_bm_1_bm_2, days_bm_2_bm_3, days_bm_3_bm_4) %>%
  pivot_longer(cols = starts_with("days_bm_"), 
               names_to = "Cycle", 
               values_to = "Days_bm_bm") %>%
  mutate(Cycle = as.factor(str_extract(Cycle, "\\d+"))) %>%
  drop_na(Days_bm_bm)

df_long <- df_adults %>%
  left_join(df_ovi, by = c("Mother", "Cycle")) %>%
  left_join(df_bm_bm, by = c("Mother", "Cycle")) %>%
  left_join(df_bm, by = c("Mother", "Cycle"))

#### Fecundity GLMM - adults produced per gonotrophic cycle ####

df_adults_model <- df_long %>%
  dplyr::filter(!is.na(Adults), Adults > 0) %>%
  dplyr::mutate(
    Cycle_model = factor(ifelse(as.character(Cycle) %in% c("3", "4"), "3+",
                                as.character(Cycle)),
                         levels = c("1", "2", "3+"))
  )

cat("\nProductive cycles per level (n females with adults > 0):\n")
print(table(original = df_adults_model$Cycle, merged = df_adults_model$Cycle_model))

# Poisson model (reference only) and dispersion check
model_adults_pois <- glmmTMB(Adults ~ Cycle_model + (1 | Mother),
                             family = poisson, data = df_adults_model)
disp_pois <- sum(residuals(model_adults_pois, type = "pearson")^2) /
  df.residual(model_adults_pois)
cat(sprintf("\nPoisson GLMM Pearson dispersion = %.2f (>> 1 = overdispersed)\n", disp_pois))

# negative binomial model (model to report)
model_adults <- glmmTMB(Adults ~ Cycle_model + (1 | Mother),
                        family = nbinom2, data = df_adults_model)
print(summary(model_adults))
cat(sprintf("AIC Poisson = %.1f | AIC NB2 = %.1f\n",
            AIC(model_adults_pois), AIC(model_adults)))

# overall effect of cycle: likelihood-ratio test vs null model
model_adults_null <- update(model_adults, . ~ . - Cycle_model)
print(anova(model_adults_null, model_adults))

# estimates as rate ratios with 95% Wald CI (for the text/table)
fec_tab <- as.data.frame(confint(model_adults, parm = "beta_", method = "wald"))
fec_tab$term <- rownames(fec_tab)
fec_tab <- fec_tab |>
  dplyr::rename(lwr = `2.5 %`, upr = `97.5 %`, estimate = Estimate) |>
  dplyr::mutate(RR = exp(estimate), RR_lwr = exp(lwr), RR_upr = exp(upr))
print(fec_tab)

# residual diagnostics
if (requireNamespace("DHARMa", quietly = TRUE)) {
  sim_res <- DHARMa::simulateResiduals(model_adults, n = 1000)
  print(DHARMa::testDispersion(sim_res, plot = FALSE))
}

# predizioni del modello (già su scala di risposta, con CI)
pred_adults <- ggpredict(model_adults, terms = "Cycle_model")

p_fec <- ggplot() +
  geom_jitter(data = df_adults_model, aes(x = Cycle_model, y = Adults),
              width = 0.15, height = 0, alpha = 0.3, color = "grey40", size = 1.5) +
  geom_pointrange(data = as.data.frame(pred_adults),
                  aes(x = x, y = predicted, ymin = conf.low, ymax = conf.high),
                  color = "black", size = 0.8, linewidth = 1) +
  theme_bw() +
  labs(x = "Gonotrophic cycle", y = "Adult progeny per female\n(model-predicted mean ± 95% CI)")

# annotazione del test complessivo (LRT già calcolato: model_adults_null vs model_adults)
lrt_p <- anova(model_adults_null, model_adults)$`Pr(>Chisq)`[2]
p_fec <- p_fec + annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
                          label = sprintf("LRT: %s", ifelse(lrt_p < 0.001, "P < 0.001",
                                                            sprintf("P = %.3f", lrt_p))))
cld_adults <- emmeans(model_adults, ~ Cycle_model, type = "response") |>
  multcomp::cld(Letters = letters, adjust = "tukey")
pred_ovi <- ggpredict(model_ovi, terms = "Cycle")
pred_bm  <- ggpredict(model_bm,  terms = "Cycle")
# stessa logica di p_fec, sostituendo Cycle_model->Cycle e Adults->Ovi_period/Days_bm_ov

png("Figure_3.png", res=300, width = 150, height = 150, units = "mm")
p_fec
dev.off()

png("Figure_2.png", res=300, width = 150, height = 150, units = "mm")
p1
dev.off()


####################
##### OLD CODE #####
####################

model_ovi <- lmer(Ovi_period ~ Cycle + (1 | Mother), data = df_long)
print(summary(model_ovi))
print(anova(model_ovi))

model_bm <- lmer(Days_bm_ov ~ Cycle + (1 | Mother), data = df_long)
print(summary(model_bm))
print(anova(model_bm))

df_summary <- df_long %>%
  group_by(Mother) %>%
  summarize(
    Mean_Adults = mean(Adults, na.rm = TRUE),
    Mean_Ovi_period = mean(Ovi_period, na.rm = TRUE),
    Mean_Days_bm_ov = mean(Days_bm_ov, na.rm = TRUE),
    Mean_Days_bm_bm = mean(Days_bm_bm, na.rm = TRUE),
    Total_Adults = sum(Adults, na.rm = TRUE)
  ) %>%
  left_join(data %>% dplyr::select(Mother, n_ovip), by = "Mother")

cor_tot_adults <- cor.test(df_summary$Total_Adults, df_summary$n_ovip, method = "spearman")
print(cor_tot_adults)

cor_mean_adults <- cor.test(df_summary$Mean_Adults, df_summary$n_ovip, method = "spearman")
print(cor_mean_adults)

cor_mean_ovi <- cor.test(df_summary$Mean_Ovi_period, df_summary$n_ovip, method = "spearman")
print(cor_mean_ovi)

cor_mean_bm <- cor.test(df_summary$Mean_Days_bm_ov, df_summary$n_ovip, method = "spearman")
print(cor_mean_bm)

cor_mean_bm_bm <- cor.test(df_summary$Mean_Days_bm_bm, df_summary$n_ovip, method = "spearman")
print(cor_mean_bm_bm)

p8 <- ggplot(df_summary, aes(x = n_ovip, y = Mean_Days_bm_bm)) +
  geom_jitter(width = 0.1, height = 0, alpha = 0.6) +
  geom_smooth(method = "lm", color = "blue", se = TRUE) +
  theme_bw() +
  scale_x_continuous(name="Number of oviposition cycles", limits=c(1.9,4.1), breaks=c(2,3,4)) +
  labs(title = "",
       x = "Number of oviposition cycles", y = "Interval between blood meals (days)")

p9 <- ggplot(df_summary, aes(x = n_ovip, y = Mean_Days_bm_ov)) +
  geom_jitter(width = 0.1, height = 0, alpha = 0.6) +
  geom_smooth(method = "lm", color = "blue", se = TRUE) +
  theme_bw() +
  labs(title = "",
       x = "Number of oviposition cycles", y = "Interval between blood meal and oviposition (days)")

p10 <- ggplot(df_long, aes(x = Cycle, y = Ovi_period, fill = Cycle)) +
  # geom_boxplot(alpha = 0.7) +
  geom_jitter(alpha = 0.7, aes(color = Cycle)) +
  theme_bw() +
  labs(title = "",
       x = "Number of oviposition cycles", y = "Oviposition period (days)")

# figure finali
fig1 <- (p8 | p9 | p10) + 
  plot_annotation(tag_levels = 'A')
png("fig_1.png", res=300, width = 270, height = 100, units = "mm")
fig1
dev.off()

fig2 <- (p1 | p4) + 
  plot_annotation(tag_levels = 'A') & 
  theme(plot.title = element_blank())
png("fig_2.png", res=300, width = 270, height = 150, units = "mm")
fig2
dev.off()

png("fig_3.png", res=300, width = 270, height = 150, units = "mm")
p5
dev.off()

png("fig_presentazione_statistiche.png", res=300, width = 350, height = 150, units = "mm")
(pp2 | pp3 | p4)
dev.off()

png("fig_presentazione_madri.png", res=300, width = 270, height = 150, units = "mm")
p5
dev.off()
