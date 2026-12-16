# reproductive skew per family: Rskew = 1 - Neff/K, with
# Neff = 1 / sum(p_i^2); family p-values combined with 
# Stouffer's method weighted by sqrt(N).

# sperm displacement / stratification vs sperm mixing:
# per-family K x C contingency table (fathers x cycles, zeros
# included), Fisher-Freeman-Halton exact test with Monte Carlo
# p-value; family p-values combined with Fisher's method.
# H0 = each father's share of the progeny is the same in every
# cycle (random use of mixed stored sperm)

library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(ggplot2)
library(tibble)

setwd('/Users/riccardopiccinno/Library/CloudStorage/GoogleDrive-riccardo.piccinno@unipv.it/Il mio Drive/PostDoc/zanzare_grecia/paternity_analysis/greece_4ssr/')

set.seed(42)  
n_sim <- 1e5   # Monte Carlo replicates (both tests)

if (!file.exists("father_contributions.xlsx")) {
  stop("'father_contributions.xlsx' not found in ", getwd(),
       ". Run colony2_elaboration.R first (it writes this file in greece_4ssr/).")
}

father_contributions <- read_excel("father_contributions.xlsx") |>
  dplyr::mutate(
    Extracted_MotherID = as.character(Extracted_MotherID),
    FatherID           = as.character(FatherID),
    EggCycle           = as.integer(EggCycle)
  )

required_cols <- c("Extracted_MotherID", "EggCycle", "FatherID", "Progeny_Contributed")
missing_cols  <- setdiff(required_cols, colnames(father_contributions))
if (length(missing_cols) > 0) {
  stop("Missing columns in father_contributions.xlsx: ",
       paste(missing_cols, collapse = ", "))
}

# complete father x cycle grid within each family: fathers with no
# offspring in a cycle get an explicit 0 (essential for analysis 2)
fc_full <- father_contributions |>
  dplyr::select(Extracted_MotherID, FatherID, EggCycle, Progeny_Contributed) |>
  dplyr::group_by(Extracted_MotherID) |>
  tidyr::complete(FatherID, EggCycle, fill = list(Progeny_Contributed = 0)) |>
  dplyr::ungroup()

father_totals_by_family <- fc_full |>
  dplyr::group_by(Extracted_MotherID, FatherID) |>
  dplyr::summarise(Total_Progeny = sum(Progeny_Contributed), .groups = "drop") |>
  dplyr::group_by(Extracted_MotherID) |>
  dplyr::mutate(
    Father_Rank = rank(-Total_Progeny, ties.method = "min"),  # 1 = most prolific
    Tied        = duplicated(Total_Progeny) | duplicated(Total_Progeny, fromLast = TRUE),
    K_family    = dplyr::n(),
    N_family    = sum(Total_Progeny)
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(Father_Rank = factor(Father_Rank, levels = sort(unique(Father_Rank))))

if (any(father_totals_by_family$Tied)) {
  message("Note: tied Total_Progeny between fathers of the same family ",
          "(column 'Tied'); their rank is not uniquely determined.")
}
write_xlsx(father_totals_by_family, "father_totals_by_family_ranked.xlsx")

# Rskew per family + Monte Carlo test vs equal sharing

rskew <- function(counts) {
  K <- length(counts)
  p <- counts / sum(counts)
  1 - (1 / sum(p^2)) / K
}

rskew_test_family <- function(counts, n_sim) {
  K <- length(counts); N <- sum(counts)
  obs <- rskew(counts)
  sim <- apply(stats::rmultinom(n_sim, size = N, prob = rep(1 / K, K)), 2, rskew)
  tibble(
    K = K, N = N,
    Neff        = K * (1 - obs),
    Rskew_obs   = obs,
    Rskew_null_mean = mean(sim),                  # expected under equal sharing (sampling noise)
    p_perm      = (sum(sim >= obs - 1e-12) + 1) / (n_sim + 1)  # add-one (Phipson & Smyth 2010)
  )
}

family_results <- father_totals_by_family |>
  dplyr::group_by(Extracted_MotherID) |>
  dplyr::group_modify(~ rskew_test_family(.x$Total_Progeny, n_sim)) |>
  dplyr::ungroup()

stouffer_combine <- function(p, w = rep(1, length(p))) {
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  z <- stats::qnorm(1 - p)
  1 - stats::pnorm(sum(w * z) / sqrt(sum(w^2)))
}
global_p_rskew <- stouffer_combine(family_results$p_perm, w = sqrt(family_results$N))

print(family_results)
cat(sprintf("\nRskew: mean across families = %.3f | combined test (Stouffer, sqrt(N) weights): p = %.4g\n",
            mean(family_results$Rskew_obs), global_p_rskew))
write_xlsx(family_results, "paternity_skew_per_family.xlsx")

# Fisher-Freeman-Halton exact test (Monte Carlo p) 

fisher_combine <- function(p) {
  stat <- -2 * sum(log(p))
  stats::pchisq(stat, df = 2 * length(p), lower.tail = FALSE)
}

homogeneity_results <- fc_full |>
  dplyr::group_by(Extracted_MotherID) |>
  dplyr::group_modify(function(d, key) {
    tab <- xtabs(Progeny_Contributed ~ FatherID + EggCycle, data = d)
    tab <- tab[, colSums(tab) >= 2, drop = FALSE]
    if (ncol(tab) < 2) {
      return(tibble(K = nrow(tab), n_cycles = ncol(tab), N = sum(tab), p_FFH = NA_real_))
    }
    ft <- stats::fisher.test(tab, simulate.p.value = TRUE, B = n_sim)
    tibble(K = nrow(tab), n_cycles = ncol(tab), N = sum(tab),
           cycle_sizes = paste(colSums(tab), collapse = "/"),
           p_FFH = ft$p.value)
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(p_FFH_holm = stats::p.adjust(p_FFH, method = "holm"))  # 5 families = 5 tests

global_p_homog <- fisher_combine(stats::na.omit(homogeneity_results$p_FFH))
print(homogeneity_results)
cat(sprintf("\nFather x cycle homogeneity, combined (Fisher's method): p = %.3f\n", global_p_homog))
write_xlsx(homogeneity_results, "father_by_cycle_homogeneity.xlsx")

# father x cycle table (proportions within cycle) 

paternity_by_cycle <- fc_full |>
  dplyr::left_join(father_totals_by_family |>
                     dplyr::select(Extracted_MotherID, FatherID, Father_Rank),
                   by = c("Extracted_MotherID", "FatherID")) |>
  dplyr::group_by(Extracted_MotherID, EggCycle) |>
  dplyr::mutate(n_cycle = sum(Progeny_Contributed),
                Share_in_cycle = Progeny_Contributed / n_cycle) |>
  dplyr::ungroup() |>
  dplyr::arrange(Extracted_MotherID, Father_Rank, EggCycle)
write_xlsx(paternity_by_cycle, "paternity_by_cycle_per_family.xlsx")

# offspring per father by contribution rank

rank_summary <- father_totals_by_family |>
  dplyr::group_by(Father_Rank) |>
  dplyr::summarise(
    Mean_Progeny = mean(Total_Progeny),
    SE_Progeny   = stats::sd(Total_Progeny) / sqrt(dplyr::n()),
    N_Families   = dplyr::n(),
    .groups = "drop"
  )

merged_barplot_rank <- ggplot() +
  geom_col(data = rank_summary,
           aes(x = Father_Rank, y = Mean_Progeny, fill = Father_Rank),
           width = 0.6, color = "black", linewidth = 0.2) +
  geom_errorbar(data = rank_summary,
                aes(x = Father_Rank, ymin = Mean_Progeny - SE_Progeny,
                    ymax = Mean_Progeny + SE_Progeny),
                width = 0.2, linewidth = 0.5) +
  geom_jitter(data = father_totals_by_family,
              aes(x = Father_Rank, y = Total_Progeny),
              width = 0.15, height = 0, size = 2, alpha = 0.7,
              shape = 21, fill = "white", color = "black") +
  theme_bw() +
  labs(
    x = "Contribution rank (1 = most prolific father of the brood)",
    y = "Offspring assigned (mean \u00b1 SE across families)",
    subtitle = sprintf("Rskew vs equal sharing (Stouffer): p = %.3g | father x cycle homogeneity (Fisher): p = %.2f",
                       global_p_rskew, global_p_homog)
  ) +
  theme(legend.position = "none")

ggsave("Father_Contributions_Rank_barplot.png", plot = merged_barplot_rank,
       width = 12, height = 6, dpi = 300)
