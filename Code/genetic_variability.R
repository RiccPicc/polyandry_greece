#   N      = number of non-null genotyoped individuals for that locus
#   Na     = number of observed distinct allele
#   p_i    = allelic frequency of i-th allele
#   Ho     = observed heterozigosity = fraction of heterozigous individuals
#   He     = expected heterozigosity
#            He = (2N / (2N - 1)) * (1 - sum(p_i^2))
#   Ne     = number of effective alleles  = 1 / sum(p_i^2)
#   Fis    = inbreeding coefficient = 1 - Ho/He

loci <- c("Ae16", "Ae3", "Ae5", "Ae9") 

# data management
mothers_raw <- read.table("FemaleGenotype.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
offspring_raw <- read.table("OffspringGenotype.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
colnames(offspring_raw)[1] <- "OffspringID"

long_list <- list()

for (l in loci) {
  # madri
  a1 <- mothers_raw[[paste0(l, "-1")]]
  a2 <- mothers_raw[[paste0(l, "-2")]]
  long_list[[length(long_list) + 1]] <- data.frame(
    ID = as.character(mothers_raw$Female),
    Family = as.character(mothers_raw$Female),
    Locus = l,
    A1 = a1, A2 = a2,
    stringsAsFactors = FALSE
  )
  a1o <- offspring_raw[[paste0(l, "-1")]]
  a2o <- offspring_raw[[paste0(l, "-2")]]
  long_list[[length(long_list) + 1]] <- data.frame(
    ID = as.character(offspring_raw$OffspringID),
    Family = sub("_.*", "", as.character(offspring_raw$OffspringID)),
    Locus = l,
    A1 = a1o, A2 = a2o,
    stringsAsFactors = FALSE
  )
}

geno_long <- do.call(rbind, long_list)

# allele "0" -> NA
geno_long$A1[geno_long$A1 == 0] <- NA
geno_long$A2[geno_long$A2 == 0] <- NA
geno_long <- geno_long[!(is.na(geno_long$A1) & is.na(geno_long$A2)) | TRUE, ]  # tiene tutte le righe, NA gestiti dopo
geno_long$Missing <- is.na(geno_long$A1) | is.na(geno_long$A2)

families_with_offspring <- unique(sub("_.*", "", as.character(offspring_raw$OffspringID)))
geno_long <- geno_long[geno_long$Family %in% families_with_offspring, ]

# function to compute locus statistics from array of genotypes

locus_stats <- function(a1, a2) {
  ok <- !is.na(a1) & !is.na(a2)
  a1 <- a1[ok]; a2 <- a2[ok]
  N <- length(a1)
  if (N == 0) {
    return(data.frame(N = 0, Na = NA, Ho = NA, He = NA, Ne = NA, Fis = NA))
  }
  alleles <- c(a1, a2)
  freq <- table(alleles) / length(alleles)
  Na <- length(freq)
  sum_p2 <- sum(freq^2)
  Ho <- mean(a1 != a2)
  He <- if (N > 1) (2 * N / (2 * N - 1)) * (1 - sum_p2) else NA
  Ne <- if (sum_p2 > 0) 1 / sum_p2 else NA
  Fis <- if (!is.na(He) && He > 0) 1 - Ho / He else NA
  data.frame(N = N, Na = Na, Ho = round(Ho, 4), He = round(He, 4),
             Ne = round(Ne, 4), Fis = round(Fis, 4))
}

# statistics per family per locus


families <- sort(unique(geno_long$Family))

by_family_rows <- list()
for (fam in families) {
  for (l in loci) {
    sub <- geno_long[geno_long$Family == fam & geno_long$Locus == l, ]
    s <- locus_stats(sub$A1, sub$A2)
    by_family_rows[[length(by_family_rows) + 1]] <- cbind(Family = fam, Locus = l, s)
  }
}
family_stats <- do.call(rbind, by_family_rows)
rownames(family_stats) <- NULL

# mean by family of the 4 loci (N_ind = number of genotyped individuals for at least one locus)
n_ind_per_family <- sapply(families, function(fam) length(unique(geno_long$ID[geno_long$Family == fam])))

family_means <- aggregate(cbind(Na, Ho, He, Ne, Fis) ~ Family, data = family_stats, FUN = function(x) round(mean(x, na.rm = TRUE), 4))
family_means$N_ind <- n_ind_per_family[match(family_means$Family, families)]
family_means <- family_means[, c("Family", "N_ind", "Na", "Ho", "He", "Ne", "Fis")]

# OVERALL statistics (considering all families together, per locus + avgs)

overall_rows <- list()
for (l in loci) {
  sub <- geno_long[geno_long$Locus == l, ]
  s <- locus_stats(sub$A1, sub$A2)
  overall_rows[[length(overall_rows) + 1]] <- cbind(Locus = l, s)
}
overall_stats <- do.call(rbind, overall_rows)
rownames(overall_stats) <- NULL

overall_mean <- data.frame(
  N_ind = length(unique(geno_long$ID)),
  Na = round(mean(overall_stats$Na, na.rm = TRUE), 4),
  Ho = round(mean(overall_stats$Ho, na.rm = TRUE), 4),
  He = round(mean(overall_stats$He, na.rm = TRUE), 4),
  Ne = round(mean(overall_stats$Ne, na.rm = TRUE), 4),
  Fis = round(mean(overall_stats$Fis, na.rm = TRUE), 4)
)

# AGGREGATE statistics (aggregeta all the alleles togeter, both by family and overall families together)

family_pooled_rows <- list()
for (fam in families) {
  sub <- geno_long[geno_long$Family == fam, ]
  s <- locus_stats(sub$A1, sub$A2)
  n_ind <- length(unique(sub$ID))
  family_pooled_rows[[length(family_pooled_rows) + 1]] <- cbind(Family = fam, N_ind = n_ind, s)
}
family_pooled <- do.call(rbind, family_pooled_rows)
rownames(family_pooled) <- NULL

overall_pooled <- cbind(
  N_ind = length(unique(geno_long$ID)),
  locus_stats(geno_long$A1, geno_long$A2)
)

# creating output file 

write_txt_table <- function(df, path, title) {
  con <- file(path, "w")
  writeLines(paste0("### ", title), con)
  writeLines(paste0("# Generato da genetic_variability.R  -  ", Sys.Date()), con)
  writeLines("", con)
  writeLines(capture.output(print(df, row.names = FALSE)), con)
  writeLines("", con)
  close(con)
}

con <- file("genetic_variability_by_family.txt", "w")
writeLines("### Statistiche di variabilita' genetica per famiglia (madre + prole genotipizzata)", con)
writeLines(paste0("# Loci: ", paste(loci, collapse = ", ")), con)
writeLines(paste0("# Generato da genetic_variability.R  -  ", Sys.Date()), con)
writeLines("#", con)
writeLines("# N   = individui genotipizzati al locus (non mancanti)", con)
writeLines("# Na  = numero di alleli distinti", con)
writeLines("# Ho  = eterozigosi osservata", con)
writeLines("# He  = eterozigosi attesa (Nei, corretta per campione finito)", con)
writeLines("# Ne  = numero effettivo di alleli (1/sum(p_i^2))", con)
writeLines("# Fis = coefficiente di inincrocio (1 - Ho/He)", con)
writeLines("", con)
writeLines("## --- Per famiglia e locus ---", con)
writeLines(capture.output(print(family_stats, row.names = FALSE)), con)
writeLines("", con)
writeLines("## --- Medie per famiglia (media sui 4 loci, stimati separatamente) ---", con)
writeLines(capture.output(print(family_means, row.names = FALSE)), con)
writeLines("", con)
writeLines("## --- Aggregato per famiglia: tutti e 4 i loci messi insieme (pool unico di alleli, NON per locus) ---", con)
writeLines("# N qui = numero di genotipi locus x individuo nel pool (fino a 4 per individuo, uno per locus genotipizzato); N_ind = individui distinti", con)
writeLines(capture.output(print(family_pooled, row.names = FALSE)), con)
close(con)

con <- file("genetic_variability_overall.txt", "w")
writeLines("### Statistiche di variabilita' genetica complessive (tutte le famiglie insieme)", con)
writeLines(paste0("# Loci: ", paste(loci, collapse = ", ")), con)
writeLines(paste0("# Generato da genetic_variability.R  -  ", Sys.Date()), con)
writeLines("#", con)
writeLines("# N   = individui genotipizzati al locus (non mancanti)", con)
writeLines("# Na  = numero di alleli distinti", con)
writeLines("# Ho  = eterozigosi osservata", con)
writeLines("# He  = eterozigosi attesa (Nei, corretta per campione finito)", con)
writeLines("# Ne  = numero effettivo di alleli (1/sum(p_i^2))", con)
writeLines("# Fis = coefficiente di inincrocio (1 - Ho/He)", con)
writeLines("", con)
writeLines("## --- Per locus (tutte le famiglie insieme) ---", con)
writeLines(capture.output(print(overall_stats, row.names = FALSE)), con)
writeLines("", con)
writeLines("## --- Media complessiva sui 4 loci (stimati separatamente) ---", con)
writeLines(capture.output(print(overall_mean, row.names = FALSE)), con)
writeLines("", con)
writeLines("## --- Aggregato su tutte le famiglie e tutti i loci insieme (pool unico di alleli, NON per locus) ---", con)
writeLines("# N qui = numero di genotipi locus x individuo nel pool (fino a 4 per individuo, uno per locus genotipizzato); N_ind = individui distinti", con)
writeLines(capture.output(print(overall_pooled, row.names = FALSE)), con)
close(con)

cat("Scritto: genetic_variability_by_family.txt\n")
cat("Scritto: genetic_variability_overall.txt\n")
cat("\nFamiglie trovate:", paste(families, collapse = ", "), "\n")
cat("Numero famiglie:", length(families), "\n")


