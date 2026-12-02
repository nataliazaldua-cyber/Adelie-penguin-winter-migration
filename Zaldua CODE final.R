# Molt reshapes individual specialization and within-population foraging niche structure in Adélie penguins

# --- Package setup ---------------------------------------------------------
# install.packages(c("tidyverse", "lme4", "lmerTest", "fitdistrplus",
#                    "emmeans", "mclust", "ellipse", "RInSp", "patchwork"))

library(tidyverse)
library(lme4)
library(lmerTest)
library(dplyr)
library(fitdistrplus)
library(emmeans)
library(mclust)
library(ellipse)
library(RInSp)
library(ggplot2)
library(patchwork)

# Script behavior:
# * reads Zaldua_DATA_CN_tail-feathers.csv from the working directory
# * writes plots to a "results/" directory
# * all output locations are portable and do not depend on a local Windows path

output_dir <- "results"
dir.create(output_dir, showWarnings = FALSE)

DF <- read.csv2("Zaldua_DATA_CN_tail-feathers.csv",
                header = TRUE,
                stringsAsFactors = TRUE,
                dec = ".",
                na.strings = c("NA", "", "N/A"))
str(DF)

## N distribution
norm <- fitdist(as.vector(na.omit(DF$d15N)), dist = "norm")
lnorm <- fitdist(as.vector(na.omit(DF$d15N)), dist = "lnorm")

par(mfrow = c(1, 2), mar = c(4, 4, 2, 2))
cdfcomp(list(norm, lnorm), legendtext = c("normal", "lognormal"))
qqcomp(list(norm, lnorm), addlegend = TRUE, ynoise = TRUE,
       legendtext = c("normal", "lognormal"))
par(mfrow = c(1, 1))

gofstat(list(norm, lnorm), fitnames = c("normal", "lognormal"))

# Continue with logN
modelo_N <- lmer(log(d15N) ~ Stage_2 + (1 + Stage_2 | ind), data = DF)
summary(modelo_N)
anova(modelo_N)

emmeans(modelo_N, pairwise ~ Stage_2, adjust = "bonferroni")

## C distribution
DF <- DF %>% mutate(d13Cpos = d13C * -1) # Convert negative C values to positive
norm <- fitdist(as.vector(na.omit(DF$d13Cpos)), dist = "norm")
lnorm <- fitdist(as.vector(na.omit(DF$d13Cpos)), dist = "lnorm")

par(mfrow = c(1, 2), mar = c(4, 4, 2, 2))
cdfcomp(list(norm, lnorm), legendtext = c("normal", "lognormal"))
qqcomp(list(norm, lnorm), addlegend = TRUE, ynoise = TRUE,
       legendtext = c("normal", "lognormal"))
par(mfrow = c(1, 1))

gofstat(list(norm, lnorm), fitnames = c("normal", "lognormal"))

modelo_C <- lmer(d13C ~ Stage_2 + (1 + Stage_2 | ind), data = DF)
summary(modelo_C)
anova(modelo_C)

emmeans(modelo_C, pairwise ~ Stage_2, adjust = "bonferroni") # post-hoc

# Estimation of general means per stage
datos_medias <- DF %>%
  group_by(ind, Stage_2) %>%
  summarise(
    d15N = mean(d15N, na.rm = TRUE),
    d13C = mean(d13C, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    ind = factor(ind),
    Stage_2 = factor(Stage_2, levels = c("Pre-Molt", "Molt", "Post-Molt"))
  )

stage_means <- datos_medias %>%
  group_by(Stage_2) %>%
  summarise(
    mean_d15N = mean(d15N, na.rm = TRUE),
    sd_d15N = sd(d15N, na.rm = TRUE),
    mean_d13C = mean(d13C, na.rm = TRUE),
    sd_d13C = sd(d13C, na.rm = TRUE),
    .groups = "drop"
  )
print(stage_means)

#########################################
# Cluster analysis
#########################################

# Remove molt to compare between pre- and post-molt
DF <- DF %>% filter(Stage_2 != "Molt")

DF2 <- DF %>%
  filter(!is.na(d15N), !is.na(d13C)) %>%
  mutate(ind = as.factor(ind), Stage_2 = as.factor(Stage_2))

pre <- DF2 %>% filter(Stage_2 == "Pre-Molt")
post <- DF2 %>% filter(Stage_2 == "Post-Molt")

# Fit Gaussian mixture models
mix_pre <- Mclust(pre[, c("d13C", "d15N")])
summary(mix_pre)
mix_post <- Mclust(post[, c("d13C", "d15N")])
summary(mix_post)

mix_pre$G
mix_post$G
mix_pre$bic
mix_post$bic

plot(mix_pre, what = "BIC")
plot(mix_post, what = "BIC")

# Assign clusters
pre$cluster <- factor(mix_pre$classification)
post$cluster <- factor(mix_post$classification)
iso_points <- rbind(pre, post)

get_mclust_ellipses <- function(model, level = 0.68) {
  ell_list <- list()

  for (k in 1:model$G) {
    mu <- model$parameters$mean[, k]
    sigma <- model$parameters$variance$sigma[, , k]

    ell <- as.data.frame(ellipse(sigma, centre = mu, level = level))
    ell$cluster <- factor(k)
    ell_list[[k]] <- ell
  }

  do.call(rbind, ell_list)
}

ell_pre <- get_mclust_ellipses(mix_pre)
ell_post <- get_mclust_ellipses(mix_post)
ell_pre$Stage_2 <- "Pre-Molt"
ell_post$Stage_2 <- "Post-Molt"
ell_all <- rbind(ell_pre, ell_post)

centroids <- iso_points %>%
  group_by(Stage_2, cluster) %>%
  summarise(meanC = mean(d13C), meanN = mean(d15N), .groups = "drop")

iso_points$Stage_2 <- factor(iso_points$Stage_2,
                             levels = c("Pre-Molt", "Post-Molt"))
iso_points$group <- paste0(
  ifelse(iso_points$Stage_2 == "Pre-Molt", "Pre-", "Post-"),
  iso_points$cluster
)
ell_all$Stage_2 <- factor(ell_all$Stage_2,
                          levels = c("Pre-Molt", "Post-Molt"))
ell_all$group <- paste0(
  ifelse(ell_all$Stage_2 == "Pre-Molt", "Pre-", "Post-"),
  ell_all$cluster
)
centroids$Stage_2 <- factor(centroids$Stage_2,
                            levels = c("Pre-Molt", "Post-Molt"))
centroids$group <- paste0(
  ifelse(centroids$Stage_2 == "Pre-Molt", "Pre-", "Post-"),
  centroids$cluster
)

p <- ggplot() +
  geom_point(data = iso_points,
             aes(d13C, d15N, color = group), size = 2.5, alpha = 0.8) +
  geom_path(data = ell_all,
            aes(x = d13C, y = d15N, color = group), linewidth = 1.3) +
  geom_point(data = centroids,
             aes(meanC, meanN, color = group), shape = 17, size = 4) +
  facet_wrap(~Stage_2, nrow = 1) +
  labs(x = expression(delta^{13}*C),
       y = expression(delta^{15}*N),
       color = "Foraging group") +
  theme_classic(base_size = 14)

print(p)
ggsave(file.path(output_dir, "foraging_groups.png"), p,
       width = 10, height = 5, dpi = 300)

################################################################################
# Within-population isotopic niche structure
################################################################################

calc_RInSp <- function(data) {
  iso <- import.RInSp(data, col.header = TRUE, row.names = 1, data.type = "double")
  res <- WTcMC(iso, replicates = 999, weight = "equal", print.ris = TRUE)
  metrics <- res$montecarlo[1, ]

  data.frame(
    WIC = metrics["WIC"],
    BIC = metrics["BIC"],
    TNW = metrics["TNW"],
    ITS = res$WonT,
    p_value = res$p.value
  )
}

DF2 <- DF %>%
  arrange(ind, Sample.ID) %>%
  group_by(ind) %>%
  mutate(rep = row_number()) %>%
  ungroup()

C_matrix <- DF2 %>%
  dplyr::select(ind, rep, d13C) %>%
  pivot_wider(names_from = rep, values_from = d13C, names_prefix = "C")

N_matrix <- DF2 %>%
  dplyr::select(ind, rep, d15N) %>%
  pivot_wider(names_from = rep, values_from = d15N, names_prefix = "N")

IND <- C_matrix %>% left_join(N_matrix, by = "ind")

# The original script assumes each stage has a fixed number of repeated samples.
# Stage filtering is used below where column layout is more robust.
N_total <- IND[, c(1, grep("^N", names(IND)))]
C_total <- IND[, c(1, grep("^C", names(IND)))]
C_total[, -1] <- C_total[, -1] * -1

N_pre <- DF2 %>% filter(Stage_2 == "Pre-Molt") %>%
  dplyr::select(ind, rep, d15N) %>%
  pivot_wider(names_from = rep, values_from = d15N, names_prefix = "N")
C_pre <- DF2 %>% filter(Stage_2 == "Pre-Molt") %>%
  dplyr::select(ind, rep, d13C) %>%
  pivot_wider(names_from = rep, values_from = d13C, names_prefix = "C")
C_pre[, -1] <- C_pre[, -1] * -1

N_post <- DF2 %>% filter(Stage_2 == "Post-Molt") %>%
  dplyr::select(ind, rep, d15N) %>%
  pivot_wider(names_from = rep, values_from = d15N, names_prefix = "N")
C_post <- DF2 %>% filter(Stage_2 == "Post-Molt") %>%
  dplyr::select(ind, rep, d13C) %>%
  pivot_wider(names_from = rep, values_from = d13C, names_prefix = "C")
C_post[, -1] <- C_post[, -1] * -1

results <- rbind(
  cbind(Period = "Total", Isotope = "N", calc_RInSp(N_total)),
  cbind(Period = "Total", Isotope = "C", calc_RInSp(C_total)),
  cbind(Period = "Pre-moult", Isotope = "N", calc_RInSp(N_pre)),
  cbind(Period = "Pre-moult", Isotope = "C", calc_RInSp(C_pre)),
  cbind(Period = "Post-moult", Isotope = "N", calc_RInSp(N_post)),
  cbind(Period = "Post-moult", Isotope = "C", calc_RInSp(C_post))
)
print(results)
write.csv(results, file.path(output_dir, "population_niche_metrics.csv"), row.names = FALSE)

# Individual specialization plots
calc_S <- function(data, isotope) {
  TNW <- var(data[[isotope]], na.rm = TRUE)

  data %>%
    group_by(ind) %>%
    summarise(
      mean_iso = mean(.data[[isotope]], na.rm = TRUE),
      WIC = var(.data[[isotope]], na.rm = TRUE),
      S = WIC / TNW,
      .groups = "drop"
    )
}

S_N_total <- calc_S(DF, "d15N")
S_C_total <- calc_S(DF, "d13C")

S_total <- S_N_total %>%
  rename(WIC_N = WIC, S_N = S, mean_N = mean_iso) %>%
  left_join(
    S_C_total %>% rename(WIC_C = WIC, S_C = S, mean_C = mean_iso),
    by = "ind"
  )

S_period <- DF %>%
  group_by(Stage_2) %>%
  group_modify(~{
    S_N <- calc_S(.x, "d15N")
    S_C <- calc_S(.x, "d13C")

    out <- S_N %>%
      rename(WIC_N = WIC, S_N = S, mean_N = mean_iso) %>%
      left_join(
        S_C %>% rename(WIC_C = WIC, S_C = S, mean_C = mean_iso),
        by = "ind"
      )
    out$Stage_2 <- unique(.x$Stage_2)
    out
  })

S_period <- S_period %>%
  group_by(Stage_2) %>%
  mutate(
    S_N_scaled = S_N / max(S_N, na.rm = TRUE),
    S_C_scaled = S_C / max(S_C, na.rm = TRUE)
  ) %>%
  ungroup()

S_period <- S_period %>%
  mutate(Stage_2 = factor(Stage_2, levels = c("Pre-Molt", "Post-Molt")))

cols <- c("Pre-Molt" = "#8E63B0", "Post-Molt" = "#F28E2B")
common_theme <- theme_classic(base_size = 10) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.title = element_text(face = "bold"))

p1 <- ggplot(S_period, aes(x = S_N_scaled, fill = Stage_2)) +
  annotate("rect", xmin = 0, xmax = 0.25, ymin = -Inf, ymax = Inf,
           alpha = 0.2, fill = "grey15") +
  annotate("rect", xmin = 0.25, xmax = 0.5, ymin = -Inf, ymax = Inf,
           alpha = 0.05, fill = "grey15") +
  annotate("rect", xmin = 0.5, xmax = 1, ymin = -Inf, ymax = Inf,
           alpha = 0.01, fill = "grey15") +
  geom_density(bw = 0.03, alpha = 0.9, color = NA) +
  facet_wrap(~Stage_2) +
  geom_vline(xintercept = c(0.25, 0.5), linewidth = c(0.9, 1.2),
             linetype = "dashed") +
  coord_cartesian(xlim = c(0, 1)) +
  scale_fill_manual(values = cols) +
  labs(x = expression("Specialization index ("*delta^{15}*"N)"), y = "Density") +
  common_theme

p2 <- ggplot(S_period, aes(x = S_C_scaled, fill = Stage_2)) +
  annotate("rect", xmin = 0, xmax = 0.25, ymin = -Inf, ymax = Inf,
           alpha = 0.2, fill = "grey15") +
  annotate("rect", xmin = 0.25, xmax = 0.5, ymin = -Inf, ymax = Inf,
           alpha = 0.05, fill = "grey15") +
  annotate("rect", xmin = 0.5, xmax = 1, ymin = -Inf, ymax = Inf,
           alpha = 0.01, fill = "grey15") +
  geom_density(bw = 0.03, alpha = 0.9, color = NA) +
  facet_wrap(~Stage_2) +
  geom_vline(xintercept = c(0.25, 0.5), linewidth = c(0.9, 1.2),
             linetype = "dashed") +
  coord_cartesian(xlim = c(0, 1)) +
  scale_fill_manual(values = cols) +
  labs(x = expression("Specialization index ("*delta^{13}*"C)"), y = "Density") +
  common_theme

specialization_plot <- p1 / p2 + plot_annotation(tag_levels = "A")
print(specialization_plot)
ggsave(file.path(output_dir, "individual_specialization.png"), specialization_plot,
       width = 8, height = 8, dpi = 300)

# Individual strategies
centroid_pop_period <- DF2 %>%
  group_by(Stage_2) %>%
  summarise(pop_d13C = mean(d13C, na.rm = TRUE),
            pop_d15N = mean(d15N, na.rm = TRUE),
            .groups = "drop")

centroid_ind_period <- DF2 %>%
  group_by(ind, Stage_2) %>%
  summarise(ind_d13C = mean(d13C, na.rm = TRUE),
            ind_d15N = mean(d15N, na.rm = TRUE),
            n = n(),
            .groups = "drop")

centroid_ind_period <- centroid_ind_period %>%
  left_join(centroid_pop_period, by = "Stage_2") %>%
  mutate(dist_to_pop = sqrt((ind_d13C - pop_d13C)^2 +
                              (ind_d15N - pop_d15N)^2))

DF_period <- DF2 %>%
  left_join(centroid_ind_period[, c("ind", "Stage_2", "ind_d13C", "ind_d15N")],
            by = c("ind", "Stage_2")) %>%
  mutate(dist_to_ind = sqrt((d13C - ind_d13C)^2 +
                              (d15N - ind_d15N)^2))

var_intra_period <- DF_period %>%
  group_by(ind, Stage_2) %>%
  summarise(intra_var = mean(dist_to_ind, na.rm = TRUE),
            sd_intra = sd(dist_to_ind, na.rm = TRUE),
            n = n(),
            .groups = "drop")

results_period <- centroid_ind_period %>%
  left_join(var_intra_period, by = c("ind", "Stage_2"))
print(results_period)
write.csv(results_period, file.path(output_dir, "individual_strategy_metrics.csv"), row.names = FALSE)

results_period$Stage_2 <- factor(results_period$Stage_2,
                                 levels = c("Pre-Molt", "Post-Molt"))
mean_intra <- mean(results_period$intra_var, na.rm = TRUE)
mean_dist <- mean(results_period$dist_to_pop, na.rm = TRUE)

strategy_plot <- ggplot(results_period,
                        aes(x = intra_var, y = dist_to_pop, color = Stage_2)) +
  geom_jitter(size = 4, alpha = 0.9, width = 0.005, height = 0.005) +
  geom_path(aes(group = ind), linewidth = 0.8, alpha = 0.6, color = "gray") +
  geom_vline(xintercept = mean_intra, linetype = "dashed", linewidth = 0.8) +
  geom_hline(yintercept = mean_dist, linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = c("Pre-Molt" = "#5B2A86",
                                "Post-Molt" = "#F28E2B")) +
  labs(x = "Intra-individual isotopic variability",
       y = "Distance to population centroid",
       color = "Period") +
  theme_classic(base_size = 12)

print(strategy_plot)
ggsave(file.path(output_dir, "individual_strategies.png"), strategy_plot,
       width = 8, height = 6, dpi = 300)
