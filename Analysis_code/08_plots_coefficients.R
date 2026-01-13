# Plots for all coefficient estimates 

load("results_simData.RData")
load("my_targets.RData")

models <- list(
  Approach1 = test1,
  Approach2 = test2,
  Approach3 = test3,
  Approach4 = test4,
  Approach5 = test5
)
names(models) <- c("Path A", "Path B", "Path C", "Path D", "Path E")

summarise_estimates <- function(est_mat, err_mat, err_mat_rel, myBeta, conf_level = 0.95) {
  est_mat <- as.matrix(est_mat)
  err_mat <- as.matrix(err_mat)
  err_mat_rel <- as.matrix(err_mat_rel)
  stopifnot(all(dim(est_mat) == dim(err_mat)))
  
  alpha <- 1 - conf_level
  lower <- alpha / 2
  upper <- 1 - alpha / 2
  
  mean_est  <- rowMeans(est_mat, na.rm = TRUE)
  mean_diff <- rowMeans(err_mat, na.rm = TRUE)  
  mean_diff_rel <- rowMeans(err_mat_rel, na.rm = TRUE) 
  # MAE
  MAE <- rowMeans(abs(err_mat), na.rm = TRUE)
  
  
  lwr_est <- apply(est_mat, 1, quantile, probs = lower, na.rm = TRUE)
  upr_est <- apply(est_mat, 1, quantile, probs = upper, na.rm = TRUE)
  
  lwr_bias <- apply(err_mat, 1, quantile, probs = lower, na.rm = TRUE)
  upr_bias <- apply(err_mat, 1, quantile, probs = upper, na.rm = TRUE)
  
  lwr_bias_rel <- apply(err_mat_rel, 1, quantile, probs = lower, na.rm = TRUE)
  upr_bias_rel <- apply(err_mat_rel, 1, quantile, probs = upper, na.rm = TRUE)
  
  # proportion of results with same sign
  est_mat2 <- cbind(myBeta, est_mat)
  props_sign <- apply(est_mat2, 1, function(x) mean(sign(x[-1]) == sign(x[1])))
  
  
  term <- rownames(est_mat)
  
  data.frame(
    term      = if (is.null(term)) NA_character_ else term,
    mean_est  = mean_est,
    lwr_est   = lwr_est,
    upr_est   = upr_est,
    MAE       = MAE, 
    mean_diff = mean_diff,
    lwr_bias  = lwr_bias,
    upr_bias  = upr_bias,
    mean_diff_rel = mean_diff_rel,
    lwr_bias_rel  = lwr_bias_rel,
    upr_bias_rel  = upr_bias_rel,
    props_sign  = props_sign,
    row.names = NULL
  )
}

all_summaries <- list()
k <- 1

for (model_name in names(models)) {
  mobj <- models[[model_name]]$results_models
  
  ## ----- logit -----
  # IMID
  df <- summarise_estimates(
    est_mat  = mobj$logit$all_est_IMID,
    err_mat  = mobj$logit$error_est_IMID,
    err_mat_rel = mobj$logit$error_est_IMID_rel,
    myBeta = my_targets$beta$IMID
  )
  df$model  <- model_name
  df$method <- "logit"
  df$target <- "IMID"
  all_summaries[[k]] <- df; k <- k + 1
  
  # FMS
  df <- summarise_estimates(
    est_mat  = mobj$logit$all_est_FMS,
    err_mat  = mobj$logit$error_est_FMS,
    err_mat_rel = mobj$logit$error_est_FMS_rel,
    myBeta = my_targets$beta$FMS
  )
  df$model  <- model_name
  df$method <- "logit"
  df$target <- "FMS"
  all_summaries[[k]] <- df; k <- k + 1
  
  ## ----- logit.dep -----
  # IMID
  df <- summarise_estimates(
    est_mat  = mobj$logit.dep$all_est_IMID,
    err_mat  = mobj$logit.dep$error_est_IMID,
    err_mat_rel = mobj$logit.dep$error_est_IMID_rel,
    myBeta = my_targets$beta$IMID
  )
  df$model  <- model_name
  df$method <- "logit.dep"
  df$target <- "IMID"
  all_summaries[[k]] <- df; k <- k + 1
  
  # FMS
  df <- summarise_estimates(
    est_mat  = mobj$logit.dep$all_est_FMS,
    err_mat  = mobj$logit.dep$error_est_FMS,
    err_mat_rel = mobj$logit.dep$error_est_FMS_rel,
    myBeta = my_targets$beta$FMS
  )
  df$model  <- model_name
  df$method <- "logit.dep"
  df$target <- "FMS"
  all_summaries[[k]] <- df; k <- k + 1
  
  ## ----- probit -----
  # IMID
  df <- summarise_estimates(
    est_mat  = mobj$probit$all_est_IMID,
    err_mat  = mobj$probit$error_est_IMID,
    err_mat_rel = mobj$probit$error_est_IMID_rel,
    myBeta = my_targets$beta$IMID
  )
  df$model  <- model_name
  df$method <- "probit"
  df$target <- "IMID"
  all_summaries[[k]] <- df; k <- k + 1
  
  # FMS
  df <- summarise_estimates(
    est_mat  = mobj$probit$all_est_FMS,
    err_mat  = mobj$probit$error_est_FMS,
    err_mat_rel = mobj$probit$error_est_FMS_rel,
    myBeta = my_targets$beta$FMS
  )
  df$model  <- model_name
  df$method <- "probit"
  df$target <- "FMS"
  all_summaries[[k]] <- df; k <- k + 1
  
  ## ----- multinom -----
  # IMID_only
  df <- summarise_estimates(
    est_mat  = mobj$multinom$all_est_IMID_only,
    err_mat  = mobj$multinom$error_est_IMID_only,
    err_mat_rel  = mobj$multinom$error_est_IMID_only_rel,
    myBeta = my_targets$beta$IMID_only
  )
  df$model  <- model_name
  df$method <- "multinom"
  df$target <- "IMID_only"
  all_summaries[[k]] <- df; k <- k + 1
  
  # FMS_only
  df <- summarise_estimates(
    est_mat  = mobj$multinom$all_est_FMS_only,
    err_mat  = mobj$multinom$error_est_FMS_only,
    err_mat_rel  = mobj$multinom$error_est_FMS_only_rel,
    myBeta = my_targets$beta$FMS_only
  )
  df$model  <- model_name
  df$method <- "multinom"
  df$target <- "FMS_only"
  all_summaries[[k]] <- df; k <- k + 1
  
  # IMID_FMS
  df <- summarise_estimates(
    est_mat  = mobj$multinom$all_est_IMID_FMS,
    err_mat  = mobj$multinom$error_est_IMID_FMS,
    err_mat_rel  = mobj$multinom$error_est_IMID_FMS_rel,
    myBeta = my_targets$beta$IMID_FMS
  )
  df$model  <- model_name
  df$method <- "multinom"
  df$target <- "IMID_FMS"
  all_summaries[[k]] <- df; k <- k + 1
  
  ## ----- NORTA -----
  # IMID
  df <- summarise_estimates(
    est_mat  = mobj$NORTA$all_est_IMID,
    err_mat  = mobj$NORTA$error_est_IMID,
    err_mat_rel  = mobj$NORTA$error_est_IMID_rel,
    myBeta = my_targets$Sigma[,"IMID"]
  )
  df$model  <- model_name
  df$method <- "NORTA"
  df$target <- "IMID"
  all_summaries[[k]] <- df; k <- k + 1
  
  # FMS
  df <- summarise_estimates(
    est_mat  = mobj$NORTA$all_est_FMS,
    err_mat  = mobj$NORTA$error_est_FMS,
    err_mat_rel  = mobj$NORTA$error_est_FMS_rel,
    myBeta = my_targets$Sigma[,"FMS"]
  )
  df$model  <- model_name
  df$method <- "NORTA"
  df$target <- "FMS"
  all_summaries[[k]] <- df; k <- k + 1
}

summary_all_models <- do.call(rbind, all_summaries)

library(stringr)
summary_all_models$term <- str_remove(summary_all_models$term, "FMS.")
summary_all_models$term <- str_remove(summary_all_models$term, "IMID.")
summary_all_models <- summary_all_models[!summary_all_models$term %in% c("(Intercept)", "IMID", "FMS"),]
summary_all_models[summary_all_models$method == "NORTA", "method"] <- "correlation"
summary_all_models[summary_all_models$method == "logit.dep", "method"] <- "dep.logit"
summary_all_models[summary_all_models$method == "logit", "method"] <- "ind.logit     "
summary_all_models[summary_all_models$method == "multinom", "method"] <- "multinom   "


summary_all_models[summary_all_models$term == "Sum_FIRST", "term"] <- "FiRST"
summary_all_models[summary_all_models$term == "NRS_Pain", "term"] <- "NRS"
summary_all_models[summary_all_models$term == "Tender_Points", "term"] <- "Tender"

#-----------------------------------------------------------------
library(ggplot2)
library(scales)
library(xtable)
library(patchwork)

plotData <- summary_all_models
plotData$model <- factor(plotData$model, levels = c("Path A", "Path B", "Path C", "Path D", "Path E"))
plotData$method <- factor(plotData$method, levels = c("ind.logit     ", "dep.logit", "probit", "multinom   ", 
                                                      "correlation"))
plotData$target  <- as.character(plotData$target)

plotData$target <- factor(
  plotData$target,
  levels = c("IMID", "FMS", "IMID_only", "FMS_only", "IMID_FMS"),
  labels = c(
    "IMID", 
    "FMS",
    "onlyIMID", 
    "onlyFMS", 
    "IMID&FMS"
  )
)

col_map <- c(
  "IMID"      = "#87B4A3",
  "FMS"       = "#7B6FB3",
  "onlyIMID"  = "#C48E3A",
  "onlyFMS"   = "#A9565A",
  "IMID&FMS" = "#004B73"
)

plotData$props_sign_orig <- plotData$props_sign
plotData$props_sign <- round(plotData$props_sign,2)
plotData$props_sign[plotData$props_sign == 1.00] <- NA

plotData_age <- plotData[plotData$term == "Age", ]

# table for proportions
props_age <- dplyr::select(plotData_age, c(model, method, target, props_sign))
props_age_long <- tidyr::pivot_wider(props_age, names_from = c(model), values_from = props_sign)
props_age_long <- props_age_long[,c(2,1,3:7)]

print(xtable(props_age_long), include.rownames = FALSE)

# plot
# legend
legend_plot <- ggplot(plotData_age, aes(x = mean_diff_rel, y = target, color = target)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4,
                 linewidth = 0.7) +
  geom_point(size = 2) +
  facet_grid(cols = vars(model), rows = vars(method), scales = "free_x", switch = "y") +
  theme_bw() +
  scale_y_discrete(limits = rev(levels(plotData_age$target))) +
  scale_color_manual(values = col_map, breaks = names(col_map),
                     name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for h = Age and j = ")) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 14)
  )

# Updated get_legend function 
get_legend_fixed <- function(plot) {
  tmp <- ggplot_gtable(ggplot_build(plot))
  legend <- grep('guide-box-bottom', tmp$layout$name, fixed = TRUE)  
  legend_grob <- tmp$grobs[[legend]]
  return(legend_grob)
}

external_legend <- get_legend_fixed(legend_plot)
#----------

plot_top <- ggplot(
  subset(plotData_age, method %in% levels(plotData_age$method)[1:3] & target %in% levels(plotData_age$target)[1:2]),
  aes(x = mean_diff_rel, y = target, color = target)
) +
  geom_vline(aes(xintercept = 0), linetype = "dotted",
             color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4, linewidth = 0.7) +
  geom_point(size = 2) +
  facet_grid(cols = vars(model), rows = vars(method),
             scales = "free_x", switch = "y") +
  #----
geom_text(
  aes(x = upr_bias_rel, label = scales::percent(props_sign, accuracy = 1)),
  hjust = -0.3,     # Horizontal adjustment: negative moves it to the right
  size = 3.5,
  color = "black",
  na.rm = TRUE      # Ignores rows with missing values
) +
  #---
  theme_bw() +
  labs(
    title = "",
    x = "",
    y = " "
  ) +
  scale_y_discrete(
    limits = rev(levels(plotData_age$target)[1:2]), 
    labels = scales::parse_format()
  ) +
  scale_x_continuous(
    breaks = scales::extended_breaks(n = 4)
  ) +
  coord_cartesian(clip = "off") +
  scale_color_manual(
    values = col_map,
    breaks = names(col_map),
    name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for h = Age and j = "),
    labels = scales::parse_format()
  ) +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.y  = element_blank(),
    legend.position = "none",
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.key = element_blank(),
    axis.text    = element_text(size = 10, angle = 45, hjust = 0.8),
    axis.title   = element_text(size = 14),
    strip.text.x = element_text(size = 14),
    strip.text.y = element_text(size = 14, angle = 360),
    strip.text.y.left = element_text(angle = 0, hjust = 0)
  )

plot_mid <- ggplot(
  subset(plotData_age, method %in% levels(plotData_age$method)[4] & target %in% levels(plotData_age$target)[3:5]),
  aes(x = mean_diff_rel, y = target, color = target)
) +
  geom_vline(aes(xintercept = 0), linetype = "dotted",
             color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4, linewidth = 0.7) +
  geom_point(size = 2) +
  facet_grid(cols = vars(model), rows = vars(method),
             scales = "free_x", switch = "y") +
  geom_text(
    aes(x = upr_bias_rel, label = scales::percent(props_sign, accuracy = 1)),
    hjust = -0.3,                 # Horizontal adjustment: negative moves it to the right
    size = 3.5,
    color = "black",
    na.rm = TRUE                  # Ignores rows with missing values
  ) +
  theme_bw() +
  labs(
    title = "",
    x = "",
    y = " "
  ) +
  scale_y_discrete(
    limits = rev(levels(plotData_age$target)[3:5]), 
    labels = scales::parse_format()
  ) +
  scale_x_continuous(
    breaks = scales::extended_breaks(n = 4)
  ) +
  coord_cartesian(clip = "off") +
  scale_color_manual(
    values = col_map,
    breaks = names(col_map),
    name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for h = Age and j = "),
    labels = scales::parse_format()
  ) +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.y  = element_blank(),
    legend.position = "none",
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.key = element_blank(),
    axis.text    = element_text(size = 10, angle = 45, hjust = 0.8),
    axis.title   = element_text(size = 14),
    strip.text.x = element_blank(),
    strip.text.y = element_text(size = 14, angle = 360),
    strip.text.y.left = element_text(angle = 0, hjust = 0)
  )

plot_bottom <- ggplot(
  subset(plotData_age, method == levels(plotData_age$method)[5] & target %in% levels(plotData_age$target)[1:2]),
  aes(x = mean_diff_rel, y = target, color = target)
) +
  geom_vline(aes(xintercept = 0), linetype = "dotted",
             color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4, linewidth = 0.7) +
  geom_point(size = 2) +
  geom_text(
    aes(x = upr_bias_rel, label = scales::percent(props_sign, accuracy = 1)),
    hjust = -0.3,                 # Horizontal adjustment: negative moves it to the right
    size = 3.5,
    color = "black",
    na.rm = TRUE                  # Ignores rows with missing values
  ) +
  facet_grid(cols = vars(model), rows = vars(method),
             scales = "free_x", switch = "y") +
  theme_bw() +
  labs(
    title = "",
    x = "Relative difference between estimated and input value",
    y = " "
  ) +
  scale_y_discrete(
    limits = rev(levels(plotData_age$target)[1:2]), 
    labels = scales::parse_format()
  ) +
  scale_x_continuous(
    breaks = scales::extended_breaks(n = 3),
    limits = c(-1.4, 0.3)
  ) +
  scale_color_manual(
    values = col_map,
    breaks = names(col_map),
    limits = names(col_map), 
    drop = FALSE, 
    name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for h = Age and j = "),
    labels = scales::parse_format()
  ) +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.y  = element_blank(),
    legend.position = "none",   
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    axis.text    = element_text(size = 10, angle = 45, hjust = 0.8),
    axis.title   = element_text(size = 14),
    strip.text.x = element_blank(),
    strip.text.y = element_text(size = 14, angle = 360),
    strip.text.y.left = element_text(angle = 0, hjust = 0)
  )

# combine
combiPlot_age <- plot_top / plot_spacer() / plot_mid / plot_spacer() / plot_bottom /
  external_legend + plot_layout(heights = c(3,  -0.9, 1, -0.9, 1, 0.5))

combiPlot_age

pdf("Plots/age.pdf", width = 280/25.4, height = 180/25.4, colormodel = "cmyk") 
print(combiPlot_age)
dev.off()

ggsave("Plots/combiPlot_age_sep.png")
#------------------------------------
# Plots for all other covariates are generated in the same way. 

#---------------------------------------------------------
# combination plot (diagonal for all covariates)

plotData_diag <- plotData[(plotData$model == "Path A" & plotData$method == "ind.logit     ") |
                            (plotData$model == "Path B" & plotData$method == "dep.logit") |
                            (plotData$model == "Path C" & plotData$method == "probit") |
                            (plotData$model == "Path D" & plotData$method == "multinom   ") |
                            (plotData$model == "Path E" & plotData$method == "correlation")
                          ,]

plotData_diag$term <- factor(
  plotData_diag$term,
  c("Age", "Sex", "CRP", "FiRST", "NRS", "Tender"),
  labels = c(
    "h == Age",
    "h == Sex",
    "h == CRP",
    "h == FiRST",
    "h == NRS",
    "h == Tender"
  )
)

model_names <- c(
  "Path A" = "Path A; ind.logit    ",
  "Path B" = "Path B; dep.logit",
  "Path C" = "Path C; probit",
  "Path D" = "Path D; multinom  ",
  "Path E" = "Path E; correlation"
)

# legend
legend_plot <- ggplot(plotData_diag, aes(x = mean_diff_rel, y = target, color = target)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4,
                 linewidth = 0.7) +
  geom_point(size = 2) +
  facet_grid(cols = vars(model), rows = vars(method), scales = "free_x", switch = "y") +
  theme_bw() +
  scale_y_discrete(limits = rev(levels(plotData_diag$target))) +
  scale_color_manual(values = col_map, breaks = names(col_map),
                     name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for j = ")) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 14)
  )
# Updated get_legend function 
get_legend_fixed <- function(plot) {
  tmp <- ggplot_gtable(ggplot_build(plot))
  legend <- grep('guide-box-bottom', tmp$layout$name, fixed = TRUE) 
  legend_grob <- tmp$grobs[[legend]]
  return(legend_grob)
}

external_legend_diag <- get_legend_fixed(legend_plot)


plot_top <- ggplot(
  subset(plotData_diag, method %in% levels(plotData_diag$method)[1:3]  & target %in% levels(plotData_diag$target)[1:2]),
  aes(x = mean_diff_rel, y = target, color = target)
) +
  geom_vline(aes(xintercept = 0), linetype = "dotted",
             color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4, linewidth = 0.7) +
  geom_point(size = 2) +
  geom_text(
    aes(x = upr_bias_rel, label = scales::percent(props_sign, accuracy = 1)),
    hjust = -0.3,                 # Horizontal adjustment: negative moves it to the right
    size = 3.5,
    color = "black",
    na.rm = TRUE                  # Ignores rows with missing values
  ) +
  facet_grid(
    cols = vars(term), 
    rows = vars(model), 
    scales = "free_x",
    switch = "y",
    labeller = labeller(
      term = label_parsed,
      model = as_labeller(model_names)
    )) +
  theme_bw() +
  labs(
    title = "",
    x = "",
    y = " "
  ) +
  scale_y_discrete(
    limits = rev(levels(plotData_diag$target)[1:2]), 
    labels = scales::parse_format()
  ) +
  scale_x_continuous(
    breaks = scales::extended_breaks(n = 4)
  ) +
  scale_color_manual(
    values = col_map,
    breaks = names(col_map), 
    name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for j = "),
    labels = scales::parse_format()
  ) +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.y  = element_blank(),
    legend.position = "none",
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.key = element_blank(),
    axis.text    = element_text(size = 10, angle = 45, hjust = 0.8),
    axis.title   = element_text(size = 14),
    strip.text.x = element_text(size = 14),
    strip.text.y = element_text(size = 14, angle = 360),
    strip.text.y.left = element_text(angle = 0, hjust = 0)
  )

plot_mid <- ggplot(
  subset(plotData_diag, method %in% levels(plotData_diag$method)[4] & target %in% levels(plotData_diag$target)[3:5]),
  aes(x = mean_diff_rel, y = target, color = target)
) +
  geom_vline(aes(xintercept = 0), linetype = "dotted",
             color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4, linewidth = 0.7) +
  geom_point(size = 2) +
  geom_text(
    aes(x = upr_bias_rel, label = scales::percent(props_sign, accuracy = 1)),
    hjust = -0.3,                 # Horizontal adjustment: negative moves it to the right
    size = 3.5,
    color = "black",
    na.rm = TRUE                  # Ignores rows with missing values
  ) +
  facet_grid(
    cols = vars(term), 
    rows = vars(model), 
    scales = "free_x",
    switch = "y",
    labeller = labeller(
      term = label_parsed,
      model = as_labeller(model_names)
    )) +
  theme_bw() +
  labs(
    title = "",
    x = "",
    y = " "
  ) +
  scale_y_discrete(
    limits = rev(levels(plotData_diag$target)[3:5]), 
    labels = scales::parse_format()
  ) +
  scale_x_continuous(
    breaks = scales::extended_breaks(n = 4),
    expand = expansion(mult = c(0.05, 0.35)) 
  ) +
  scale_color_manual(
    values = col_map,
    breaks = names(col_map), 
    name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for j = "),
    labels = scales::parse_format()
  ) +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.y  = element_blank(),
    legend.position = "none",
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.key = element_blank(),
    axis.text    = element_text(size = 10, angle = 45, hjust = 0.8),
    axis.title   = element_text(size = 14),
    strip.text.x = element_blank(),
    strip.text.y = element_text(size = 14, angle = 360),
    strip.text.y.left = element_text(angle = 0, hjust = 0)
  )


plot_bottom <- ggplot(
  subset(plotData_diag, method %in% levels(plotData_diag$method)[5] & target %in% levels(plotData_diag$target)[1:2]),
  aes(x = mean_diff_rel, y = target, color = target)
) +
  geom_vline(aes(xintercept = 0), linetype = "dotted",
             color = "black", linewidth = 0.9) +
  geom_errorbarh(aes(xmin = lwr_bias_rel, xmax = upr_bias_rel),
                 height = 0.4, linewidth = 0.7) +
  geom_point(size = 2) +
  geom_text(
    aes(x = upr_bias_rel, label = scales::percent(props_sign, accuracy = 1)),
    hjust = -0.3,                 # Horizontal adjustment: negative moves it to the right
    size = 3.5,
    color = "black",
    na.rm = TRUE                  # Ignores rows with missing values
  ) +
  facet_grid(
    cols = vars(term), 
    rows = vars(model), 
    scales = "free_x",
    switch = "y",
    labeller = labeller(
      term = label_parsed,
      model = as_labeller(model_names)
    )) +
  theme_bw() +
  labs(
    title = "",
    x = "Relative difference between estimated and input value",
    y = " "
  ) +
  scale_y_discrete(
    limits = rev(levels(plotData_diag$target)[1:2]), 
    labels = scales::parse_format()
  ) +
  scale_x_continuous(
    breaks = scales::extended_breaks(n = 4),
    limits = c(-0.8, 0.45) 
  ) +
  scale_color_manual(
    values = col_map,
    breaks = names(col_map), 
    name = expression("Coefficient "*beta[jh]*" or "*rho[jh]*" for j = "),
    labels = scales::parse_format()
  ) +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.y  = element_blank(),
    legend.position = "none",   
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    axis.text    = element_text(size = 10, angle = 45, hjust = 0.8),
    axis.title   = element_text(size = 14),
    strip.text.x = element_blank(),
    strip.text.y = element_text(size = 14, angle = 360),
    strip.text.y.left = element_text(angle = 0, hjust = 0)
  )


combiPlot_diag_target <- plot_top / plot_spacer() / plot_mid / plot_spacer() / plot_bottom /
  external_legend_diag + plot_layout(heights = c(3,  -0.9, 1, -0.9, 1, 0.5))

pdf("Plots/diag_target.pdf", width = 280/25.4, height = 180/25.4, colormodel = "cmyk") 
print(combiPlot_diag_target)
dev.off()

combiPlot_diag_target
ggsave("Plots/combiPlot_diag_target_sep.png")

#------------------------

# Result tables
plotData <- summary_all_models
plotData$model <- factor(plotData$model, levels = c("Path A", "Path B", "Path C", "Path D", "Path E"))
plotData$method <- factor(plotData$method, levels = c("ind.logit     ", "dep.logit", "probit", "multinom   ", "correlation"))
plotData$target  <- as.character(plotData$target)

plotData$target <- factor(
  plotData$target,
  levels = c("IMID", "FMS", "IMID_only", "FMS_only", "IMID_FMS"),
  labels = c(
    "IMID", 
    "FMS",
    "onlyIMID", 
    "onlyFMS", 
    "'IMID&FMS'"
  )
)
plotData_diag <- plotData[(plotData$model == "Path A" & plotData$method == "ind.logit     ") |
                            (plotData$model == "Path B" & plotData$method == "dep.logit") |
                            (plotData$model == "Path C" & plotData$method == "probit") |
                            (plotData$model == "Path D" & plotData$method == "multinom   ") |
                            (plotData$model == "Path E" & plotData$method == "correlation")
                          ,]


# showing mean coefficient over all datasets and mean difference
res <- dplyr::select(plotData_diag, c(model, method, target, term, mean_est, mean_diff))

res_wide <- tidyr::pivot_wider(res, names_from = term, values_from = c(mean_est, mean_diff))
colnames(res_wide)
res_wide <- res_wide[,c(3,1,2,4,10,5,11,6,12,7,13,8,14,9,15)]
res_wide <- res_wide[order(res_wide$target),]
res_wide[,4:15] <- round(res_wide[,4:15], 2)

