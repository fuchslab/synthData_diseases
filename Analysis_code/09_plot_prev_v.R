# Plot for prevalences and Cramer's V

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

#--------------
summarise_scalar_mat <- function(est_mat, err_mat, conf_level = 0.95, target = NULL) {
  est_mat <- as.matrix(est_mat)
  err_mat <- as.matrix(err_mat)
  stopifnot(all(dim(est_mat) == dim(err_mat)))
  
  alpha <- 1 - conf_level
  lower <- alpha / 2
  upper <- 1 - alpha / 2
  
  mean_est  <- rowMeans(est_mat, na.rm = TRUE)
  mean_diff <- rowMeans(err_mat, na.rm = TRUE)
  MAE <- rowMeans(abs(err_mat), na.rm = TRUE)
  
  lwr_est <- apply(est_mat, 1, quantile, probs = lower, na.rm = TRUE)
  upr_est <- apply(est_mat, 1, quantile, probs = upper, na.rm = TRUE)
  
  lwr_bias <- apply(err_mat, 1, quantile, probs = lower, na.rm = TRUE)
  upr_bias <- apply(err_mat, 1, quantile, probs = upper, na.rm = TRUE)
  
  measure <- rownames(est_mat)  
  # proportion of results with same sign
  if(is.null(target)){
    props_sign <- NA
  } 
  else {
    est_mat2 <- cbind(target, est_mat)
    props_sign <- apply(est_mat2, 1, function(x) mean(sign(x[-1]) == sign(x[1])))
  }
  
  data.frame(
    measure  = if (is.null(measure)) NA_character_ else measure,
    mean_est = mean_est,
    lwr_est  = lwr_est,
    upr_est  = upr_est,
    MAE = MAE,
    mean_diff = mean_diff,
    lwr_bias  = lwr_bias,
    upr_bias  = upr_bias,
    props_sign = props_sign,
    row.names = NULL
  )
}

prev_ass_summaries <- list()
k <- 1

for (model_name in names(models)) {
  
  # Prevalences (Matrix: IMID, FMS, IMID_only, FMS_only, IMID_FMS, Healthy)
  pobj <- models[[model_name]]$prevalences
  
  df_prev <- summarise_scalar_mat(
    est_mat = pobj$all_prevs,  
    err_mat = pobj$all_errors,  
    target = NULL
  )
  df_prev$model <- model_name
  df_prev$type  <- "prevalence"
  prev_ass_summaries[[k]] <- df_prev
  k <- k + 1
  
  # Association (Vektor: eine Größe über nSim Simulationen) 
  aobj <- models[[model_name]]$association
  
  est_mat <- t(as.matrix(aobj$all_ass))      
  err_mat <- t(as.matrix(aobj$all_errors))   

  rownames(est_mat) <- "association"       
  rownames(err_mat) <- "association"
  
  df_ass <- summarise_scalar_mat(
    est_mat = est_mat,
    err_mat = err_mat,
    target = my_targets$tar.v
  )
  df_ass$model <- model_name
  df_ass$type  <- "association"
  prev_ass_summaries[[k]] <- df_ass
  k <- k + 1
}

summary_prev_association <- do.call(rbind, prev_ass_summaries)

#-------------------------------------------------------------------

summary_prev_association <- summary_prev_association[summary_prev_association$measure != "Healthy",]

summary_prev_association$model <- factor(summary_prev_association$model, levels = c("Path A", "Path B", "Path C", "Path D", "Path E"))
summary_prev_association$measure[summary_prev_association$measure == "association"] <- "Cramer's V"

plotData <- summary_prev_association
plotData$measure  <- factor(
  plotData$measure,
  levels = c("IMID", "FMS", "IMID_only", "FMS_only", "IMID_FMS", "Cramer's V"),
  labels = c(
    "p[IMID] ~(0.52)", 
    "p[FMS] ~(0.21)", 
    "p[onlyIMID] ~(0.49)", 
    "p[onlyFMS] ~(0.19)", 
    "p['IMID&FMS'] ~(0.03)",
    "V['IMID, FMS'] ~(0.42)"
  )
)



plotData$model <- factor(plotData$model, levels = c("Path E", "Path D", "Path C", "Path B", "Path A"))

combiPlot_prevV2 <- ggplot(plotData, aes(x = mean_diff, y = model)) +
  
  geom_vline(aes(xintercept = 0), linetype = "dotted", color = "black", linewidth = 0.9) +
  
  geom_errorbarh(aes(xmin = lwr_bias, xmax = upr_bias), 
                 height = 0.4, 
                 linewidth = 0.7) +
  geom_point(size = 2) +
  
    facet_grid(cols = vars(measure), scales = "free_x", labeller = label_parsed) + 
  theme_bw() +
  labs(
    title = "",
    x = "Difference between estimated and target value",
    y = " "
  ) +
  scale_x_continuous(
    breaks = scales::extended_breaks(n = 4)
  ) +
  theme(legend.position = "bottom", 
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.text.x = element_text(size = 12, angle = 45, hjust = 0.8),
        axis.title = element_text(size = 14),
        strip.text.x = element_text(size = 14),
        strip.text.y = element_text(size = 14, angle = 360))
combiPlot_prevV2


pdf("Plots/prevV.pdf", width = 280/25.4, height = 70/25.4, colormodel = "cmyk") 
print(combiPlot_prevV2)
dev.off()

combiPlot_prevV2
ggsave("Plots/combiPlot_prevV2.png")

#-----------------------------------------
# Table results
# showing mean coefficient over all datasets and mean difference
res <- dplyr::select(plotData, c(model, measure, mean_est, mean_diff))

res_wide <- tidyr::pivot_wider(res, names_from = measure, values_from = c(mean_est, mean_diff))
colnames(res_wide)
res_wide <- res_wide[,c(1,2,8,3,9,4,10,5,11,6,12,7,13)]
res_wide[,2:13] <- round(res_wide[,2:13], 2)
