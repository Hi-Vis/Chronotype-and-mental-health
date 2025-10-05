####################################################################
## Visontay et al: chronotype and mental health - primary analyses ##
####################################################################


# Load required packages
library(dplyr)
library(tidyr)
library(WeightIt)
library(survey)
library(cobalt)
library(SuperLearner)
library(moments)
library(ggplot2)
library(cobalt)

# Function to clean column names (remove underscores, dots, special characters)
clean_column_names <- function(names) {
  names <- gsub("[_\\.\\-]", ".", names) # Replace underscores, dots, hyphens with dots
  names <- make.names(names, unique = TRUE) # Ensure valid R names
  names
}

#Note that data.4 is a file containing all variables of interest from ABCD, including manipulated covariates as described in supplemental materials#
# Preprocess: Remove eventname = NA and standardize id_cols to baseline values
data.4 <- data.3 %>%
  filter(!is.na(eventname)) %>%
  group_by(src_subject_id) %>%
  mutate(
    across(c(age, imgincl_t1w_include),
           ~ if_else(eventname == "baseline_year_1_arm_1", 
                     .[eventname == "baseline_year_1_arm_1"][1], 
                     .[eventname == "baseline_year_1_arm_1"][1], 
                     NA_real_)),
    across(c(p_edu, sex),
           ~ if_else(eventname == "baseline_year_1_arm_1", 
                     .[eventname == "baseline_year_1_arm_1"][1], 
                     .[eventname == "baseline_year_1_arm_1"][1], 
                     NA_character_))
  ) %>%
  ungroup()

# Step 1: Reshape data to wide format
#must update to include site id
data_wide <- data.4 %>%
  pivot_wider(
    id_cols = c(src_subject_id, age, p_edu, sex, imgincl_t1w_include, site_id_l),
    names_from = eventname,
    values_from = c(MSFC_RV2, daily_screen, BMI_w, pds, ple_y_ss_total_number, 
                    sds_binary, mctq_sdweek_calc, cbcl_scr_syn_external_t, 
                    cbcl_scr_syn_internal_t, cbcl_scr_syn_external_r, 
                    cbcl_scr_syn_internal_r, pps_y_ss_severity_score, 
                    cbcl_scr_syn_totprob_t),
    names_sep = "_"
  ) %>%
  group_by(src_subject_id) %>%
  summarise(
    age = first(age),
    p_edu = first(p_edu),
    sex = first(sex),
    site_id_l=first(site_id_l),
    imgincl_t1w_include = first(imgincl_t1w_include),
    across(starts_with("MSFC_RV2_"), first),
    across(starts_with("daily_screen_"), first),
    across(starts_with("BMI_w_"), first),
    across(starts_with("pds_"), first),
    across(starts_with("ple_y_ss_total_number_"), first),
    across(starts_with("sds_binary_"), first),
    across(starts_with("mctq_sdweek_calc_"), first),
    across(starts_with("cbcl_scr_syn_external_t_"), first),
    across(starts_with("cbcl_scr_syn_internal_t_"), first),
    across(starts_with("cbcl_scr_syn_external_r_"), first),
    across(starts_with("cbcl_scr_syn_internal_r_"), first),
    across(starts_with("pps_y_ss_severity_score_"), first),
    across(starts_with("cbcl_scr_syn_totprob_t_"), first),
    .groups = "drop"
  )

# Clean column names
colnames(data_wide) <- clean_column_names(colnames(data_wide))

# Diagnostic: Print column names after cleaning
cat("\nColumns in data_wide after cleaning names:\n")
print(colnames(data_wide))

# Rename columns (corrected exposure time points, using dots)
data_wide <- data_wide %>%
  rename(
    p.edu = p.edu,
    daily.screen.t0 = daily.screen.baseline.year.1.arm.1,
    daily.screen.t1 = daily.screen.2.year.follow.up.y.arm.1,
    BMI.w.t0 = BMI.w.baseline.year.1.arm.1,
    BMI.w.t1 = BMI.w.2.year.follow.up.y.arm.1,
    pds.t0 = pds.baseline.year.1.arm.1,
    pds.t1 = pds.2.year.follow.up.y.arm.1,
    ple.y.ss.total.number.t1 = ple.y.ss.total.number.2.year.follow.up.y.arm.1,
    sds.binary.t1 = sds.binary.2.year.follow.up.y.arm.1,
    mctq.sdweek.calc.t1 = mctq.sdweek.calc.2.year.follow.up.y.arm.1,
    cbcl.scr.syn.external.t.t0 = cbcl.scr.syn.external.t.baseline.year.1.arm.1,
    cbcl.scr.syn.external.t.t1 = cbcl.scr.syn.external.t.2.year.follow.up.y.arm.1,
    cbcl.scr.syn.external.t.t2 = cbcl.scr.syn.external.t.3.year.follow.up.y.arm.1,
    cbcl.scr.syn.external.t = cbcl.scr.syn.external.t.4.year.follow.up.y.arm.1,
    cbcl.scr.syn.internal.t.t0 = cbcl.scr.syn.internal.t.baseline.year.1.arm.1,
    cbcl.scr.syn.internal.t.t1 = cbcl.scr.syn.internal.t.2.year.follow.up.y.arm.1,
    cbcl.scr.syn.internal.t.t2 = cbcl.scr.syn.internal.t.3.year.follow.up.y.arm.1,
    cbcl.scr.syn.internal.t = cbcl.scr.syn.internal.t.4.year.follow.up.y.arm.1,
    cbcl.scr.syn.external.r.t0 = cbcl.scr.syn.external.r.baseline.year.1.arm.1,
    cbcl.scr.syn.external.r.t1 = cbcl.scr.syn.external.r.2.year.follow.up.y.arm.1,
    cbcl.scr.syn.external.r.t2 = cbcl.scr.syn.external.r.3.year.follow.up.y.arm.1,
    cbcl.scr.syn.external.r = cbcl.scr.syn.external.r.4.year.follow.up.y.arm.1,
    cbcl.scr.syn.internal.r.t0 = cbcl.scr.syn.internal.r.baseline.year.1.arm.1,
    cbcl.scr.syn.internal.r.t1 = cbcl.scr.syn.internal.r.2.year.follow.up.y.arm.1,
    cbcl.scr.syn.internal.r.t2 = cbcl.scr.syn.internal.r.3.year.follow.up.y.arm.1,
    cbcl.scr.syn.internal.r = cbcl.scr.syn.internal.r.4.year.follow.up.y.arm.1,
    pps.y.ss.severity.score.t0 = pps.y.ss.severity.score.baseline.year.1.arm.1,
    pps.y.ss.severity.score.t1 = pps.y.ss.severity.score.2.year.follow.up.y.arm.1,
    pps.y.ss.severity.score.t2 = pps.y.ss.severity.score.3.year.follow.up.y.arm.1,
    pps.y.ss.severity.score = pps.y.ss.severity.score.4.year.follow.up.y.arm.1,
    cbcl.scr.syn.totprob.t.t0 = cbcl.scr.syn.totprob.t.baseline.year.1.arm.1,
    cbcl.scr.syn.totprob.t.t1 = cbcl.scr.syn.totprob.t.2.year.follow.up.y.arm.1,
    cbcl.scr.syn.totprob.t.t2 = cbcl.scr.syn.totprob.t.3.year.follow.up.y.arm.1,
    cbcl.scr.syn.totprob.t = cbcl.scr.syn.totprob.t.4.year.follow.up.y.arm.1,
    MSFC.RV2.t1 = MSFC.RV2.2.year.follow.up.y.arm.1,
    MSFC.RV2.t2 = MSFC.RV2.3.year.follow.up.y.arm.1,
    imgincl.t1w.include = imgincl.t1w.include
  )

# Diagnostic: Verify column existence in data_wide
cat("\nColumns in data_wide after renaming:\n")
print(colnames(data_wide))

#now need to rename the chronotype variable so it looks right in plots etc
data_wide <- data_wide %>%
  rename_with(~ gsub("^MSFC\\.RV2", "Chronotype", .), starts_with("MSFC.RV2"))

# Diagnostic: Missingness before Step 2 filtering
#drop t1w include vars given no longer including MRI vars
cat("\nRows in data_wide before filtering:", nrow(data_wide), "\n")
cat("\nPercentage missing (NA) for Step 2 filter variables:\n")
filter_vars <- c("age", "p.edu", "sex", "site.id.l", "Chronotype.t1", #"imgincl.t1w.include",
                 "daily.screen.t0", "BMI.w.t0", "pds.t0",
                 "cbcl.scr.syn.external.t.t0", "cbcl.scr.syn.internal.t.t0", 
                 "pps.y.ss.severity.score.t0")
missingness <- colSums(is.na(data_wide[, filter_vars, drop = FALSE])) / nrow(data_wide) * 100
names(missingness) <- paste0(filter_vars, "_pct_missing")
print(round(missingness, 2))

#convert side id to factor
data_wide<-data_wide %>% mutate(site.id.l=as.factor(site.id.l))

# Diagnostic: Distribution of imgincl.t1w.include
cat("\nDistribution of imgincl.t1w.include:\n")
imgincl_dist <- data_wide %>%
  summarise(
    pct_equals_1 = mean(imgincl.t1w.include == 1, na.rm = TRUE) * 100,
    pct_equals_0 = mean(imgincl.t1w.include == 0, na.rm = TRUE) * 100,
    pct_missing = mean(is.na(imgincl.t1w.include)) * 100
  )
print(round(imgincl_dist, 2))

# Step 2: Filter to complete cases on key variables and imgincl.t1w.include == 1
data_wide <- data_wide %>%
  filter(complete.cases(age, p.edu, sex, Chronotype.t1,
                        daily.screen.t0, BMI.w.t0, pds.t0,
                        cbcl.scr.syn.external.t.t0, cbcl.scr.syn.internal.t.t0, 
                        pps.y.ss.severity.score.t0)#,
         #imgincl.t1w.include == 1
         )

# Diagnostic: Post-filter
cat("\nRows in data_wide after filtering:", nrow(data_wide), "\n")
cat("\nColumns in data_wide after filtering:\n")
print(colnames(data_wide))
cat("\nMissingness after filtering (proportion NA):\n")
post_filter_vars <- c("Chronotype.t1", "Chronotype.t2", 
                      "daily.screen.t0", "daily.screen.t1", 
                      "BMI.w.t0", "BMI.w.t1", 
                      "pds.t0", "pds.t1", 
                      "ple.y.ss.total.number.t1",
                      "sds.binary.t1", "mctq.sdweek.calc.t1",
                      "cbcl.scr.syn.external.t.t0", "cbcl.scr.syn.external.t.t1", 
                      "cbcl.scr.syn.external.t.t2", "cbcl.scr.syn.external.t",
                      "cbcl.scr.syn.internal.t.t0", "cbcl.scr.syn.internal.t.t1", 
                      "cbcl.scr.syn.internal.t.t2", "cbcl.scr.syn.internal.t",
                      "pps.y.ss.severity.score.t0", "pps.y.ss.severity.score.t1", 
                      "pps.y.ss.severity.score.t2", "pps.y.ss.severity.score"
                      )
missingness_post <- colSums(is.na(data_wide[, post_filter_vars, drop = FALSE])) / nrow(data_wide) * 100
names(missingness_post) <- paste0(post_filter_vars, "_pct_missing")
print(round(missingness_post, 2))

# Check skewness of outcomes
cat("\nSkewness of outcome variables:\n")
outcomes <- c("cbcl.scr.syn.external.t", "cbcl.scr.syn.internal.t", 
              "pps.y.ss.severity.score")
skewness_outcomes <- sapply(data_wide[, outcomes, drop = FALSE], skewness, na.rm = TRUE)
names(skewness_outcomes) <- paste0(outcomes, "_skewness")
print(round(skewness_outcomes, 3))

significant_skew <- skewness_outcomes[abs(skewness_outcomes) > 1]
cat("\nOutcomes with significant skewness (|skewness| > 1):\n")
if (length(significant_skew) > 0) {
  print(round(significant_skew, 3))
} else {
  cat("No outcomes with |skewness| > 1\n")
}

# Plot histograms for outcomes
cat("\nPlotting histograms for outcome variables...\n")
for (outcome in outcomes) {
  p <- ggplot(data_wide, aes_string(x = outcome)) +
    geom_histogram(aes(y = ..density..), bins = 30, fill = "blue", alpha = 0.5) +
    geom_density(color = "red", size = 1) +
    labs(x = paste(outcome, "(Score)"), y = "Density",
         title = paste("Histogram of", outcome)) +
    theme_minimal()
  print(p)
}

# Apply log-transformation to outcomes if skewed
data_wide <- data_wide %>%
  mutate(
    cbcl.scr.syn.external.t_log = if (abs(skewness(data_wide$cbcl.scr.syn.external.t, na.rm = TRUE)) > 1) {
      ifelse(cbcl.scr.syn.external.t >= 0, log(cbcl.scr.syn.external.t + 1), 0)
    } else {
      cbcl.scr.syn.external.t
    },
    cbcl.scr.syn.internal.t_log = if (abs(skewness(data_wide$cbcl.scr.syn.internal.t, na.rm = TRUE)) > 1) {
      ifelse(cbcl.scr.syn.internal.t >= 0, log(cbcl.scr.syn.internal.t + 1), 0)
    } else {
      cbcl.scr.syn.internal.t
    },
    pps.y.ss.severity.score_log = if (abs(skewness(data_wide$pps.y.ss.severity.score, na.rm = TRUE)) > 1) {
      ifelse(pps.y.ss.severity.score >= 0, log(pps.y.ss.severity.score + 1), 0)
    } else {
      pps.y.ss.severity.score
    }
    
  )

# Check skewness of outcomes at earlier waves (ie when covariates)


cat("\nSkewness of CBCL covariates:\n")
cbcl_covariates <- c("pps.y.ss.severity.score.t0", "pps.y.ss.severity.score.t1") #this is the only problematic one
skewness_cbcl <- sapply(data_wide[, cbcl_covariates, drop = FALSE], skewness, na.rm = TRUE)
names(skewness_cbcl) <- paste0(cbcl_covariates, "_skewness")
print(round(skewness_cbcl, 3))
cat("\nSkewness of CBCL covariates:\n")
cbcl_covariates <- c("cbcl.scr.syn.external.t.t0", "cbcl.scr.syn.external.t.t1")
skewness_cbcl <- sapply(data_wide[, cbcl_covariates, drop = FALSE], skewness, na.rm = TRUE)
names(skewness_cbcl) <- paste0(cbcl_covariates, "_skewness")
print(round(skewness_cbcl, 3))
cat("\nSkewness of CBCL covariates:\n")
cbcl_covariates <- c("cbcl.scr.syn.internal.t.t0", "cbcl.scr.syn.internal.t.t1")
skewness_cbcl <- sapply(data_wide[, cbcl_covariates, drop = FALSE], skewness, na.rm = TRUE)
names(skewness_cbcl) <- paste0(cbcl_covariates, "_skewness")
print(round(skewness_cbcl, 3))

# Apply log-transformation to skewed covariates (note that the cbcl vars aren't actually skewed at any waves, do don't need log versions of them)
#believe I established that daily screen BMI and other non-outcome covariates were skewed with code no longer in this script
data_wide <- data_wide %>%
  mutate(
    daily.screen.t0_log = ifelse(daily.screen.t0 >= 0, log(daily.screen.t0 + 1), 0),
    BMI.w.t0_log = ifelse(BMI.w.t0 >= 0, log(BMI.w.t0 + 1), 0),
    pps.y.ss.severity.score.t0_log = ifelse(pps.y.ss.severity.score.t0 >= 0, log(pps.y.ss.severity.score.t0 + 1), 0),
    daily.screen.t1_log = ifelse(daily.screen.t1 >= 0, log(daily.screen.t1 + 1), 0),
    BMI.w.t1_log = ifelse(BMI.w.t1 >= 0, log(BMI.w.t1 + 1), 0),
    mctq.sdweek.calc.t1_log = ifelse(mctq.sdweek.calc.t1 >= 0, log(mctq.sdweek.calc.t1 + 1), 0),
    pps.y.ss.severity.score.t1_log = ifelse(pps.y.ss.severity.score.t1 >= 0, log(pps.y.ss.severity.score.t1 + 1), 0),
    cbcl.scr.syn.external.t.t0_log = ifelse(cbcl.scr.syn.external.t.t0 >= 0, log(cbcl.scr.syn.external.t.t0 + 1), 0),
    cbcl.scr.syn.internal.t.t0_log = ifelse(cbcl.scr.syn.internal.t.t0 >= 0, log(cbcl.scr.syn.internal.t.t0 + 1), 0),
    cbcl.scr.syn.external.t.t1_log = ifelse(cbcl.scr.syn.external.t.t1 >= 0, log(cbcl.scr.syn.external.t.t1 + 1), 0),
    cbcl.scr.syn.internal.t.t1_log = ifelse(cbcl.scr.syn.internal.t.t1 >= 0, log(cbcl.scr.syn.internal.t.t1 + 1), 0)
  )

# Step 3: MSM with two sets of censoring weights
# Choose chunk below for the outcome of interest

outcome <- "cbcl.scr.syn.internal.t"
outcome.model <- if (abs(skewness(data_wide$cbcl.scr.syn.internal.t, na.rm = TRUE)) > 1) {
  "cbcl.scr.syn.internal.t_log"
} else {
  "cbcl.scr.syn.internal.t"
}

outcome <- "cbcl.scr.syn.external.t"
outcome.model <- if (abs(skewness(data_wide$cbcl.scr.syn.external.t, na.rm = TRUE)) > 1) {
  "cbcl.scr.syn.external.t_log"
} else {
  "cbcl.scr.syn.external.t"
}

outcome <- "pps.y.ss.severity.score"
outcome.model <- if (abs(skewness(data_wide$pps.y.ss.severity.score, na.rm = TRUE)) > 1) {
  "pps.y.ss.severity.score_log"
} else {
  "pps.y.ss.severity.score"
}


set.seed(123)
# Define censoring indicators 
data_wide <- data_wide %>%
  mutate(
    censoredt2 = is.na(Chronotype.t2) | is.na(daily.screen.t1_log) | is.na(BMI.w.t1_log) | 
      is.na(pds.t1) | is.na(ple.y.ss.total.number.t1) | 
      is.na(sds.binary.t1) | is.na(mctq.sdweek.calc.t1_log) | 
      is.na(cbcl.scr.syn.external.t.t1) | is.na(cbcl.scr.syn.internal.t.t1) | 
      is.na(pps.y.ss.severity.score.t1_log) ,
    censoredt3 = ifelse(!censoredt2, is.na(.data[[outcome.model]]), FALSE)
  )
sum(is.na(data_wide$pps.y.ss.severity.score.t1_log))


# Diagnostic: Missingness in formula covariates for w_cens_t2
cat("\nMissingness in covariates for w_cens_t2 (", outcome, "):\n")
w_cens_t2_vars <- c("age", "p.edu", "sex", "site.id.l", "daily.screen.t0_log", "BMI.w.t0_log", "pds.t0", 
                    "Chronotype.t1", "cbcl.scr.syn.totprob.t.t0")
missingness_t2 <- colSums(is.na(data_wide[, w_cens_t2_vars, drop = FALSE])) / nrow(data_wide) * 100
names(missingness_t2) <- paste0(w_cens_t2_vars, "_pct_missing")
print(round(missingness_t2, 2))

# IPCW for t2 censoring
w_cens_t2_formula <- as.formula("censoredt2 ~ age + p.edu + sex + daily.screen.t0_log + BMI.w.t0_log + pds.t0 + Chronotype.t1 + 
                                cbcl.scr.syn.external.t.t0 + cbcl.scr.syn.internal.t.t0 + pps.y.ss.severity.score.t0_log + site.id.l")
w_cens_t2 <- weightit(w_cens_t2_formula,
                      data = data_wide,
                      method = "super",
                      SL.library = c("SL.xgboost", "SL.glm"),
                      estimand = "ATE",
                      stabilize = TRUE,
                      criterion = "s.mean",
                      na.action = "na.omit",
                      trim = 0.95)
data_wide$wcenst2 <- w_cens_t2$weights

# Balance plot for w_cens_t2
#updating 28.05 so that we get a balance table for all variables (including interactions and polynomials), 
cat("\nBalance Assessment for w_cens_t2 (Variables with Unadjusted |Diff| > 0.1, Sorted by |Adj Diff|):\n")
bal_cens_t2 <- bal.tab(w_cens_t2, stats = c("mean.diffs", "ks"), un = TRUE, int = TRUE, poly = 2)
bal_data_cens_t2 <- bal_cens_t2$Balance
bal_data_cens_t2$Variable <- rownames(bal_data_cens_t2)
threshold <- 0.1

#save bal_data_cens_t2 so have all the variables
write.csv(bal_data_cens_t2, paste0("NOFAMbalance_table_cens_t2_", outcome, ".csv"), row.names = FALSE)

filtered_bal_data_cens_t2 <- bal_data_cens_t2 %>%
  filter(!is.na(Diff.Un) & abs(Diff.Un) > threshold) %>%
  mutate(Abs.Diff.Adj = abs(Diff.Adj)) %>%
  mutate(
    Variable = factor(Variable, levels = rev(Variable[order(Abs.Diff.Adj)]))) # Sort for plot
# Prepare data for plotting
plot_data_cens_t2 <- filtered_bal_data_cens_t2 %>%
  select(Variable, Diff.Un, Diff.Adj) %>%
  tidyr::pivot_longer(cols = c(Diff.Un, Diff.Adj), 
                      names_to = "Type", 
                      values_to = "Value")

# Create custom plot
p_cens_t2 <- ggplot(plot_data_cens_t2, aes(x = Value, y = Variable, shape = Type)) +
  geom_point(size = 3, aes(fill = Type)) +
  scale_shape_manual(values = c(Diff.Un = 21, Diff.Adj = 24)) + # Filled circle, open triangle
  scale_fill_manual(values = c(Diff.Un = "black", Diff.Adj = "white")) +
  geom_vline(xintercept = 0, linetype = "solid") +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed") +
  labs(title = paste("Balance for censoredt2 (", outcome, ", Unadjusted |Diff| > 0.1, Sorted by |Adj Diff|)"),
       x = "Standardized Mean Difference", y = "") +
  theme_minimal() +
  theme(legend.title = element_blank(),
        axis.text.y = element_text(size = 6),
        plot.title = element_text(hjust = 0.5))
print(p_cens_t2)

ggsave(paste0("NOFAMlove_plot_cens_t2_filtered_", outcome, ".png"), 
       p_cens_t2, width = 8, height = 5)

#KS plots
threshold <- 0.05
filtered_bal_data_cens_t2_ks <- bal_data_cens_t2 %>%
  filter(!is.na(KS.Un) & abs(KS.Un) > threshold) %>%
  mutate(Abs.KS.Adj = abs(KS.Adj),
         Variable = factor(Variable, levels = rev(Variable[order(Abs.KS.Adj)])))

  plot_data_cens_t2_ks <- filtered_bal_data_cens_t2_ks %>%
    select(Variable, KS.Un, KS.Adj) %>%
    pivot_longer(cols = c(KS.Un, KS.Adj), names_to = "Type", values_to = "Value")
  
  p_cens_t2_ks <- ggplot(plot_data_cens_t2_ks, aes(x = Value, y = Variable, shape = Type)) +
    geom_point(size = 3, aes(fill = Type)) +
    scale_shape_manual(values = c(KS.Un = 21, KS.Adj = 24)) +
    scale_fill_manual(values = c(KS.Un = "black", KS.Adj = "white")) +
    geom_vline(xintercept = 0, linetype = "solid") +
    geom_vline(xintercept = c(-0.05, 0.05), linetype = "dashed") +
    labs(title = paste("KS Balance for censoredt2 (", outcome, ", Unadjusted |KS| > 0.1, Sorted by |Adj KS|)"),
         x = "Kolmogorov-Smirnov Statistic", y = "") +
    theme_minimal() +
    theme(legend.title = element_blank(),
          axis.text.y = element_text(size = 6),
          plot.title = element_text(hjust = 0.5))
  print(p_cens_t2_ks)
  ggsave(paste0("NOFAMks_plot_cens_t2_filtered_", outcome, ".png"), 
         p_cens_t2_ks, width = 8, height = 5)


# Diagnostic: Check w_cens_t2 weights
cat("\nSummary of w_cens_t2 weights:\n")
print(summary(w_cens_t2$weights))
cat("Rows in data_wide:", nrow(data_wide), "\n")
cat("Length of weights:", length(w_cens_t2$weights), "\n")
cat("Missing weights:", sum(is.na(w_cens_t2$weights)), "\n")

# Subset to uncensored at t2 for w_cens_t3
data_uncensored_t2 <- data_wide %>% filter(!censoredt2)

# Diagnostic: Missingness for w_cens_t3 covariates
cat("\nMissingness for w_cens_t3 covariates:\n")
w_cens_t3_vars <- c("age", "p.edu", "sex", "site.id.l","daily.screen.t0_log", "BMI.w.t0_log", "pds.t0", 
                    "cbcl.scr.syn.external.t.t0", "cbcl.scr.syn.internal.t.t0", 
                    "pps.y.ss.severity.score.t0_log", 
                    "Chronotype.t1", "daily.screen.t1_log", "BMI.w.t1_log", "pds.t1", 
                    "ple.y.ss.total.number.t1", "sds.binary.t1", "mctq.sdweek.calc.t1_log",
                    "Chronotype.t2", "cbcl.scr.syn.external.t.t1", "cbcl.scr.syn.internal.t.t1", 
                    "pps.y.ss.severity.score.t1_log"
                    )
missingness_t3 <- colSums(is.na(data_uncensored_t2[, w_cens_t3_vars, drop = FALSE])) / nrow(data_uncensored_t2) * 100
names(missingness_t3) <- paste0(w_cens_t3_vars, "_pct_missing")
print(round(missingness_t3, 2))

# Rows with any missing covariates for w_cens_t3
rows_with_missing_t3 <- sum(rowSums(is.na(data_uncensored_t2[, w_cens_t3_vars, drop = FALSE])) > 0)
cat("\nRows with at least one missing covariate for w_cens_t3:", 
    rows_with_missing_t3, "(", round(rows_with_missing_t3 / nrow(data_uncensored_t2) * 100, 2), "%)\n")

#looking into PS distribution itself
summary(w_cens_t2$weights) #check for extreme weights
summary(w_cens_t3$weights) #check for extreme weights

#weighte
# NEW: bal.plot for weighted propensity score overlap
p_ps_bal <- bal.plot(w_cens_t2, var.name = "prop.score", which = "both", type = "density", mirror = FALSE) +
  labs(title = paste("Propensity Score Overlap for w_cens_t2 (", outcome, ")"),
       x = "Propensity Score (P(censoredt2 = 0 | covariates))",
       y = "Density") +
  theme_minimal()
print(p_ps_bal)

ggsave(paste0("NOFAMbal_plot_ps_w_cens_t2_", outcome, ".png"), 
       p_ps_bal, width = 8, height = 5)


# Pre-filter for w_cens_t3
data_uncensored_t2 <- data_uncensored_t2 %>%
  filter(complete.cases(censoredt3, pick(all_of(w_cens_t3_vars))))

# IPCW for t3 censoring
threshold <- 0.1
w_cens_t3_formula <- as.formula("censoredt3 ~ age + p.edu + sex + daily.screen.t0_log + BMI.w.t0_log + pds.t0 + 
                                cbcl.scr.syn.external.t.t0 + cbcl.scr.syn.internal.t.t0 + 
                                pps.y.ss.severity.score.t0_log + 
                                Chronotype.t1 + daily.screen.t1_log + BMI.w.t1_log + pds.t1 + 
                                ple.y.ss.total.number.t1 + sds.binary.t1 + mctq.sdweek.calc.t1_log +
                                Chronotype.t2 + cbcl.scr.syn.external.t.t1 + cbcl.scr.syn.internal.t.t1 + 
                                pps.y.ss.severity.score.t1_log + site.id.l")
w_cens_t3 <- weightit(w_cens_t3_formula,
                      data = data_uncensored_t2,
                      method = "super",
                      SL.library = c("SL.xgboost", "SL.glm"),
                      estimand = "ATE",
                      stabilize = TRUE,
                      criterion = "s.mean",
                      na.action = "na.omit",
                      trim = 0.95)
data_wide$wcenst3 <- NA
data_wide$wcenst3[data_wide$src.subject.id %in% data_uncensored_t2$src.subject.id] <- w_cens_t3$weights

# Balance plot for w_cens_t3
cat("\nBalance Assessment for w_cens_t3 (Variables with Unadjusted |Diff| > 0.1, Sorted by |Adj Diff|, ", outcome, "):\n")
bal_cens_t3 <- bal.tab(w_cens_t3, stats = c("mean.diffs", "ks"), un = TRUE, int = TRUE, poly = 2)
bal_data_cens_t3 <- bal_cens_t3$Balance
bal_data_cens_t3$Variable <- rownames(bal_data_cens_t3)

# Save unfiltered balance table
threshold <- 0.1
write.csv(bal_data_cens_t3, paste0("NOFAMbalance_table_cens_t3_", outcome, ".csv"), row.names = FALSE)

filtered_bal_data_cens_t3 <- bal_data_cens_t3 %>%
  filter(!is.na(Diff.Un) & abs(Diff.Un) > threshold) %>%
  mutate(Abs.Diff.Adj = abs(Diff.Adj)) %>%
  mutate(
         Variable = factor(Variable, levels = rev(Variable[order(Abs.Diff.Adj)])))

  plot_data_cens_t3 <- filtered_bal_data_cens_t3 %>%
    select(Variable, Diff.Un , Diff.Adj ) %>%
    pivot_longer(cols = c(Diff.Un, Diff.Adj), 
                 names_to = "Type", 
                 values_to = "Value")
  
  # Split into two groups
  # Create wide data and sort by |Adj Diff|
  wide_data <- plot_data_cens_t3 %>%
    pivot_wider(names_from = Type, values_from = Value) %>%
    arrange(desc(abs(Diff.Adj)))

  n_covs <- nrow(wide_data)
  num_parts <- 2
  covs_per_plot <- ceiling(n_covs / num_parts)
  wide_data <- wide_data %>%
    mutate(group = rep(1:num_parts, each = covs_per_plot)[1:n_covs])
  # Create plots in loop
  for (i in 1:num_parts) {
    plot_data_i <- wide_data %>%
      filter(group == i) %>%
      mutate(Variable = factor(Variable, levels = rev(Variable))) %>%
      pivot_longer(cols = c(Diff.Un, Diff.Adj), 
                   names_to = "Type", 
                   values_to = "Value")
    
    if (nrow(plot_data_i) > 0) {
      p_cens_t3_part_i <- ggplot(plot_data_i, aes(x = Value, y = Variable, shape = Type)) +
        geom_point(size = 3, aes(fill = Type)) +
        scale_shape_manual(values = c(Diff.Un = 21, Diff.Adj = 24)) +
        scale_fill_manual(values = c(Diff.Un = "black", Diff.Adj = "white")) +
        geom_vline(xintercept = 0, linetype = "solid") +
        geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed") +
        labs(title = paste("Balance for censoredt3 (", outcome, ", Unadjusted |Diff| > 0.1, Sorted by |Adj Diff|) - Part", i),
             x = "Standardized Mean Difference", y = "") +
        theme_minimal() +
        theme(legend.title = element_blank(),
              axis.text.y = element_text(size = 6),
              plot.title = element_text(hjust = 0.5))
      
      print(p_cens_t3_part_i)
      ggsave(paste0("NOFAMlove_plot_cens_t3_filtered_", outcome, "_part", i, ".png"), 
             p_cens_t3_part_i, width = 8, height = 5)
    }
  }
  
  #KS plots
  threshold <- 0.05
  filtered_bal_data_cens_t3_ks <- bal_data_cens_t3 %>%
    filter(!is.na(KS.Un) & abs(KS.Un) > threshold) %>%
    mutate(Abs.KS.Adj = abs(KS.Adj),
           Variable = factor(Variable, levels = rev(Variable[order(Abs.KS.Adj)])))
  
  plot_data_cens_t3_ks <- filtered_bal_data_cens_t3_ks %>%
    select(Variable, KS.Un, KS.Adj) %>%
    pivot_longer(cols = c(KS.Un, KS.Adj), names_to = "Type", values_to = "Value")
  
  p_cens_t3_ks <- ggplot(plot_data_cens_t3_ks, aes(x = Value, y = Variable, shape = Type)) +
    geom_point(size = 3, aes(fill = Type)) +
    scale_shape_manual(values = c(KS.Un = 21, KS.Adj = 24)) +
    scale_fill_manual(values = c(KS.Un = "black", KS.Adj = "white")) +
    geom_vline(xintercept = 0, linetype = "solid") +
    geom_vline(xintercept = c(-0.05, 0.05), linetype = "dashed") +
    labs(title = paste("KS Balance for censoredt2 (", outcome, ", Unadjusted |KS| > 0.1, Sorted by |Adj KS|)"),
         x = "Kolmogorov-Smirnov Statistic", y = "") +
    theme_minimal() +
    theme(legend.title = element_blank(),
          axis.text.y = element_text(size = 6),
          plot.title = element_text(hjust = 0.5))
  print(p_cens_t3_ks)
  ggsave(paste0("NOFAMks_plot_cens_t3_filtered_", outcome, ".png"), 
         p_cens_t2_ks, width = 8, height = 5)
  
  
  
  p_ps_bal <- bal.plot(w_cens_t3, var.name = "prop.score", which = "both", type = "density", mirror = FALSE) +
    labs(title = paste("Propensity Score Overlap for w_cens_t3 (", outcome, ")"),
         x = "Propensity Score (P(censoredt2 = 0 | covariates))",
         y = "Density") +
    theme_minimal()
  print(p_ps_bal)
  ggsave(paste0("NOFAMbal_plot_ps_w_cens_t3_", outcome, ".png"), 
         p_ps_bal, width = 8, height = 5)
  

# Subset to uncensored at both t2 and t3
data_msm <- data_wide %>% filter(!censoredt2 & !censoredt3)

# Diagnostic 8: Uncensored data
cat("\nRows in data_msm:", nrow(data_msm), "\n")
cat("Unique MSFCRV2t1 values:", length(unique(data_msm$Chronotype.t1[!is.na(data_msm$Chronotype.t1)])), "\n")
cat("Unique MSFCRV2t2 values:", length(unique(data_msm$Chronotype.t2[!is.na(data_msm$Chronotype.t2)])), "\n")

# Diagnostic 9: Missingness for w1 covariates and outcome
cat("\nMissingness in covariates and outcome for w1 (exposure MSFCRV2t1):\n")
w1_vars <- c("age", "p.edu", "sex", "site.id.l", "daily.screen.t0_log", "BMI.w.t0_log", "pds.t0", 
             "cbcl.scr.syn.external.t.t0", "cbcl.scr.syn.internal.t.t0", 
             "pps.y.ss.severity.score.t0_log"
             )
missingness_w1 <- colSums(is.na(data_msm[, c("Chronotype.t1", w1_vars), drop = FALSE])) / nrow(data_msm) * 100
names(missingness_w1) <- paste0(c("Chronotype.t1", w1_vars), "_pct_missing")
print(round(missingness_w1, 2))

# Weights for t1 exposure
w1 <- weightit(Chronotype.t1 ~ age + p.edu + sex + daily.screen.t0_log + BMI.w.t0_log + pds.t0 +
                 cbcl.scr.syn.external.t.t0 + cbcl.scr.syn.internal.t.t0 + 
                 pps.y.ss.severity.score.t0_log + site.id.l,
               data = data_msm,
               method = "gbm",
               estimand = "ATE",
               criterion = "p.mean",
               distribution = "gaussian",
               num.trees = 15000,
               interaction.depth = 5,
               shrinkage = 0.005,
               bag.fraction = 0.5,
               trim.at = 0.95)

summary(w1$weights)
# Balance plot and table for w1
cat("\nBalance Assessment for w1 (Variables with Unadjusted |Corr| > 0.1, Sorted by |Adj Corr|, ", outcome, "):\n")
#bal_w1 <- bal.tab(w1, stats = "correlations", continuous = "spearman", un = TRUE, , int = TRUE, poly = 2)
bal_w1 <- bal.tab(w1, stats = "spearman.correlations" , un = TRUE, int = TRUE, poly = 2) #un=T means show unadjusted values too
#also remember that by default the mean differences for continuous variables in bal.tab are standardised
#and I think by default binary variables are not? standardised?
#excellent! fixed grok's code and now don't have correlations outside absolute zero
bal_data_w1 <- bal_w1$Balance
bal_data_w1$Variable <- rownames(bal_data_w1)

# Save unfiltered balance table
write.csv(bal_data_w1, paste0("NOFAMbalance_table_w1_", outcome, ".csv"), row.names = FALSE)


# Filter for unadjusted |corr.un| > 0.1, exclude NA, and sort by |corr.adj|
threshold <- 0.1
filtered_bal_data_w1 <- bal_data_w1 %>%
  filter(!is.na(S.Corr.Un) & abs(S.Corr.Un) > threshold) %>%
  mutate(Abs.Corr.Adj = abs(S.Corr.Adj)) %>%
         mutate(Variable = factor(Variable, levels = rev(Variable[order(Abs.Corr.Adj)])))

  plot_data_w1 <- filtered_bal_data_w1 %>%
    select(Variable, S.Corr.Un , S.Corr.Adj ) %>%
    pivot_longer(cols = c(S.Corr.Un, S.Corr.Adj), 
                 names_to = "Type", 
                 values_to = "Value")
  
  p_w1 <- ggplot(plot_data_w1, aes(x = Value, y = Variable, shape = Type)) +
    geom_point(size = 3, aes(fill = Type)) +
    scale_shape_manual(values = c(S.Corr.Un = 21, S.Corr.Adj = 24)) +
    scale_fill_manual(values = c(S.Corr.Un = "black", S.Corr.Adj = "white")) +
    geom_vline(xintercept = 0, linetype = "solid") +
    geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed") +
    labs(title = paste("Balance for Chronotype.t1 (", outcome, ", Unadjusted |Corr| > 0.1, Sorted by |Adj Corr|)"),
         x = "Correlation", y = "") +
    theme_minimal() +
    theme(legend.title = element_blank(),
          axis.text.y = element_text(size = 6),
          plot.title = element_text(hjust = 0.5))
  print(p_w1)
  ggsave(paste0("NOFAMlove_plot_w1_filtered_", outcome, ".png"), 
         p_w1, width = 8, height = 5)
#RV NOTE 16.06: With method = "gbm" (generalized boosted models), 
  #WeightIt does not explicitly compute or store the GPS as a vector of propensity scores like ps. 
  #Instead, it estimates weights directly based on the conditional density or mean of the treatment,
  #without saving the density values in the output object. THEREFORE can't include in bal tables/plots
  
  


# Diagnostic 11: Missingness for w2 covariates and outcome
cat("\nMissingness in covariates and outcome for w2 (exposure MSFCRV2t2):\n")
w2_vars <- c("age", "p.edu", "sex", "site.id.l", "daily.screen.t0_log", "BMI.w.t0_log", "pds.t0", 
             "cbcl.scr.syn.external.t.t0", "cbcl.scr.syn.internal.t.t0", 
             "pps.y.ss.severity.score.t0_log",
             "Chronotype.t1", "daily.screen.t1_log", "BMI.w.t1_log", "pds.t1", 
             "ple.y.ss.total.number.t1", "sds.binary.t1", "mctq.sdweek.calc.t1_log",
             "cbcl.scr.syn.external.t.t1", "cbcl.scr.syn.internal.t.t1", 
             "pps.y.ss.severity.score.t1_log"
             )
missingness_w2 <- colSums(is.na(data_msm[, c("Chronotype.t2", w2_vars), drop = FALSE])) / nrow(data_msm) * 100
names(missingness_w2) <- paste0(c("Chronotype.t2", w2_vars), "_pct_missing")
print(round(missingness_w2, 2))

# Rows with any missing covariates for w2
rows_with_missing_w2 <- sum(rowSums(is.na(data_msm[, w2_vars, drop = FALSE])) > 0)
cat("\nRows with at least one missing covariate for w2:", 
    rows_with_missing_w2, "(", round(rows_with_missing_w2 / nrow(data_msm) * 100, 2), "%)\n")

# Weights for t2 exposure
w2 <- weightit(Chronotype.t2 ~ age + p.edu + sex + daily.screen.t0_log + BMI.w.t0_log + pds.t0 +
                 cbcl.scr.syn.external.t.t0 + cbcl.scr.syn.internal.t.t0 + 
                 pps.y.ss.severity.score.t0_log +
                 Chronotype.t1 + daily.screen.t1_log + BMI.w.t1_log + pds.t1 +
                 ple.y.ss.total.number.t1 + sds.binary.t1 + mctq.sdweek.calc.t1_log +
                 cbcl.scr.syn.external.t.t1 + cbcl.scr.syn.internal.t.t1 + 
                 pps.y.ss.severity.score.t1_log + site.id.l,
               data = data_msm,
               method = "gbm",
               estimand = "ATE",
               criterion = "p.mean",
               distribution = "gaussian",
               num.trees = 10000,
               interaction.depth = 3,
               shrinkage = 0.01,
               bag.fraction = 0.5,
               trim.at = 0.95)


summary(w2$weights)
# Balance plot and table for w1
cat("\nBalance Assessment for w2 (Variables with Unadjusted |Corr| > 0.1, Sorted by |Adj Corr|, ", outcome, "):\n")
#bal_w1 <- bal.tab(w1, stats = "correlations", continuous = "spearman", un = TRUE, , int = TRUE, poly = 2)
bal_w2 <- bal.tab(w2, stats = "spearman.correlations" , un = TRUE, int = TRUE, poly = 2) #un=T means show unadjusted values too
#also remember that by default the mean differences for continuous variables in bal.tab are standardised
#and I think by default binary variables are not? standardised?
#excellent! fixed grok's code and now don't have correlations outside absolute zero
bal_data_w2 <- bal_w2$Balance
bal_data_w2$Variable <- rownames(bal_data_w2)

# Save unfiltered balance table
write.csv(bal_data_w2, paste0("NOFAMbalance_table_w2_", outcome, ".csv"), row.names = FALSE)


# Filter for unadjusted |corr.un| > 0.1, exclude NA, and sort by |corr.adj|
threshold <- 0.1
filtered_bal_data_w2 <- bal_data_w2 %>%
  filter(!is.na(S.Corr.Un) & abs(S.Corr.Un) > threshold) %>%
  mutate(Abs.Corr.Adj = abs(S.Corr.Adj)) %>%
  mutate(Variable = factor(Variable, levels = rev(Variable[order(Abs.Corr.Adj)])))%>%
  arrange((Abs.Corr.Adj))



# Split into four groups
n_covs <- nrow(filtered_bal_data_w2)
covs_per_plot <- ceiling(n_covs / 4) # ~45 covariates per plot
filtered_bal_data_w2 <- filtered_bal_data_w2 %>%
  mutate(group = rep(1:4, each = covs_per_plot)[1:n_covs]) # Assign groups 1-4

# Create four plots
for (i in 1:4) {
  plot_data_w2_i <- filtered_bal_data_w2 %>%
    filter(group == i) %>%
    mutate(Variable = factor(Variable, levels = rev(Variable))) %>% # Preserve order within group
    select(Variable, S.Corr.Un,S.Corr.Adj) %>%
    pivot_longer(cols = c(S.Corr.Un, S.Corr.Adj), 
                 names_to = "Type", 
                 values_to = "Value")
  
  if (nrow(plot_data_w2_i) > 0) {
    p_w2_i <- ggplot(plot_data_w2_i, aes(x = Value, y = Variable, shape = Type)) +
      geom_point(size = 3, aes(fill = Type)) +
      scale_shape_manual(values = c(S.Corr.Un = 21, S.Corr.Adj = 24)) +
      scale_fill_manual(values = c(S.Corr.Un = "black", S.Corr.Adj = "white")) +
      geom_vline(xintercept = 0, linetype = "solid") +
      geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed") +
      labs(title = paste("Balance for Chronotype.t2 (", outcome, ", Part ", i, ", Unadjusted |Corr| > 0.1, Sorted by |Adj Corr|)"),
           x = "Correlation", y = "") +
      theme_minimal() +
      theme(legend.title = element_blank(),
            axis.text.y = element_text(size = 6), # Smaller text for many covariates
            plot.title = element_text(hjust = 0.5))
    
    print(p_w2_i)
    ggsave(paste0("NOFAMlove_plot_w2_filtered_part", i, "_", outcome, ".png"), 
           p_w2_i, width = 8, height = 2 + 0.2 * covs_per_plot) # Dynamic height
  } else {
    cat("No covariates in part ", i, " for w2\n")
  }
}


# Combine weights
data_msm$sw <- w1$weights * w2$weights * data_msm$wcenst2 * data_msm$wcenst3

#calculate ICC to see what is appropriate for handling clustering in final model
library(lme4)
null_model <- lmer(pps.y.ss.severity.score_log~ 1 + (1 | site.id.l), data = data_msm)
var_cor <- VarCorr(null_model)
between_var <- as.numeric(var_cor$site[1, 1])  # Between-cluster variance
within_var <- as.numeric(attr(var_cor, "sc")^2)  # Residual (within-cluster) variance
icc <- between_var / (between_var + within_var)
cat("Between-cluster variance:", between_var, "\n")
cat("Within-cluster variance:", within_var, "\n")
cat("ICC:", icc, "\n")

# Fit MSM
#updated for cluster robust errors
msm_design <- svydesign(ids = ~site.id.l, weights = ~sw, data = data_msm)
msm_fit <- svyglm(as.formula(paste(outcome.model, "~ Chronotype.t1 + Chronotype.t2")), 
                  design = msm_design, family = gaussian())

# Store results
msm_results <- summary(msm_fit)

# Weight diagnostics
cat("\nWeight diagnostics for", outcome, "\n")
print(summary(w1$weights))
print(summary(w2$weights))
print(summary(data_msm$wcenst2))
print(summary(data_msm$wcenst3))
print(summary(data_msm$sw))

# Print MSM results
cat("\nMSM Results for", outcome, "\n")
print(msm_results)




#DESCRIPTIVES/exploration etc

# Let's look at distribution of chronotype for the whole cohort
ggplot(data_msm, aes(x = Chronotype.t1)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "black") +
  labs(title = "Histogram of MSFC.RV.t1",
       x = "MSFC.RV.t1 Value",
       y = "Frequency") +
  theme_minimal()
ggplot(data_msm, aes(x = Chronotype.t2)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "black") +
  labs(title = "Histogram of MSFC.RV.t2",
       x = "MSFC.RV.t2 Value",
       y = "Frequency") +
  theme_minimal()

mean(data_msm$Chronotype.t1,na.rm=T)
sd(data_msm$Chronotype.t1,na.rm=T)
mean(data_msm$Chronotype.t2,na.rm=T)
sd(data_msm$Chronotype.t2,na.rm=T)

#now let's look at internalising, externalising, and psychosis mean scores at BL, FU2, FINAL OUTCOME (using data_msm for now
#ie those censored have been removed)
#(note must redefine/re-generate data_MSM based on whether was wanting psychosis or CBCL scores, so that had no missing values)

# Define the variables to compute means for
vars_to_mean <- c(
  "cbcl.scr.syn.internal.t.t0",
  "cbcl.scr.syn.internal.t.t1",
  "cbcl.scr.syn.internal.t",
  "cbcl.scr.syn.external.t.t0", # Corrected typo from cbcl.scr.syn.external.t0
  "cbcl.scr.syn.external.t.t1",
  "cbcl.scr.syn.external.t",
  "pps.y.ss.severity.score.t0",
  "pps.y.ss.severity.score.t1",
  "pps.y.ss.severity.score"
)

# Define the variables to compute means for
vars_to_mean <- c(
  "cbcl.scr.syn.internal.r.t0",
  "cbcl.scr.syn.internal.r.t1",
  "cbcl.scr.syn.internal.r",
  "cbcl.scr.syn.external.r.t0", # Corrected typo from cbcl.scr.syn.external.t0
  "cbcl.scr.syn.external.r.t1",
  "cbcl.scr.syn.external.r",
  "pps.y.ss.severity.score.t0",
  "pps.y.ss.severity.score.t1",
  "pps.y.ss.severity.score"
)

library(tidyverse)
# Compute means and missingness
means_summary <- data_msm %>%
  summarise(
    across(all_of(vars_to_mean), 
           list(mean = ~mean(.x, na.rm = TRUE),
                n_missing = ~sum(is.na(.x)),
                pct_missing = ~mean(is.na(.x)) * 100))
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = c("variable", "stat"),
    names_pattern = "(.*)_(mean|n_missing|pct_missing)$", # Split on last underscore before stat
    values_to = "value"
  ) %>%
  pivot_wider(names_from = stat, values_from = value)

# Print results
cat("\nMeans and Missingness Summary for Specified Variables in data_msm:\n")
print(means_summary, n = Inf)

# Now let's look at correlation between psychosis and externalising -a small but sig correlation there (.11)
ggplot(data_msm, aes(x = cbcl.scr.syn.external.t, y = pps.y.ss.severity.score)) +
  geom_point(alpha = 0.5, color = "blue") +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  labs(title = "Scatterplot of CBCL Externalizing vs PPS Severity Score",
       x = "CBCL Externalizing T-Score",
       y = "PPS Severity Score") +
  theme_minimal() +
  ggpubr::stat_cor(method = "pearson", label.x = 3, label.y = 30)  # Adds Pearson correlation to plot


#FINAL THING NOW IS TO CREATE SOME KIND OF TABLE 1 FOR THE RESULTS SECTION??

#first for final MSM data

# Define variables for Table 1
continuous_vars <- c(
  "age", "daily.screen.t0", "BMI.w.t0", "pds.t0", # Continuous covariates
  "cbcl.scr.syn.internal.t.t0",
  "cbcl.scr.syn.external.t.t0",
  "pps.y.ss.severity.score.t0"
)
categorical_vars <- c("sex", "p.edu") # Categorical covariates
all_vars <- c(continuous_vars, categorical_vars)

install.packages("table1")
library(table1)

# Ensure categorical variables are factors
data_msm <- data_msm %>%
  mutate(
    sex = as.factor(sex),
    p.edu = as.factor(p.edu)
  )

# Custom labels for readability
label_list <- list(variables=list(
  
  age = "Age (months)",
  daily.screen.t0 = "Daily Screen Time",
  BMI.w.t0 = "BMI",
  pds.t0 = "Pubertal Development",
  cbcl.scr.syn.internal.t.t0 = "CBCL Internalizing",

  cbcl.scr.syn.external.t.t0 = "CBCL Externalizing",

  pps.y.ss.severity.score.t0 = "PPS Severity Score",

  sex = "Sex",
  p.edu = "Parental Education")
)

#above not working for some reason, so instead will change the names
data_msm_table<-data_msm %>%  mutate(
  
  Age_months = age,
  Daily_Screen_Time = daily.screen.t0,
  BMI = BMI.w.t0 ,
  Pubertal_Development = pds.t0, 
  CBCL_Internalizing = cbcl.scr.syn.internal.t.t0,
  CBCL_Externalizing = cbcl.scr.syn.external.t.t0,
  PPS_Severity_Score=pps.y.ss.severity.score.t0,
  Sex=sex,
Parental_Education=  p.edu )



# Ensure correct types
data_msm_table <- data_msm %>%
  mutate(
    across(all_of(continuous_vars), as.numeric), # Ensure continuous are numeric
    across(all_of(categorical_vars), as.factor)  # Ensure categorical are factors
  ) %>%
  dplyr::select(all_of(all_vars)) # Select only needed columns

# Re-check types after conversion
cat("\nColumn Types in data_msm_table after conversion:\n")
str(data_msm_table)

# Create Table 1: Overall sample
table1_overall <- table1(
  ~ age + daily.screen.t0 +
    BMI.w.t0+ pds.t0 + cbcl.scr.syn.internal.t.t0 + 
    cbcl.scr.syn.external.t.t0 +  pps.y.ss.severity.score.t0 +
     sex + p.edu , # Overall sample (no stratification)
  data = data_msm_table,
  labels = label_list,
  overall = "Overall", # Explicitly set overall label
  rowlabelhead = "Variable" # Explicitly set row label header
 # rowlabelhead=label_list
 # render.continuous = "%.2f (%.2f)",
  #render.categorical = "%d (%.1f%%)",
  
)


#BELOW WORKS WITH NEW TABLE NAMES
# Create Table 1: Overall sample
table1_overall <- table1(
  ~ Age_months + Daily_Screen_Time +
    BMI + Pubertal_Development + CBCL_Internalizing + 
    CBCL_Externalizing +  PPS_Severity_Score +
    Sex + Parental_Education , # Overall sample (no stratification)
  data = data_msm_table,
 # labels = label_list,
 overall = "Uncensored final sample", # Explicitly set overall label
  #rowlabelhead = "Variable" # Explicitly set row label header
  # rowlabelhead=label_list
  # render.continuous = "%.2f (%.2f)",
  #render.categorical = "%d (%.1f%%)",
  
)


# Print Table 1
cat("\nTable 1: Sample Characteristics in data_msm (n =", nrow(data_msm), ")\n")
print(table1_overall)


#now repeat for uncensored baseline sample

#above not working for some reason, so instead will change the names
data_msm_table<-data_wide %>%  mutate(
  
  Age_months = age,
  Daily_Screen_Time = daily.screen.t0,
  BMI = BMI.w.t0 ,
  Pubertal_Development = pds.t0, 
  CBCL_Internalizing = cbcl.scr.syn.internal.t.t0,
  CBCL_Externalizing = cbcl.scr.syn.external.t.t0,
  PPS_Severity_Score=pps.y.ss.severity.score.t0,
  Sex=sex,
  Parental_Education=  p.edu )




#BELOW WORKS WITH NEW TABLE NAMES
# Create Table 1: Overall sample
table1_overall2 <- table1(
  ~ Age_months + Daily_Screen_Time +
    BMI + Pubertal_Development + CBCL_Internalizing + 
    CBCL_Externalizing +  PPS_Severity_Score +
    Sex + Parental_Education , # Overall sample (no stratification)
  data = data_msm_table,
  # labels = label_list,
   overall = "Full baseline sample", # Explicitly set overall label
  #rowlabelhead = "Variable" # Explicitly set row label header
  # rowlabelhead=label_list
  # render.continuous = "%.2f (%.2f)",
  #render.categorical = "%d (%.1f%%)",
  
)


# Print Table 1
cat("\nTable 1: Sample Characteristics in data_msm (n =", nrow(data_msm), ")\n")
print(table1_overall2)

#now bind the two together

# Convert to data frame and save as CSV
table1_df <- as.data.frame(table1_overall)
table1_df2 <- as.data.frame(table1_overall2)
table1combo<-cbind(table1_df,table1_df2)
table1combo<-table1combo[,-3]
write.csv(table1combo, "NOFAMtable1combo.csv", row.names = FALSE)

#visualise chronotype distribution

# Define variables to plot
vars_to_plot <- c("Chronotype.t1", "Chronotype.t2")



# Create separate histograms
for (var in vars_to_plot) {
  p_hist <- ggplot(data_msm, aes(x = .data[[var]])) +
    geom_histogram(bins = 30, fill = "skyblue", color = "black") +
    labs(title = paste("Distribution of", var, "in data_msm (n =", nrow(data_msm), ")"),
         x = var,
         y = "Count") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          axis.text = element_text(size = 10))
  
  # Print plot
  print(p_hist)
}