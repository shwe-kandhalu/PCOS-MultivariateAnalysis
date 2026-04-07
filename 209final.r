### BIOSTAT209 Final

### Load libraries
library(dplyr)
library(ggplot2)
library(tableone)
library(kableExtra)
library(knitr)
library(broom)
library(glmnet)
library(pROC)

### Load and clean data
df <- read.csv("PCOS_data.csv")

# Rename columns
names(df) <- c("id", "patient_no", "pcos", "age", "weight", "height", "bmi", "blood_group", 
               "pulse_rate", "resp_rate", "hemoglobin", "cycle_regularity", "cycle_length", 
               "marriage_years", "pregnant", "abortions", "hcg_beta_1", "hcg_beta_2", "fsh", 
               "lh", "fsh_lh_ratio", "hip", "waist", "waist_hip_ratio", "tsh", "amh", 
               "prolactin", "vitamin_d3", "progesterone", "rbs", "weight_gain", "hair_growth", 
               "skin_darkening", "hair_loss", "pimples", "fast_food", "exercise", 
               "bp_systolic", "bp_diastolic", "follicle_l", "follicle_r", "follicle_size_l", 
               "follicle_size_r", "endometrium")

# Clean: remove unnecessary columns
df <- df[, -c(1, 45)]

# Type conversions
df$pcos <- factor(df$pcos, levels = c(0, 1), labels = c("No PCOS", "PCOS"))
df$amh <- as.numeric(df$amh)

binary_vars <- c("exercise", "fast_food", "hair_growth", "pimples", 
                 "skin_darkening", "weight_gain", "pregnant")
df[binary_vars] <- lapply(df[binary_vars], function(x) factor(x, levels = c(0, 1)))

df <- na.omit(df)

### Variable definitions
vars <- list(
  "Demographic Characteristics" = list(
    age = "median_iqr"
  ),
  "Anthropometric Measures" = list(
    bmi = "mean_sd",
    waist = "mean_sd",
    hip = "mean_sd"
  ),
  "Hormonal Markers" = list(
    lh = "median_iqr",
    amh = "median_iqr",
    fsh = "median_iqr",
    tsh = "median_iqr",
    prolactin = "median_iqr"
  ),
  "Lifestyle & Behavioral Factors" = list(
    exercise = "proportion",
    fast_food = "proportion",
    hair_growth = "proportion",
    pimples = "proportion",
    skin_darkening = "proportion",
    weight_gain = "proportion"
  ),
  "Clinical History" = list(
    pregnant = "proportion"
  )
)

### Summary functions
mean_sd <- function(x) sprintf("%.2f ± %.2f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
median_iqr <- function(x) {
  q <- quantile(x, probs = c(0.25, 0.75), na.rm = TRUE)
  sprintf("%.2f (%.2f–%.2f)", median(x, na.rm = TRUE), q[1], q[2])
}
prop_fmt <- function(x, total) sprintf("%d (%.1f%%)", x, 100 * x / total)

summarize_var <- function(var, label, type) {
  x <- df[[var]]
  no_group <- df$pcos == "No PCOS"
  yes_group <- df$pcos == "PCOS"
  total_group <- rep(TRUE, length(x))

  if (type == "mean_sd") {
    val1 <- mean_sd(x[no_group])
    val2 <- mean_sd(x[yes_group])
    valT <- mean_sd(x[total_group])
  } else if (type == "median_iqr") {
    val1 <- median_iqr(x[no_group])
    val2 <- median_iqr(x[yes_group])
    valT <- median_iqr(x[total_group])
  } else if (type == "proportion") {
    val1 <- prop_fmt(sum(x[no_group] == 1, na.rm = TRUE), sum(no_group))
    val2 <- prop_fmt(sum(x[yes_group] == 1, na.rm = TRUE), sum(yes_group))
    valT <- prop_fmt(sum(x[total_group] == 1, na.rm = TRUE), sum(total_group))
  } else {
    val1 <- val2 <- valT <- NA
  }

  data.frame(Variable = label,
             `No PCOS` = val1,
             `PCOS` = val2,
             Total = valT,
             stringsAsFactors = FALSE)
}

### Build the table
table_rows <- list()
for (section in names(vars)) {
  rows <- lapply(names(vars[[section]]), function(var) {
    summarize_var(var, var, vars[[section]][[var]])
  })
  section_df <- do.call(rbind, rows)
  section_df$Section <- section
  table_rows[[section]] <- section_df
}

table1 <- bind_rows(table_rows) %>% relocate(Section, .before = Variable)

### Display table
n_no <- sum(df$pcos == "No PCOS")
n_pc <- sum(df$pcos == "PCOS")
n_total <- nrow(df)

kable(table1[, -1],
      format = "html",
      caption = sprintf("Table 1. Baseline Characteristics by PCOS Status (No PCOS: n = %d, PCOS: n = %d, Total: n = %d)", n_no, n_pc, n_total)) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, font_size = 13) %>%
  pack_rows("Demographic Characteristics", 1, length(vars[[1]])) %>%
  pack_rows("Anthropometric Measures", 
            length(vars[[1]]) + 1, 
            length(vars[[1]]) + length(vars[[2]])) %>%
  pack_rows("Hormonal Markers", 
            length(vars[[1]]) + length(vars[[2]]) + 1, 
            length(vars[[1]]) + length(vars[[2]]) + length(vars[[3]])) %>%
  pack_rows("Lifestyle & Behavioral Factors", 
            length(vars[[1]]) + length(vars[[2]]) + length(vars[[3]]) + 1,
            length(vars[[1]]) + length(vars[[2]]) + length(vars[[3]]) + length(vars[[4]])) %>%
  pack_rows("Clinical History", 
            length(vars[[1]]) + length(vars[[2]]) + length(vars[[3]]) + length(vars[[4]]) + 1,
            nrow(table1))


### Prepare the data
logit_df <- df %>%
  select(pcos, lh, amh, fsh, tsh, prolactin, age, bmi, exercise, fast_food) %>%
  mutate(
    pcos_bin = ifelse(pcos == "PCOS", 1, 0),
    amh = as.numeric(amh),
    exercise = factor(exercise),
    fast_food = factor(fast_food)
  ) %>%
  na.omit()

### Fit logistic regression
logit_model <- glm(pcos_bin ~ lh + amh + fsh + tsh + prolactin + age + bmi + exercise + fast_food,
                   data = logit_df, family = binomial)

### View summary
summary(logit_model)

### Odds ratios + 95% confidence intervals
exp_coef <- exp(coef(logit_model))
exp_ci <- exp(confint(logit_model))

# Combine nicely
results <- cbind(
  OR = round(exp_coef, 2),
  `CI Lower` = round(exp_ci[, 1], 2),
  `CI Upper` = round(exp_ci[, 2], 2)
)

print(results)

# Interaction between AMH and BMI
logit_model_interaction <- glm(pcos_bin ~ lh + amh * bmi + fsh + tsh + prolactin + age + exercise + fast_food,
                               data = logit_df, family = binomial)

summary(logit_model_interaction)

# Add interaction between age and amh
logit_model_interaction <- glm(
  pcos_bin ~ lh + amh * age + fsh + tsh + prolactin + bmi + exercise + fast_food,
  data = logit_df,
  family = binomial
)

# View summary
summary(logit_model_interaction)

# Get odds ratios and confidence intervals
exp_coef <- exp(coef(logit_model_interaction))
exp_ci <- exp(confint(logit_model_interaction))

# Combine results into a table
results_interaction <- cbind(
  OR = round(exp_coef, 2),
  `CI Lower` = round(exp_ci[, 1], 2),
  `CI Upper` = round(exp_ci[, 2], 2),
  `p-value` = round(summary(logit_model_interaction)$coefficients[, 4], 4)
)

# Display table
print(results_interaction)


kable(results_interaction, format = "html", caption = "Table 2. Logistic Regression Results: Odds Ratios (95% CI) for PCOS Diagnosis") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, font_size = 13) %>%
  add_header_above(c(" " = 1, "Odds Ratio" = 1, "95% CI" = 2, " " = 1))

# Add term names as a column
results_df <- as.data.frame(results_interaction)
results_df$Term <- rownames(results_interaction)

# Reorder columns so Term is first
results_df <- results_df %>%
  select(Term, everything())

ggplot(results_df, aes(x = reorder(Term, OR), y = OR)) +
  geom_bar(stat = "identity", fill = "#0073C2FF", alpha = 0.8) +
  geom_errorbar(aes(ymin = `CI Lower`, ymax = `CI Upper`), width = 0.2) +
  coord_flip() +  # horizontal bars for readability
  theme_minimal() +
  labs(
    title = "Odds Ratios with 95% Confidence Intervals for PCOS Diagnosis",
    x = "Predictor",
    y = "Odds Ratio"
  ) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +  # reference line
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 10)
  )



# Clean subset from the correct dataframe
pcos_lasso <- df %>%
  select(pcos, lh, amh, age, bmi, exercise, fast_food) %>%
  mutate(
    amh = as.numeric(amh),
    exercise = factor(exercise, levels = c(0, 1)),
    fast_food = factor(fast_food, levels = c(0, 1)),
    pcos_bin = ifelse(pcos == "PCOS", 1, 0)
  ) %>%
  na.omit()

# Sanity check
table(pcos_lasso$pcos_bin)

# Create model matrix and response
x <- model.matrix(~ lh + amh + age + bmi + exercise + fast_food, data = pcos_lasso)[, -1]
y <- pcos_lasso$pcos_bin

# Fit LASSO model
set.seed(123)
lasso_cv <- cv.glmnet(x, y, alpha = 1, family = "binomial")

# Plot cross-validation curve
plot(lasso_cv)

# Show coefficients at best lambda
coef(lasso_cv, s = "lambda.min")


logit_model_lasso <- glm(pcos_bin ~ lh + amh + age + bmi + exercise + fast_food,
                         data = pcos_lasso, family = binomial)

summary(logit_model_lasso)

# Odds Ratios and CIs
exp_coef <- exp(coef(logit_model_lasso))
exp_ci <- exp(confint(logit_model_lasso))
results <- cbind(
  OR = round(exp_coef, 2),
  `CI Lower` = round(exp_ci[, 1], 2),
  `CI Upper` = round(exp_ci[, 2], 2),
  `p-value` = round(summary(logit_model_lasso)$coefficients[, 4], 4)
)
print(results)




# Generate predicted probabilities from logistic regression
pred_probs <- predict(logit_model_lasso, type = "response")

# Create ROC object
roc_obj <- roc(pcos_lasso$pcos_bin, pred_probs)

# Extract coordinates for plotting
roc_df <- data.frame(
  specificity = rev(roc_obj$specificities),
  sensitivity = rev(roc_obj$sensitivities)
)

# Plot using ggplot2
ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
  geom_line(color = "blue", linewidth = 1.2) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
  labs(
    title = "ROC Curve for Logistic Regression Model",
    x = "1 - Specificity",
    y = "Sensitivity",
    caption = paste("AUC =", round(auc(roc_obj), 3))
  ) +
  theme_minimal(base_size = 14)

library(car)

vif(logit_model)
