library(KMsurv)
library(survival)
library(survminer)
library(flexsurv)
library(kableExtra)
library(ggplot2)
library(dplyr)
library(emplik)
library(aftgee)

data(pneumon)
pneumon <- pneumon[, c("agepn", "hospital", "mthage", "bweight", "wmonth")]
head(pneumon)

# Ensure bweight is a factor
pneumon$bweight <- as.factor(pneumon$bweight)

# Check structure and missing values
str(pneumon)
colSums(is.na(pneumon))

# Handle missing values (if any) by removing rows with NA
pneumon <- na.omit(pneumon)

### Kaplan-Meier Survival Estimates

# Overall Kaplan-Meier fit
km_overall <- survfit(Surv(agepn, hospital == 1) ~ 1, data = pneumon)

# Plot overall Kaplan-Meier survival curve
ggsurvplot(km_overall, data = pneumon, 
           conf.int = TRUE,              # Show confidence intervals
           xlab = "Age (months)",        # X-axis label
           ylab = "Survival Probability",# Y-axis label
           title = "Overall Kaplan-Meier Survival Curve",
           ylim = c(0.95, 1))            # Y-axis range from 0.95 to 1

# Summary at specific time points
summary(km_overall, times = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12))

# Kaplan-Meier by birthweight
km_bweight <- survfit(Surv(agepn, hospital == 1) ~ bweight, data = pneumon)

# Plot Kaplan-Meier by birthweight
ggsurvplot(km_bweight, data = pneumon, 
           conf.int = TRUE,
           legend.labs = c("Low Birthweight", "Normal Birthweight"), # Legend labels
           legend.title = "Birthweight",   # Legend title
           xlab = "Age (months)",
           ylab = "Survival Probability",
           title = "Kaplan-Meier Survival Curves by Birthweight",
           ylim = c(0.95, 1))              # Y-axis range from 0.95 to 1

# Categorize mother's age into quartiles
pneumon$mthage_group <- cut(pneumon$mthage,
                            breaks = quantile(pneumon$mthage, probs = 0:4/4, na.rm = TRUE),
                            include.lowest = TRUE,
                            labels = c("Q1", "Q2", "Q3", "Q4"))

# Kaplan-Meier by mother's age group
km_mthage <- survfit(Surv(agepn, hospital == 1) ~ mthage_group, data = pneumon)

# Plot Kaplan-Meier by mother's age group
ggsurvplot(km_mthage, data = pneumon, 
           conf.int = TRUE,
           legend.title = "Mother's Age Group",
           xlab = "Age (months)",
           ylab = "Survival Probability",
           title = "Kaplan-Meier Survival Curves by Mother's Age Group",
           ylim = c(0.95, 1))              # Y-axis range from 0.95 to 1

# Create weaning month groups using ntile
pneumon <- pneumon %>% 
  mutate(wmonth_group = ntile(wmonth, 4))

# Convert to a factor with quartile labels
pneumon$wmonth_group <- factor(pneumon$wmonth_group, 
                               labels = c("Q1", "Q2", "Q3", "Q4"))

# Kaplan-Meier by weaning month group
km_wmonth <- survfit(Surv(agepn, hospital == 1) ~ wmonth_group, data = pneumon)

# Plot Kaplan-Meier by weaning month group
ggsurvplot(km_wmonth, data = pneumon, conf.int = TRUE,
           legend.title = "Weaning Month Group",
           xlab = "Age (months)",
           ylab = "Survival Probability",
           title = "Kaplan-Meier Survival Curves by Weaning Month Group",
           ylim = c(0.95, 1))

# Survival mean, median
km_overall <- survfit(Surv(agepn, hospital == 1) ~ 1, data = pneumon)
median_survival <- quantile(km_overall, probs = 0.5)
if (is.na(median_survival$quantile)) {
  cat("Median survival time: not reached within the observed period\n")
} else {
  cat("Median survival time:", median_survival$quantile, "months\n")
}
times <- km_overall$time
surv <- km_overall$surv
idx <- times <= 12
if (all(idx)) {
  rmean <- sum(diff(c(0, times[idx])) * c(1, surv[idx[-length(idx)]]))
} else {
  last_time <- max(times[idx])
  rmean <- sum(diff(c(0, times[idx])) * c(1, surv[idx[-length(idx)]]))
  if (last_time < 12) {
    rmean <- rmean + surv[sum(idx)] * (12 - last_time)
  }
}
cat("Restricted mean survival time up to 12 months:", rmean, "\n")


### Nelson-Aalen Cumulative Hazard Estimates

# Overall Nelson-Aalen fit
na_overall <- survfit(Surv(agepn, hospital == 1) ~ 1, data = pneumon, type = "fleming-harrington")

# Plot overall cumulative hazard
ggsurvplot(na_overall, data = pneumon, fun = "cumhaz",
           xlab = "Age (months)", ylab = "Cumulative Hazard",
           title = "Overall Nelson-Aalen Cumulative Hazard")


# Compute crude hazard rates for overall
na_summary_overall <- summary(na_overall, times = 0:12)
cumhaz_overall <- na_summary_overall$cumhaz
delta_H_overall <- diff(cumhaz_overall)
hazard_df_overall <- data.frame(time = 0:11, hazard_rate = delta_H_overall)

# Plot crude hazard rate
ggplot(hazard_df_overall, aes(x = time, y = hazard_rate)) +
  geom_step() +
  labs(x = "Age (months)", y = "Hazard Rate", title = "Overall Crude Hazard Rate Estimate") +
  scale_x_continuous(breaks = 0:12, limits = c(0,12)) +
  theme_bw() +
  theme(panel.border = element_rect(color = "black", fill = NA, size = 1))


# Nelson-Aalen by birthweight
na_bweight <- survfit(Surv(agepn, hospital == 1) ~ bweight, data = pneumon, type = "fleming-harrington")

# Plot cumulative hazard by birthweight
ggsurvplot(na_bweight, data = pneumon, fun = "cumhaz",
           legend.labs = c("Low Birthweight", "Normal Birthweight"),
           legend.title = "Birthweight",
           xlab = "Age (months)", ylab = "Cumulative Hazard",
           title = "Nelson-Aalen Cumulative Hazard by Birthweight")

# Nelson-Aalen by mthage
na_mthage <- survfit(Surv(agepn, hospital == 1) ~ mthage_group, data = pneumon, type = "fleming-harrington")

# Plot cumulative hazard by mthage
ggsurvplot(na_mthage, data = pneumon, fun = "cumhaz",
           legend.labs = c("Q1", "Q2", "Q3", "Q4"),
           legend.title = "Mother's age",
           xlab = "Age (years)", ylab = "Cumulative Hazard",
           title = "")

# Nelson-Aalen by wmonth
na_wmonth <- survfit(Surv(agepn, hospital == 1) ~ wmonth_group, data = pneumon, type = "fleming-harrington")

# Plot cumulative hazard by wmonth
ggsurvplot(na_wmonth, data = pneumon, fun = "cumhaz",
           legend.labs = c("Q1", "Q2", "Q3", "Q4"),
           legend.title = "Weaning",
           xlab = "Age (years)", ylab = "Cumulative Hazard",
           title = "")


### Hypothesis Testing with Log-rank Test

# Log-rank test for birthweight
logrank_bweight <- survdiff(Surv(agepn, hospital == 1) ~ bweight, data = pneumon)
print(logrank_bweight)

# Log-rank test for mother's age group
logrank_mthage <- survdiff(Surv(agepn, hospital == 1) ~ mthage_group, data = pneumon)
print(logrank_mthage)

# Log-rank test for weaning month group
logrank_wmonth <- survdiff(Surv(agepn, hospital == 1) ~ wmonth_group, data = pneumon)
print(logrank_wmonth)

# Generalized Gehan's test for birthweight
gehan_bweight <- survdiff(Surv(agepn, hospital == 1) ~ bweight, data = pneumon_clean, rho=1)
print(gehan_bweight)

# Generalized Gehan's test for mother's age group
gehan_mthage <- survdiff(Surv(agepn, hospital == 1) ~ mthage_group, data = pneumon_clean, rho=1)
print(gehan_mthage)

# Generalized Gehan's test for weaning month group
gehan_wmonth <- survdiff(Surv(agepn, hospital == 1) ~ wmonth_group, data = pneumon_clean, rho=1)
print(gehan_wmonth)

# Generalized Tarone-Ware test for birthweight
tarone_ware_bweight <- survdiff(Surv(agepn, hospital == 1) ~ bweight, data = pneumon_clean, rho=0.5)
print(tarone_ware_bweight)

# Generalized Tarone-Ware test for mother's age group
tarone_ware_mthage <- survdiff(Surv(agepn, hospital == 1) ~ mthage_group, data = pneumon_clean, rho=0.5)
print(tarone_ware_mthage)

# Generalized Tarone-Ware test for weaning month group
tarone_ware_wmonth <- survdiff(Surv(agepn, hospital == 1) ~ wmonth_group, data = pneumon_clean, rho=0.5)
print(tarone_ware_wmonth)


### Cox Proportional Hazards Model

cox_model <- coxph(Surv(agepn, hospital == 1) ~ mthage + bw eight + wmonth, data = pneumon)
tab <- summary(cox_model)
tab$coefficients

# Check proportional hazards assumption
cox.zph(cox_model)



### Parametric Survival Models

pneumon_clean <- pneumon[pneumon$agepn > 0, ]
pneumon$agepn <- pmax(pneumon$agepn, 0.001)  # Ensures all values are at least 0.001

# Fit the Weibull model with cleaned data
fit_weibull <- flexsurvreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth,
                           data = pneumon_clean, dist = "weibull")

# Check the model summary
summary(fit_weibull)

# Define newdata with bweight as a factor
newdata <- data.frame(
  mthage = 30,
  bweight = factor(1, levels = c("0", "1")),  # Adjust levels if different
  wmonth = 3
)

# Predict survival probabilities
predict(fit_weibull, newdata = newdata, type = "survival", times = 1:12)

# Assign the prediction to an object
pred <- predict(fit_weibull, newdata = newdata, type = "survival", times = 1:12)

# Extract the nested tibble from the .pred column
pred_table <- pred$.pred[[1]]

# View the result
print(pred_table)

# Fit Log-normal model
fit_lognormal <- flexsurvreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth,
                             data = pneumon, dist = "lnorm")

summary(fit_lognormal)

# Compare models using AIC
AIC_weibull <- AIC(fit_weibull)
AIC_lognormal <- AIC(fit_lognormal)
comparison <- data.frame(Model = c("Weibull", "Log-normal"),
                         AIC = c(AIC_weibull, AIC_lognormal))
print(comparison)

# AFT model comparisons 
fit_weibull_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, data = pneumon, dist = "weibull")
resid_weibull <- residuals(fit_weibull_survreg, type = "deviance")
qqnorm(resid_weibull, main = "Q-Q Plot for Weibull AFT Residuals")
qqline(resid_weibull)

fit_lognormal_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, data = pneumon, dist = "lognormal")
resid_lognormal <- residuals(fit_lognormal_survreg, type = "deviance")
qqnorm(resid_lognormal, main = "Q-Q Plot for Log-normal AFT Residuals")
qqline(resid_lognormal)


# Plot parametric fits vs Kaplan-Meier
km_fit <- survfit(Surv(agepn, hospital == 1) ~ 1, data = pneumon)

plot(km_fit, xlab = "Age (months)", ylab = "Survival Probability", ylim = c(0.95, 1),
     main = "Kaplan-Meier estimates", col = "black", lwd = 2)

plot(km_fit, xlab = "Age (months)", ylab = "Survival Probability", ylim = c(0.95, 1),
     main = "Parametric model fits vs Kaplan-Meier estimates", col = "black", lwd = 2)
lines(fit_weibull, col = "blue", lwd = 2)
lines(fit_lognormal, col = "red", lwd = 2)
legend("bottomleft", 
       legend = c("Kaplan-Meier", "Weibull", "Log-normal"),
       col = c("black", "blue", "red"), 
       lwd = 2,
       cex = 0.7,
       bty = "n")  # No box


## Estimation of beta in AFT models 

# Load and prepare the pneumon dataset
data(pneumon)
pneumon <- pneumon[, c("agepn", "hospital", "mthage", "bweight", "wmonth")]
pneumon$bweight <- as.factor(pneumon$bweight)  # Convert bweight to factor
pneumon <- na.omit(pneumon)  # Remove rows with missing values

# Ensure positive survival times to avoid log(0) issues
pneumon$agepn <- pmax(pneumon$agepn, 0.001)

# 1. Attempt Buckley-James Testing with emplik (corrected bjtest call)
# bjtest requires log-transformed survival times and a censoring indicator
# Note: This is for testing, not direct coefficient estimation
pneumon$bw_numeric <- as.numeric(pneumon$bweight) - 1  # Convert factor to 0/1
cov_matrix <- as.matrix(pneumon[, c("mthage", "bw_numeric", "wmonth")])
log_y <- log(pneumon$agepn)  # Log-transform survival times
censor <- pneumon$hospital    # Censoring indicator (1 = event, 0 = censored)

# Run bjtest for testing (not coefficient estimation)
bj_test <- tryCatch({
  bjtest(y = log_y, c = censor, x = cov_matrix)
}, error = function(e) {
  message("Error in bjtest: ", e$message)
  NULL
})

# Print results
if (!is.null(bj_test)) {
  cat("Buckley-James Test Results:\n")
  print(bj_test)
} else {
  cat("Buckley-James test failed; using parametric AFT as fallback.\n")
}

# 2. Parametric AFT Estimation using survreg (Weibull)
# Preferred method for coefficient estimation given bjtest limitations
fit_weibull_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, 
                               data = pneumon, dist = "weibull")
summary(fit_weibull_survreg)

# Extract and interpret coefficients
weibull_coefs <- coef(fit_weibull_survreg)
cat("Weibull AFT Coefficients (log-scale):\n")
print(weibull_coefs)
# Convert to acceleration factor (exp(coef))
accel_factors <- exp(weibull_coefs)
cat("Weibull AFT Acceleration Factors:\n")
print(accel_factors)

# 3. Rank-based AFT Estimation using aftgee
# Using Gehan weights (covers Koul-Susarla-like methods)
fit_aftgee_gehan <- aftsrr(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, 
                           data = pneumon, rankWeights = "gehan")
summary(fit_aftgee_gehan)

# Using logrank weights for robustness
fit_aftgee_logrank <- aftsrr(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, 
                             data = pneumon, rankWeights = "logrank")
summary(fit_aftgee_logrank)



## Extra portions added 

# 1. Mean and Median Survival Times for Kaplan-Meier Estimates
# Calculate median and restricted mean survival time up to 12 months
km_overall <- survfit(Surv(agepn, hospital == 1) ~ 1, data = pneumon)
median_survival <- quantile(km_overall, probs = 0.5)
if (is.na(median_survival$quantile)) {
  cat("Median survival time: not reached within the observed period\n")
} else {
  cat("Median survival time:", median_survival$quantile, "months\n")
}
times <- km_overall$time
surv <- km_overall$surv
idx <- times <= 12
if (all(idx)) {
  rmean <- sum(diff(c(0, times[idx])) * c(1, surv[idx[-length(idx)]]))
} else {
  last_time <- max(times[idx])
  rmean <- sum(diff(c(0, times[idx])) * c(1, surv[idx[-length(idx)]]))
  if (last_time < 12) {
    rmean <- rmean + surv[sum(idx)] * (12 - last_time)
  }
}
cat("Restricted mean survival time up to 12 months:", rmean, "\n")

# 2. Omnibus Chi-Square Test
# Already included in survdiff outputs (e.g., logrank_bweight, logrank_mthage, logrank_wmonth)
# Report the chi-square statistics and p-values from these tests in your report

# 3. Checking Assumptions for AFT Models
# Q-Q plots for Weibull and Log-normal AFT models using survreg
fit_weibull_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, data = pneumon, dist = "weibull")
resid_weibull <- residuals(fit_weibull_survreg, type = "deviance")
qqnorm(resid_weibull, main = "Q-Q Plot for Weibull AFT Residuals")
qqline(resid_weibull)

fit_lognormal_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, data = pneumon, dist = "lognormal")
resid_lognormal <- residuals(fit_lognormal_survreg, type = "deviance")
qqnorm(resid_lognormal, main = "Q-Q Plot for Log-normal AFT Residuals")
qqline(resid_lognormal)

# 4. Estimation of Beta in AFT Model
# Buckley-James method using bujar
fit_bj <- bujar(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, data = pneumon, learner = "lm")
summary(fit_bj)

# Rank-based AFT model using aftgee (potentially covering Koul-Susarla)
fit_aftgee <- aftsrr(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, data = pneumon, rankWeights = "gehan")
summary(fit_aftgee)

# 5. Test for Beta in AFT Model - Linear Rank Test
# The summary(fit_aftgee) provides p-values for coefficients, serving as a rank-based test

# 6. Maximum Partial Likelihood Estimator (beta_MPLE)
# Already computed in cox_model
# Report coefficients from summary(cox_model)

# --- Breslow's Baseline Cumulative Hazard Plot ---
# Extract baseline cumulative hazard
basehaz_cox <- basehaz(cox_model, centered = FALSE)
df_basehaz <- data.frame(time = basehaz_cox$time, hazard = basehaz_cox$hazard)

# Create enhanced plot with ggplot2
breslow_plot <- ggplot(df_basehaz, aes(x = time, y = hazard)) +
  geom_step(color = "blue", size = 1.2) +  # Thicker blue line for sharpness
  labs(
    x = "Time (months)",
    y = "Baseline Cumulative Hazard",
    title = "Breslow's Baseline Cumulative Hazard"
  ) +
  theme_minimal() +  # Clean, minimal theme
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

# --- Cox-Snell Residual Plot ---
# Compute linear predictors
lp <- predict(cox_model, type = "lp")

# Get baseline cumulative hazard
basehaz <- basehaz(cox_model, centered = FALSE)
event_times <- basehaz$time
H0 <- basehaz$hazard

# Function to find H0(t)
find_H0 <- function(t) {
  if (t <= min(event_times)) {
    return(0)
  } else {
    idx <- max(which(event_times <= t))
    return(H0[idx])
  }
}

# Compute Cox-Snell residuals
cs_resid <- sapply(pneumon$agepn, find_H0) * exp(lp)

# Fit Kaplan-Meier to residuals
km_cs <- survfit(Surv(cs_resid, pneumon$hospital == 1) ~ 1)

# Create data frame for plotting
df_cs <- data.frame(time = km_cs$time, cumhaz = -log(km_cs$surv))

# Create enhanced plot with ggplot2
cs_plot <- ggplot(df_cs, aes(x = time, y = cumhaz)) +
  geom_step(color = "darkgreen", size = 1.2) +  # Thicker green line for residuals
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed", size = 1) +  # Dashed red reference line
  labs(
    x = "Cox-Snell Residuals",
    y = "Cumulative Hazard",
    title = "Cox-Snell Residual Plot"
  ) +
  theme_minimal() +  # Clean, minimal theme
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

# Display the plots (remove or comment out if saving instead)
print(breslow_plot)
print(cs_plot)


# Fit your Cox model (replace with your data and covariates)
cox_model <- coxph(Surv(time, status) ~ covariates, data = pneumon_clean)

# Extract survival fit to examine events and at-risk counts
survfit_object <- survfit(cox_model)
plot(survfit_object, 
     fun = "event", 
     xlab = "Time (months)", 
     ylab = "Number of Events", 
     main = "Events Over Time",
     col = "blue",         # Main line color
     lwd = 2,              # Line width
     lty = 1,              # Line type (solid)
     mark.time = TRUE,     # Mark censored times
     cex.main = 1.2,       # Title size
     cex.lab = 1.1,        # Axis label size
     cex.axis = 0.9)       # Axis number size

# Add grid for better readability
grid(col = "gray80", lty = "dotted")

summary(survfit_object) # Displays time, events, and at-risk counts


## AFT with log logistic distribution

# Fit Log-logistic model with flexsurvreg
fit_llogis <- flexsurvreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth,
                          data = pneumon_clean, dist = "llogis")

AIC_llogis <- AIC(fit_llogis)

pneumon_clean <- pneumon[pneumon$agepn > 0, ]
pneumon$agepn <- pmax(pneumon$agepn, 0.001)  # Ensures all values are at least 0.001

# Fit the Weibull model with cleaned data
fit_weibull <- flexsurvreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth,
                           data = pneumon_clean, dist = "weibull")

# Fit Log-normal model
fit_lognormal <- flexsurvreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth,
                             data = pneumon, dist = "lnorm")

# Fit Log-logistic model
fit_llogis <- flexsurvreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth,
                          data = pneumon_clean, dist = "llogis")

km_fit <- survfit(Surv(agepn, hospital == 1) ~ 1, data = pneumon)

# Set up plotting area: 1 row, 2 columns
par(mfrow = c(1, 2))

# Plot 1: Kaplan-Meier estimate
plot(km_fit, xlab = "Age (months)", ylab = "Survival Probability", ylim = c(0.95, 1),
     main = "Kaplan-Meier estimates", col = "black", lwd = 2)

# Plot 2: KM with parametric model fits
plot(km_fit, xlab = "Age (months)", ylab = "Survival Probability", ylim = c(0.95, 1),
     main = "Parametric model fits vs Kaplan-Meier estimates", col = "black", lwd = 2)
lines(fit_weibull, col = "blue", lwd = 2)
lines(fit_lognormal, col = "red", lwd = 2)
lines(fit_llogis, col = "green", lwd = 2)
legend("bottomleft", 
       legend = c("Kaplan-Meier", "Weibull", "Log-normal", "Log-logistic"),
       col = c("black", "blue", "red", "green"), 
       lwd = 2,
       cex = 0.7,
       bty = "n")

## Q-Q plots for Weibull, lognormal & loglogistic
par(mfrow = c(1, 3))

# Weibull residuals
fit_weibull_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, 
                               data = pneumon_clean, dist = "weibull")
resid_weibull <- residuals(fit_weibull_survreg, type = "deviance")
qqnorm(resid_weibull, main = "Q-Q Plot for Weibull AFT Residuals")
qqline(resid_weibull)

# Log-normal residuals
fit_lognormal_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, 
                                 data = pneumon, dist = "lognormal")
resid_lognormal <- residuals(fit_lognormal_survreg, type = "deviance")
qqnorm(resid_lognormal, main = "Q-Q Plot for Log-normal AFT Residuals")
qqline(resid_lognormal)

# Log-logistic residuals
fit_llogis_survreg <- survreg(Surv(agepn, hospital == 1) ~ mthage + bweight + wmonth, 
                              data = pneumon_clean, dist = "loglogistic")
resid_llogis <- residuals(fit_llogis_survreg, type = "deviance")
qqnorm(resid_llogis, main = "Q-Q Plot for Log-logistic AFT Residuals")
qqline(resid_llogis)






##### ----- APPENDIX (incomplete) ----- ####

\newpage 

\section*{\Huge Appendix}

\subsection*{\LARGE Terminologies and definitions}


\subsubsection*{\large Kaplan-Meier estimator}

The standard non parametric estimator of the survival function, proposed by Kaplan and Meier (1958), is called the Product-Limit estimator. This estimator is defined as follows for all values of $t$ in the range where there is data.

$$
  \hat{S}(t) =
  \begin{cases}
1, & \text{if } t < t_1, \\
\displaystyle \prod_{t_i \le t} \left(1 - \frac{d_i}{Y_i}\right), & \text{if } t \geq t_1.
\end{cases}
$$
  
  where $d_i$ is the number of events (hospitalizations) at time $t_i$ and $Y_i$ is the number of individuals at risk at time $t_i$. The Kaplan-Meier estimator is a step function with jumps at the observed event times. The size of these jumps depend not only on the number of events observed at each time $t_i$ but also the pattern of the censored observations prior to $t_i$.

The variance of this estimator is estimated by Greenwood's formula:
$$
\hat{V}[\hat {S} (t)] = (\hat {S} (t))^2 \sum_{t_i \le t} \frac{d_i}{Y_i (Y_i - d_i)}
$$

\subsubsection*{\large Nelson-Aalen estimator}

An estimator of the cumulative hazard rate was first suggested by Nelson (1972) and later rediscovered by Aalen (1978). This estimator, which shall be referred to as Nelson-Aalen estimator of the cumulative hazard, is defined up to the largest observed time on study as follows,

$$
\hat{H}(t) =
\begin{cases}
0, & \text{if } t < t_1, \\
\displaystyle \sum_{t_i \le t} \left(\frac{d_i}{Y_i}\right), & \text{if } t \geq t_1.
\end{cases}
$$
The estimated variance of the Nelson-Aalen estimator is due to Aalen (1978) and is given by,
$$
\hat{\sigma_H}^2 (t) = \sum_{t_i \le t} \frac{d_i}{Y_i ^ 2}
$$

\subsubsection*{\large Cox Proportional Hazard model}

Let $h(t|\textbf{Z})$ be the hazard rate at time $t$ for an individual with risk vector $\textbf{Z}$ and $h_0(t)$ be the baseline hazard function. A semi-parametric model assessing the effects of covariates on the hazard rate, due to Cox (1972) is as follows.
$$
h(t, \textbf{Z}) = h_0(t)c(\beta ^ \prime \textbf{Z}) = h_0(t) \exp(\sum_{k=1}^{p} \beta_k Z_k)
$$

\subsubsection*{\large Accelerated Failure Time (AFT) model}

The AFT model, also known as the log-linear regression model, which assumes covariates accelerate or decelerate the survival time, can be represented as,
$$
Y = \log(T) = \alpha + \textbf{z}^{\prime} \beta + w
$$
where $w$ has a distribution independent of the parameter(s). Note that,
$$
T = (e^{(\alpha + \textbf{z}^{\prime} \beta)}) e^w = (e^{(\alpha + \textbf{z}^{\prime} \beta)}) U
$$
Considering $h_0(.)$ and $S_0(.)$ to be the hazard function and survival function of $U$, we can write,
$$
S(t, \textbf{z}) = \mathbb{P}(T > t, \textbf{z}) = S_0(t e^{-(\alpha + \textbf{z}^{\prime} \beta))})
$$
where $t e^{-(\alpha + \textbf{z}^{\prime} \beta))}$ is the Accelerating Factor. The AFT model could also be represented by,
$$
h(t, \textbf{Z}) = h_0(t e^{-(\alpha + \textbf{z}^{\prime} \beta))}) e^{-(\alpha + \textbf{z}^{\prime} \beta))}
$$

