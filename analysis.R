library(readxl)
library(tidyr)
file_path <- "Data.xlsx"
mridata <- read_excel(file_path)
View(mridata)

# Load required package
library(survival)
library(survminer)
library (dplyr)

# T2 lesions
# Create a survival object
surv_object <- Surv(time = mridata$Timetoevent, event = mridata$Event)
print(surv_object)

# Compare survival curve by T2 lesions on re-baseline scan
km_fit_T2lesions <- survfit (surv_object ~ RBnewT2lesions, data = mridata)

# Plot survival curve with risk table
ggsurvplot(
  km_fit_T2lesions,
  data = mridata,
  risk.table = TRUE,
  risk.table.col = "strata",
  risk.table.y.text = FALSE,
  mark.time = TRUE,
  palette = c("blue", "red"),
  linetype = 1,              
  size = 1,               
  xlab = "Time from re-baseline scan (years)",
  ylab = "Probability of remaining relapse-free",
  title = "Kaplan-Meier Curve by T2 Lesions",
  legend.title = "",
  legend.labs = c("No new T2 lesions", "New T2 lesion on re-baseline scan"))

# Fit Cox model for RB_new_T2_lesions adjusted for sex, age and DMT class
cox_model <- coxph(surv_object ~ RBnewT2lesions + sex + ageatdmt + DMTclass,
                   data = mridata)
# Output full model summary
summary(cox_model)


# Gd-enhancing lesions
#Fix NAs
mridata2 <- mridata %>%
  mutate(Rbenhancing = na_if(Rbenhancing, "NA"))

# Check how many NAs are in 'Gd-enhancing lesion' variable
sum(is.na(mridata2$Rbenhancing))

# Exclude NAs from the grouping variable (i.e. Rbenhancing)
mridata_Gdonly <- subset(mridata2, !is.na(Rbenhancing))
sum(is.na(mridata_Gdonly$Rbenhancing))

# Create a survival object
surv_object_Gd <- Surv(time = mridata_Gdonly$Timetoevent, event = mridata_Gdonly$Event)

# Compare survival curve by Gd-enhancing lesions on re-baseline scan
km_fit_Gdlesions <- survfit (surv_object_Gd ~ Rbenhancing, data = mridata_Gdonly)


# Plot survival curve with risk table
ggsurvplot(
  km_fit_Gdlesions,
  data = mridata_Gdonly,
  risk.table = TRUE,
  risk.table.col = "strata",
  risk.table.y.text = FALSE,
  mark.time = TRUE,
  palette = c("blue", "red"),
  linetype = 1,              
  size = 1,               
  xlab = "Time from re-baseline scan (years)",
  ylab = "Probability of remaining relapse-free",
  title = "Kaplan-Meier Curve by Gd-enhancing Lesions",
  legend.title = "",
  legend.labs = c("No Gadolinium-enhancing lesions", "Gadolinium-enhancing lesion(s) on re-baseline scan"))
  
# Fit Cox model for Rbenhancing adjusted for sex, age and DMT class               
cox_model <- coxph(surv_object_Gd ~ Rbenhancing + sex + ageatdmt + DMTclass,
                   data = mridata_Gdonly)
# Output full model summary
summary(cox_model)
