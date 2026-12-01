library(readr)
library(MASS)
library(car)
#install.packages("MuMIn")
library(MuMIn)
library(ggplot2)
library(patchwork)
#install.packages("glmmTMB")
library(glmmTMB)
theme_set(theme_minimal())

dat <- read_csv("Lectures/Supplementary/Eulaema.csv")
names(dat)
names(dat)[names(dat) == "forest."] <- "forest"
dat$method <- factor(dat$method)

# standardize continuous predictors
vars <- c("MAT", "MAP", "Tseason", "Pseason", "forest", "lu_het")
for (v in vars) dat[[paste0("z_", v)]] <- as.numeric(scale(dat[[v]]))

# summary
nrow(dat)
length(unique(dat$SA))
table(table(dat$SA))
table(dat$method)

# distribution of response
y <- dat$Eulaema_nigrita
sum(y == 0)
mean(y)
var(y)
summary(y)

d_y <- data.frame(value = c(y, log(y + 1)),
                  scale = rep(c("Abundance", "log(Abundance + 1)"), each = length(y)))
ggplot(d_y, aes(value)) +
  geom_histogram(bins = 20, fill = "pink", colour = "black") +
  facet_wrap(~scale, scales = "free") +
  labs(x = NULL, y = "Frequency")

# abundance by sampling method
tapply(y, dat$method, mean)
tapply(y, dat$method, var)
ggplot(dat, aes(method, log(Eulaema_nigrita + 1))) +
  geom_boxplot() +
  labs(x = "Method", y = "log(Abundance + 1)")

# ranges and correlations
summary(dat[, c(vars, "effort")])
round(cor(dat[, vars]), 2)
pairs(dat[, vars], pch = 16, col = "purple")

# model fitting
# check for overdispersion
m_pois <- glm(Eulaema_nigrita ~ effort + method + z_MAT + z_MAP + z_Tseason +
                z_Pseason + z_forest + z_lu_het,
              family = "poisson", data = dat)
# ratio of residual deviance
deviance(m_pois) / df.residual(m_pois)
sum(residuals(m_pois, type = "pearson")^2) / df.residual(m_pois)

# negative binomial model
m_nb <- glm.nb(Eulaema_nigrita ~ effort + method + z_MAT + z_MAP + z_Tseason +
                 z_Pseason + z_forest + z_lu_het,
               data = dat)
summary(m_nb)

# model fit?
AIC(m_pois, m_nb)
sum(residuals(m_nb, type = "pearson")^2) / df.residual(m_nb)

# collinearity among predictors
vif(m_nb)

# nodel diagnostics
d_res <- data.frame(fitted = log(fitted(m_nb)),
                    pearson = residuals(m_nb, type = "pearson"),
                    deviance = residuals(m_nb, type = "deviance"))
p1 <- ggplot(d_res, aes(fitted, pearson)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = 2) +
  labs(x = "log(Fitted values)", y = "Pearson residuals")
p2 <- ggplot(d_res, aes(sample = deviance)) +
  geom_qq() + geom_qq_line() +
  labs(x = "Theoretical quantiles", y = "Deviance residuals")
p1 + p2

# independence
dat$res <- residuals(m_nb, type = "pearson")
anova(lm(res ~ SA, data = dat))

# the residuals differ among study areas, so the same model is refitted with study area as
# a random intercept, to check that the conclusions hold when this clustering is accounted for
m_mm <- glmmTMB(Eulaema_nigrita ~ effort + method + z_MAT + z_MAP + z_Tseason +
                  z_Pseason + z_forest + z_lu_het + (1 | SA),
                family = nbinom2, data = dat)
summary(m_mm)

# likelihood ratio tests
drop1(m_nb, test = "Chisq")

# effort slope: a slope of 1 would mean abundance is proportional to sampling time
ci <- confint(m_nb)
ci["effort", ]

# R2
1 - m_nb$deviance / m_nb$null.deviance
try(r.squaredGLMM(m_nb))

# parameter table
cf <- summary(m_nb)$coefficients
tab <- data.frame(Estimate = cf[, 1],
                  SE       = cf[, 2],
                  z        = cf[, 3],
                  p        = cf[, 4],
                  IRR      = exp(cf[, 1]),
                  IRR_low  = exp(ci[, 1]),
                  IRR_high = exp(ci[, 2]))
tab$Percent_change <- (tab$IRR - 1) * 100
round(tab, 3)
write.csv(round(tab, 3), "coefficient_table.csv")

# effect sizes
pred_rows <- paste0("z_", vars)
ci_mm_all <- confint(m_mm)
ci_mm_names <- sub("^cond\\.", "", rownames(ci_mm_all))
ci_mm_idx <- match(pred_rows, ci_mm_names)
if (anyNA(ci_mm_idx)) {
  stop("Could not match GLMM confidence intervals for: ",
       paste(pred_rows[is.na(ci_mm_idx)], collapse = ", "))
}
ci_mm <- ci_mm_all[ci_mm_idx, , drop = FALSE]
eff <- rbind(
  data.frame(model = "GLM", predictor = vars, IRR = tab[pred_rows, "IRR"],
             low = tab[pred_rows, "IRR_low"], high = tab[pred_rows, "IRR_high"]),
  data.frame(model = "GLMM (study area)", predictor = vars, IRR = exp(ci_mm[, "Estimate"]),
             low = exp(ci_mm[, "2.5 %"]), high = exp(ci_mm[, "97.5 %"])))
labs <- c(MAT = "Temperature (MAT)", MAP = "Precipitation (MAP)", Tseason = "Temp. seasonality",
          Pseason = "Precip. seasonality", forest = "Forest cover", lu_het = "Land-use heterogeneity")
eff$predictor <- factor(eff$predictor, levels = rev(vars), labels = rev(labs[vars]))
eff$type <- ifelse(eff$predictor %in% labs[c("forest", "lu_het")], "Land use", "Climate")

ggplot(eff, aes(IRR, predictor, colour = type, shape = model)) +
  geom_pointrange(aes(xmin = low, xmax = high), position = position_dodge(width = 0.5)) +
  geom_vline(xintercept = 1, linetype = 2) +
  scale_x_log10() +
  scale_colour_manual(values = c(Climate = "purple", "Land use" = "gold")) +
  labs(x = "Incidence rate ratio per SD (log scale)", y = NULL, colour = NULL, shape = NULL)

# predicted abundance along each predictor
predict_one <- function(v) {
  x_seq <- seq(min(dat[[v]]), max(dat[[v]]), length.out = 100)
  newd <- data.frame(effort = mean(dat$effort),
                     method = factor("Net", levels = levels(dat$method)),
                     matrix(0, 100, length(vars), dimnames = list(NULL, pred_rows)))
  newd[[paste0("z_", v)]] <- (x_seq - mean(dat[[v]])) / sd(dat[[v]])
  p <- predict(m_nb, newdata = newd, type = "link", se.fit = TRUE)
  data.frame(predictor = v, x = x_seq, fit = exp(p$fit),
             lo = exp(p$fit - 1.96 * p$se.fit), hi = exp(p$fit + 1.96 * p$se.fit))
}
pred <- do.call(rbind, lapply(vars, predict_one))
raw <- do.call(rbind, lapply(vars, function(v) data.frame(predictor = v, x = dat[[v]], y = y)))

strip_labs <- c(MAT = "MAT (degrees C x 10)", MAP = "MAP (mm)", Tseason = "Temperature seasonality",
                Pseason = "Precipitation seasonality (CV, %)", forest = "Forest cover (proportion)",
                lu_het = "Land-use heterogeneity")
pred$predictor <- factor(pred$predictor, levels = vars, labels = strip_labs[vars])
raw$predictor <- factor(raw$predictor, levels = vars, labels = strip_labs[vars])

ggplot() +
  geom_point(data = raw[raw$y > 0, ], aes(x, y), colour = "grey") +
  geom_ribbon(data = pred, aes(x, ymin = lo, ymax = hi), fill = "gold", alpha = 0.75) +
  geom_line(data = pred, aes(x, fit), linewidth = 0.8) +
  facet_wrap(~predictor, scales = "free_x") +
  scale_y_log10() +
  labs(x = NULL, y = "Abundance (log scale)")
