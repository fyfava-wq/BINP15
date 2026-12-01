# BIOS15 — Lecture 7: Model selection

**Course:** Processing and Analysis of Biological Data  
**Lecturer:** Øystein H. Opedal, Lund University  
**Lecture date:** 25 November 2026

## 1. Confirmatory and exploratory analyses

A **confirmatory analysis** starts with a predefined biological hypothesis and model structure. The model is generally kept fixed, and the parameter estimates and their uncertainty are interpreted.

An **exploratory analysis** may have many candidate predictors and several plausible biological explanations. Model selection can be used to compare a biologically motivated set of competing hypotheses.

A useful intermediate strategy is to formulate candidate models in advance, often including a **null model** (intercept only). Automatically deleting terms until every remaining P-value is significant can disconnect the analysis from the biological question and relies on repeated significance testing.

## 2. Akaike Information Criterion (AIC)

Information criteria balance goodness of fit against model complexity. AIC is:

```math
\mathrm{AIC}=-2\ln(\hat L)+2k
```

where $\hat L$ is the maximized likelihood and $k$ is the number of free parameters. Lower AIC means higher rank among the candidate models considered.

A more complex model often has a better raw fit, but the additional parameter penalty means it will not necessarily have a lower AIC. An added predictor must improve the likelihood enough to compensate for the penalty.

AIC does not establish that the highest-ranked model is the true model.

## 3. Comparing candidate models

Candidate models should be biologically interpretable and represent plausible hypotheses. They must be fitted to the **same observations** for their AIC values to be directly comparable. If missing values mean different models use different rows, remove observations with missing values in the relevant predictors before fitting the candidate models (for example, with `na.omit()`).

AIC cannot discover an important hypothesis that is absent from the candidate set. Model selection is only as useful as the hypotheses being compared.

## 4. Delta AIC and Akaike weights

The difference from the minimum AIC is:

```math
\Delta_i=\mathrm{AIC}_i-\mathrm{AIC}_{\min}
```

The best-ranked model has delta AIC of zero. Akaike weights quantify relative support within the candidate set:

```math
w_i=\frac{\exp(-\frac{1}{2}\Delta_i)}
{\sum_{r=1}^{R}\exp(-\frac{1}{2}\Delta_r)}
```

Weights sum to 1. They are not probabilities that the models are true; they describe relative support within the specific candidate set. The lecture discusses a traditional rule of thumb around a 2-unit AIC difference, but cautions against treating this as a significance threshold.

## 5. AICc for smaller datasets

For smaller datasets, standard AIC can favour overly complex models. The finite-sample corrected criterion is:

```math
\mathrm{AICc}=\mathrm{AIC}+\frac{2k(k+1)}{n-k-1}
```

where $n$ is sample size and $k$ is the number of estimated parameters. The lecture's rule of thumb is to use AICc when $n/k<40$, i.e. fewer than 40 data points per estimated parameter.

## 6. Reproducing the lecture's AIC example in R

```r
set.seed(12)
x1 <- rnorm(200, 10, 3)
group <- as.factor(sample(c("A", "B"), 200, replace = TRUE))
y <- 0.5 * x1 + rnorm(200, 0, 4)
y[group == "A"] <- y[group == "A"] +
  rnorm(length(y[group == "A"]), 2, 1)

m1 <- lm(y ~ x1 * group)
m2 <- lm(y ~ x1 + group)
m3 <- lm(y ~ x1)
m4 <- lm(y ~ group)
m5 <- lm(y ~ 1)

mlist <- list(m1, m2, m3, m4, m5)
AICTab <- AIC(m1, m2, m3, m4, m5)
AICTab$logLik <- unlist(lapply(mlist, logLik))
AICTab <- AICTab[order(AICTab$AIC), ]
AICTab$delta <- round(AICTab$AIC - min(AICTab$AIC), 2)
lh <- exp(-0.5 * AICTab$delta)
AICTab$weight <- round(lh / sum(lh), 2)
AICTab
```

In the lecture example, `m2` (`y ~ x1 + group`) has the lowest AIC and the highest weight (0.69). The more complex interaction model has a better raw likelihood, but its additional parameter is not sufficiently justified by the improvement in fit.

## 7. Model selection in mixed models

Model selection can involve both fixed and random effects. The lecture recommends considering these structures separately: select the random-effects structure while keeping fixed effects constant, then select fixed effects while keeping the chosen random structure constant.

For comparing models with different **fixed effects**, fit using maximum likelihood (ML), not restricted maximum likelihood (REML). In `lme4`, use `REML = FALSE`; `glmmTMB` uses ML by default. After selecting the fixed-effects structure, refit the selected model with REML to obtain parameter estimates. For comparing random-effects structures with fixed effects held constant, either ML or REML can be used; REML is sometimes recommended.

## 8. Course exercise: *Eulaema nigrita*

The lecture asks students to return to the *Eulaema nigrita* dataset from the GLM exercise, formulate competing biological hypotheses using available predictors and knowledge of the species and region, perform AIC selection, include a null model, rank support, and interpret the results biologically and statistically.

The lecture describes *Eulaema nigrita* as a widespread, relatively generalist orchid bee and highlights fragmentation of the Brazilian Atlantic Forest as relevant ecological context.

Example workflow (candidate models below are illustrative only; justify your own models biologically):

```r
dat <- read.csv("Eulaema.csv")

vars <- c("Eulaema_nigrita", "effort", "altitude", "MAT",
          "MAP", "Tseason", "Pseason", "forest.", "lu_het")
dat_model <- na.omit(dat[, vars])

m1 <- glm(Eulaema_nigrita ~ effort + forest.,
          family = poisson, data = dat_model)
m2 <- glm(Eulaema_nigrita ~ effort + MAT + MAP,
          family = poisson, data = dat_model)
m3 <- glm(Eulaema_nigrita ~ effort + forest. + lu_het,
          family = poisson, data = dat_model)
m_null <- glm(Eulaema_nigrita ~ 1,
              family = poisson, data = dat_model)

AIC(m1, m2, m3, m_null)
```

Check count-model fit, including overdispersion, before interpreting a Poisson model. If another count distribution is more appropriate, fit comparable candidate models using the same observations and framework.

## 9. Reporting

A report should explain why model selection is appropriate, describe the biological hypotheses represented by the candidate models, show AIC, delta AIC and weights in a clearly labelled table, and interpret relative support without claiming certainty. Parameter estimates and uncertainty remain essential after model selection.

## Key takeaways

- Confirmatory analyses generally use a predefined model; exploratory analyses may compare candidate models.
- AIC trades fit against complexity: $\mathrm{AIC}=-2\ln(\hat L)+2k$.
- Lower AIC means higher rank within the candidate set.
- Delta AIC measures distance from the minimum; weights describe relative support within the candidate set.
- Compare models fitted to the same observations.
- Consider AICc when $n/k<40$.
- Candidate models must be biologically motivated and interpretable.
- For fixed-effect comparisons in mixed models, use ML; refit the selected model with REML for parameter estimation.

## References

- Opedal, Ø. H. (2026). *Processing and Analysis of Biological Data: Lecture 7 — Model selection*. BIOS15, Lund University, 25 November 2026.
- Opedal, Ø. H. (2026). *Processing and Analysis of Biological Data: Model selection*. BIOS15 lecture notes.
