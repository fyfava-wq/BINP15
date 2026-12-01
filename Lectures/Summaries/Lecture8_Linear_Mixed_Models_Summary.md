# BIOS15 — Lecture 8: Linear Mixed Models

**Course:** Processing and Analysis of Biological Data  
**Chapter:** 7. (Generalized) Linear Mixed Models (GLMM)  
**Lecturer:** Øystein H. Opedal, Department of Biology, Lund University  
**Lecture notes date:** 29 November 2026

## 1. Linear models and mixed models

A linear model describes how a set of predictors relates to a response:

```math
y_i = \beta_0 + \sum_j \beta_j x_{ij} + \varepsilon_i,
\qquad \varepsilon \sim N(0,\sigma^2)
```

The residuals are assumed to follow a normal distribution.

A **linear mixed model (LMM)** extends the linear model by including both fixed and random effects:

```math
y = X\beta + Z\mu + \varepsilon
```

- **Fixed effects** are predictors for which we are interested in their effects on the response (for example, experimental treatments).
- **Random effects** are grouping variables for which we are mainly interested in the variance among their levels, rather than estimating a separate mean effect for every level.

Random effects are often used to account for non-independence caused by hierarchical or repeated-measures sampling, such as several measurements from the same individual or plots nested within forest patches.

## 2. Pseudoreplication and dependence

Treating non-independent observations as if they were independent replicates artificially inflates the degrees of freedom. This is called **pseudoreplication**.

For example, if several measurements are taken from each individual, the observations from one individual are likely to be more similar to each other than to observations from other individuals. Including individual identity as a random effect accounts for this grouping.

Random effects are not only a correction for dependence. They can also be used to estimate biologically interesting variance components, such as variation among populations, families, individuals or sites.

## 3. Fixed or random effect?

The same variable can be fixed or random depending on the aim of the analysis.

| Fixed effect | Random effect |
|:--|:--|
| Interested in specific chosen levels or their effects | Interested in variation among levels |
| Levels are treated as the entire set of interest | Levels are treated as a sample from a broader population |
| Estimates a coefficient for each level (relative to a reference, for factors) | Estimates a variance component |

The lecture gives factors with roughly six (or four) or more levels as a rule of thumb for considering random effects, but the analysis aim is the important distinction. A factor with few levels is not automatically fixed, nor is a factor with many levels automatically random.

Examples discussed in the lecture datasets include host plant and mother ID (caterpillars), species (bird allometry), population and patch (blossom measurements), and study site or sampling unit (bee distribution).

## 4. Variance component analysis

A random-effects model can partition variation among hierarchical levels.

For a simple model with a random group intercept and residual variation:

```math
y_i = \beta_0 + u_{\mathrm{group}(i)} + \varepsilon_i
```

The total variance is partitioned into:

```math
\sigma^2_{\mathrm{total}} =
\sigma^2_{\mathrm{group}}+\sigma^2_{\mathrm{residual}}
```

The proportion of variance among groups is:

```math
\frac{\sigma^2_{\mathrm{group}}}
{\sigma^2_{\mathrm{group}}+\sigma^2_{\mathrm{residual}}}
```

The remaining proportion is residual (within-group) variance in this simple two-level model.

**Use variances, not standard deviations, when adding or partitioning variance.** Standard deviations are the square roots of variances and are not additive.

### Lecture example

The notes simulate 200 observations across 10 groups, then fit an intercept-only random-effects model:

```r
library(glmmTMB)

m <- glmmTMB(y ~ 1 + (1|groupID), data = data)
summary(m)
```

The example estimates group variance as 9.205 and residual variance as 11.869. Thus, approximately 43.7% of the total variance is among groups and 56.3% is residual/within groups.

The notes also show how to extract variances from `VarCorr()`:

```r
VarAmongGroups <- attr(VarCorr(m)$cond$groupID, "stddev")^2
VarWithinGroups <- attr(VarCorr(m)$cond, "sc")^2

VarAmongGroups / (VarAmongGroups + VarWithinGroups) * 100
```

The notes discuss scaling variances by the squared trait mean to obtain squared coefficients of variation ($CV^2$), which retain the additivity of variance components while making them unitless.

## 5. Random-intercept models

A random-intercept model allows the intercept to vary among groups while keeping the fixed-effect slope shared:

```r
m <- glmmTMB(y ~ x1 + (1|groupID), data = data)
summary(m)
```

The term `(1|groupID)` specifies a random intercept for each group. The `1` represents the intercept; this model does not include random slopes.

A large random-intercept variance means that group means (or baseline response levels) vary substantially. Including random intercepts accounts for group-level differences when estimating the fixed relationship between a predictor and the response.

The lecture explains that group-specific estimates are called **best linear unbiased predictors (BLUPs)**. They can be extracted using `coef(m)` and used to plot group-specific fitted lines. Predictions for a particular group can be made with `predict()` and `re.form = NULL`.

The notes also ask students to fit a naïve linear model to the same data and compare it with the mixed model.

## 6. Marginal and conditional $R^2$

The `r.squaredGLMM()` function from **MuMIn** returns two measures:

- **Marginal $R^2$ ($R^2_m$)**: variance explained by fixed effects only.
- **Conditional $R^2$ ($R^2_c$)**: variance explained by fixed and random effects together.

```r
library(MuMIn)
r.squaredGLMM(m)
```

A large difference between conditional and marginal $R^2$ indicates that the random effects account for a substantial part of the explained variation. A high conditional $R^2$ does not by itself mean that the fixed predictor has a strong effect.

## 7. Nested and crossed random effects

**Nested random effects** have a hierarchical structure: each level of the lower-level factor occurs within only one level of the higher-level factor. For example, individuals belong to families, and each individual belongs to one family.

The lecture syntax is:

```r
(1|family/individual)
```

This allows variance components for families, individuals within families, and residual variation within individuals.

**Crossed random effects** do not have this one-way nesting structure. For example, the same plots are surveyed in several years, and each year includes several plots. The syntax is:

```r
(1|plot) + (1|year)
```

In a crossed design, residual variance represents unexplained variation; it cannot be interpreted directly as variation within plots or within years.

The blossom example in the notes uses population and patch nested within population:

```r
dat$pop <- as.factor(dat$pop)
dat$patch <- as.factor(paste(dat$pop, dat$patch, "_"))

m <- glmmTMB(UBW ~ 1 + (1|pop/patch), data = dat)
```

## 8. Generalized linear mixed models (GLMMs)

Generalized linear mixed models extend mixed models to other error distributions and link functions, as GLMs extend linear models. The notes mention binomial, Poisson and negative-binomial errors, and the `glmmTMB` and `lme4` packages.

### Bee distribution example

The *Eulaema nigrita* bee data contain sampling units (sites) belonging to 72 study areas. Study area (`SA`) is included as a random effect to account for spatial grouping:

```r
dat <- read.csv("datasets/Eulaema.csv")
dat$SA <- as.factor(dat$SA)

m <- glmmTMB(
  Eulaema_nigrita ~ MAP + (1|SA),
  family = "nbinom2",
  data = dat
)
summary(m)
```

The lecture example uses a negative-binomial model with a log link and a random intercept for study area.

## 9. Extending the linear predictor: polynomials, interactions and offsets

The linear predictor in regression models, GLMs and mixed models can include more complex terms. The lecture recommends considering these when they represent a parameter of interest or a biological hypothesis, rather than adding them automatically.

### Polynomial terms

A squared predictor can represent a **unimodal** relationship:

```r
I(x^2)
```

For example:

```r
m2 <- glmmTMB(
  Eulaema_nigrita ~ effort + MAP + forest. + I(forest.^2) + lu_het +
    (1|SA),
  family = "nbinom2",
  data = dat
)
```

The lecture compares the model with and without the square term using AIC and describes the support for the more complex model as modest (about 2 AIC units).

### Interactions

An interaction means that the effect of one predictor depends on the value of another predictor. For two continuous predictors, this can produce a “twisted” response surface.

In R:
- `x1 * x2` includes both main effects and their interaction.
- `x1:x2` includes only the interaction term.

The lecture's bee example compares models with and without an interaction and describes the support for the interaction as weak.

### Offsets

An **offset** accounts for a nuisance variable with a known coefficient of 1, such as sampling effort or exposure time. It shifts the baseline of the model while leaving the estimated slope of the other predictor unchanged.

For count data with a log link, an offset is often specified as `offset(log(effort))` when effort is an exposure measure.

## 10. Baseline models and nested null models

A null model does not have to be an intercept-only model. It can include baseline or nuisance predictors, such as sampling effort and random effects, while omitting the focal predictor or hypothesis being tested.

The lecture compares a baseline model with a more complex model using AIC. The example shows strong support for adding the focal predictors, without needing to interpret every individual coefficient as a separate significance test.

## Key takeaways

- Mixed models combine fixed effects with random effects.
- Random effects account for grouped/non-independent data and estimate variation among group levels.
- Ignoring non-independence can cause pseudoreplication and inflated degrees of freedom.
- The choice between fixed and random effects depends on the research aim.
- Variance components are additive; use variances, not standard deviations.
- Random intercepts allow group-specific baselines while sharing fixed-effect slopes.
- Marginal $R^2$ describes fixed effects; conditional $R^2$ describes fixed and random effects together.
- Nested and crossed random effects represent different sampling structures.
- GLMMs allow non-Gaussian response distributions, including Poisson, binomial and negative binomial.
- Polynomials, interactions and offsets should represent a biological hypothesis or a parameter of interest.
- A null/baseline model may include nuisance predictors and random effects.

## References

- Opedal, Ø. H. (2026). *Processing and Analysis of Biological Data: Chapter 7 — (Generalized) Linear Mixed Models (GLMM).* Department of Biology, Lund University, 29 November 2026.
- Opedal, Ø. H. (2026). *Lecture 8 — Linear Mixed Models.* BIOS14/BIOS15 course lecture slides.
