# BIOS15 — GLM II: Poisson and Negative-Binomial Regression

**Course:** Processing and Analysis of Biological Data  
**Lecture:** Lecture 6 — GLM II: Poisson regression  
**Main source:** Opedal, Ø. H. (2026), BIOS15 Lecture 6 slides, *GLM II: Poisson regression*  
**Additional reading:** O’Hara, R. B. & Kotze, D. J. (2010), *Do not log-transform count data*

---

## 1. Generalized linear models

A generalized linear model (GLM) extends the familiar linear model by allowing response variables to follow distributions other than the normal distribution.

A GLM connects the expected response to a linear predictor through a link function:

```math
\eta = \beta_0 + \sum_j \beta_j x_j
```

```math
\mu = g^{-1}(\eta)
```

where:

- $\eta$ is the linear predictor.
- $\beta_0$ is the intercept.
- $\beta_j$ are model coefficients.
- $x_j$ are explanatory variables.
- $g$ is the link function.
- $\mu$ is the expected response.

The error distribution and link function should be appropriate for the response data.

| Type of response | Model introduced in the course |
|---|---|
| Continuous response | Gaussian linear model |
| Binary/proportional data | Logistic regression (binomial GLM) |
| Count data | Poisson GLM |
| Overdispersed count data | Negative-binomial GLM |

## 2. Count data and the Poisson distribution

Count data describe the number of occurrences of something, for example:

- Number of individuals in a sample.
- Number of species in a plot.
- Number of offspring.
- Number of pollen grains on a stigma.
- Number of pollinator visits.

Counts are non-negative whole numbers (0, 1, 2, ...). They are often skewed, especially when the expected count is small.

The Poisson distribution has one parameter, $\lambda$, which determines both the mean and the variance:

```math
E(X)=\lambda
\qquad
\operatorname{Var}(X)=\lambda
```

As $\lambda$ increases, the distribution becomes less skewed and approaches a normal distribution. At low values of $\lambda$, it is strongly right-skewed.

### Why the Poisson assumption matters

The equality of mean and variance is an assumption of the Poisson distribution. If the observed variance is substantially greater than the mean, the data may be overdispersed relative to a Poisson model.

## 3. Poisson regression

A GLM with Poisson errors is called a **Poisson regression**. It uses the natural logarithm as the link function and the exponential function as the inverse link:

```math
\log(\mu)=\eta
```

```math
\mu=\exp(\eta)
```

For one continuous predictor:

```math
\log(\mu)=\beta_0+\beta_1x
```

or equivalently:

```math
\mu=\exp(\beta_0+\beta_1x)
```

The expected count $\mu$ cannot be negative, because the exponential function is always positive. Observed counts can still be zero.

In R:

```r
m_pois <- glm(count ~ x,
              family = "poisson",
              data = df)

summary(m_pois)
```

The response variable must contain whole-number counts.

### Linear on the link scale, curved on the response scale

The relationship between $x$ and $\log(\mu)$ is linear. After applying the inverse link, the relationship between $x$ and the expected count $\mu$ is exponential and therefore curved.

A positive slope produces an increasing expected count, but not a constant additive increase.

## 4. Interpreting Poisson regression coefficients

Poisson-regression coefficients are reported on the log scale.

For:

```math
\log(\mu)=\beta_0+\beta_1x
```

a one-unit increase in $x$ changes the log expected count by $\beta_1$.

Exponentiating the slope gives the multiplicative change in expected count:

```math
\exp(\beta_1)
```

The proportional change is:

```math
\left[\exp(\beta_1)-1\right]\times 100\%
```

For example, if $\beta_1=0.17$:

```math
\exp(0.17)\approx 1.185
```

The expected count is multiplied by approximately 1.185, corresponding to an increase of about 18.5% per one-unit increase in $x$.

This is a proportional effect, not a constant additive increase. The absolute increase depends on the starting expected count.

### Example from the worksheet

For:

```math
\log(\mu)=0.4+0.20x
```

a one-unit increase in $x$ multiplies the expected count by:

```math
\exp(0.20)\approx 1.22
```

This is approximately a 22% increase in expected count per unit increase in $x$.

## 5. Model fit and deviance

The deviance measures how far the fitted model is from a saturated (perfectly fitting) model. It can be used when evaluating model fit and comparing models.

The lecture notes that ordinary Gaussian $R^2$ is not valid for Poisson regression. There are different pseudo-$R^2$ measures, but they are not all defined in the same way.

For a Poisson GLM, the summary output includes:

- Null deviance and its degrees of freedom.
- Residual deviance and its degrees of freedom.
- Parameter estimates and standard errors.
- AIC.

Do not interpret the Poisson coefficient as a change in raw count. Interpret the exponentiated coefficient as a multiplicative/proportional effect.

## 6. Overdispersion

**Overdispersion** occurs when the variance increases disproportionately relative to the mean, so that the observed variation is greater than expected under the assumed Poisson distribution.

Biological count data may be overdispersed because individuals or events are clumped: some samples contain many observations while others contain few or none.

The lecture suggests checking whether the residual deviance is much higher than the residual degrees of freedom:

```math
\frac{\text{Residual deviance}}{\text{Residual degrees of freedom}}
```

A ratio substantially greater than one can indicate overdispersion. This is a diagnostic indication, not a universal formal cutoff.

If strong overdispersion is ignored, the Poisson model may underestimate uncertainty and produce unreliable standard errors and tests.

## 7. Negative-binomial regression

When count data are overdispersed relative to the Poisson assumption, the course introduces the **negative-binomial model**.

It retains the log link but allows the variance to increase more rapidly than the mean. In the parameterisation discussed by O’Hara and Kotze (2010):

```math
\operatorname{Var}(Y)=\mu+\frac{\mu^2}{h}
```

where $h$ is an additional dispersion parameter. This allows variance to exceed the mean.

The Poisson model is a special limiting case as the extra dispersion diminishes.

In R, the `glm.nb()` function from the `MASS` package fits a negative-binomial GLM:

```r
library(MASS)

m_nb <- glm.nb(count ~ x, data = df)
summary(m_nb)
```

The negative-binomial model uses a log link by default. Therefore, the slope is interpreted in the same multiplicative way as a Poisson-regression slope:

```math
\exp(\beta_1)
```

The key difference is the assumed relationship between the mean and variance, not the basic interpretation of the log-scale slope.

### Choosing between Poisson and negative binomial

1. Fit a Poisson model when the response is count data.
2. Examine the fit and check for overdispersion.
3. If there is substantial overdispersion, consider a negative-binomial model.
4. Compare model fit and interpret the estimates on the response scale.

A large number of zeros does not, by itself, prove that a negative-binomial model is appropriate or that a zero-inflated model is needed. The model should reflect the process generating the counts and the observed variation.

## 8. Why not log-transform count data?

O’Hara and Kotze (2010) argue that count data should generally be modelled with distributions designed for counts, rather than log-transforming counts and applying ordinary parametric methods.

Problems with log-transforming counts include:

- $\log(0)$ is undefined.
- Adding a constant (often 1) to every count before transformation is arbitrary and can affect the model.
- Transformations can perform poorly, particularly when mean counts are low and variation is high.
- Models fitted to transformed data can produce impossible predictions, such as negative counts.

Their simulation study found that quasi-Poisson and negative-binomial models performed well, while transformations often performed poorly except under some conditions (low dispersion and large mean counts).

**Main recommendation:** analyse count responses using Poisson or negative-binomial models, as appropriate, rather than automatically log-transforming the counts.

## 9. Course dataset: bee abundance

The uploaded `Eulaema.csv` dataset contains observations of the abundance of the bee species *Eulaema nigrita* and environmental/sampling variables.

The file has 178 rows and 12 columns:

| Variable | Description supported by the lecture/data |
|---|---|
| `Eulaema_nigrita` | Count of *Eulaema nigrita* |
| `SA` | Site name |
| `SU` | Sampling-unit identifier |
| `method` | Sampling method |
| `effort` | Sampling effort; the lecture describes this as log number of sampling hours |
| `altitude` | Altitude |
| `MAT` | Mean annual temperature (degrees Celsius × 10) |
| `MAP` | Mean annual precipitation (mm) |
| `Tseason` | Temperature seasonality (100 × standard deviation of monthly temperature) |
| `Pseason` | Precipitation seasonality (coefficient of variation of monthly precipitation, × 100) |
| `forest.` | Proportion of forest cover |
| `lu_het` | Land-use heterogeneity, measured as Shannon diversity of local land-use classes |

The lecture describes the exercise as using a GLM to explain the distribution patterns of *Eulaema nigrita*, considering climate, land use, and sampling-related variables.

Example starting point:

```r
dat <- read.csv("Eulaema.csv")

names(dat)
head(dat)

m_pois <- glm(
  Eulaema_nigrita ~ effort + altitude + MAT,
  family = "poisson",
  data = dat
)

summary(m_pois)
```

The lecture's example starts with effort, altitude, and mean annual temperature. It is a starting model, not a claim that these are the only relevant predictors or the final best model.

After fitting the Poisson model, inspect residual deviance relative to residual degrees of freedom. If there is substantial overdispersion, fit and assess a negative-binomial model:

```r
library(MASS)

m_nb <- glm.nb(
  Eulaema_nigrita ~ effort + altitude + MAT,
  data = dat
)

summary(m_nb)
```

Interpret the effects in biological terms and present estimates and figures with clear labels and units.

## 10. Writing and presenting regression results

The lecture slides also give general advice for regression reports:

- Write in the style of a scientific paper.
- State the biological question and prediction.
- Describe what the model was fitted to assess.
- Focus on the aim of the analysis before technical details.
- Start Results with summary statistics and patterns of variation.
- Explain findings in biological terms and quantify the patterns.
- Avoid copying raw R output into the report.
- Include units in figures, tables, and text.
- Explain model parameters and figure elements.
- Put figure legends below figures and table headers above tables.

For example, instead of saying that a coefficient is 0.17, explain that the expected count increased by approximately 18.5% per unit increase in the predictor.

## 11. Quick R reference

```r
# Read the data
dat <- read.csv("Eulaema.csv")

# Explore
names(dat)
head(dat)
summary(dat)

# Poisson GLM
m_pois <- glm(count ~ x,
              family = "poisson",
              data = dat)
summary(m_pois)

# Residual deviance / residual degrees of freedom
deviance(m_pois) / df.residual(m_pois)

# Negative-binomial GLM
library(MASS)
m_nb <- glm.nb(count ~ x, data = dat)
summary(m_nb)

# Predicted counts (response scale)
predict(m_pois,
        newdata = data.frame(x = x_new),
        type = "response")

# Multiplicative effect of a one-unit increase in x
exp(coef(m_pois)["x"])

# Percentage change per one-unit increase in x
(exp(coef(m_pois)["x"]) - 1) * 100
```

Replace `count`, `x`, and `x_new` with the relevant variable names in your dataset.

## 12. Key takeaways

- Count data are non-negative whole numbers.
- The Poisson distribution assumes that mean and variance are equal.
- Poisson regression uses a log link; the inverse link is exponential.
- The relationship is linear on the log scale and curved on the expected-count scale.
- Exponentiating a slope gives the multiplicative change in expected count per unit increase in the predictor.
- Overdispersion means that variation is greater than expected under the Poisson model.
- Residual deviance much greater than residual degrees of freedom can indicate overdispersion.
- Negative-binomial regression retains the log link but allows a more flexible mean–variance relationship.
- Do not automatically log-transform count data; use a count model suited to the data.

## References

- Opedal, Ø. H. (2026). *Processing and Analysis of Biological Data: Lecture 6. GLM II: Poisson regression.* BIOS15, Lund University.
- O’Hara, R. B. & Kotze, D. J. (2010). Do not log-transform count data. *Methods in Ecology and Evolution*, 1, 118–122. https://doi.org/10.1111/j.2041-210X.2010.00021.x

**Source note:** The statistical content follows the uploaded Lecture 6 slides and O’Hara & Kotze (2010). The bee dataset variable names and dimensions were checked against the uploaded `Eulaema.csv`. Code examples follow the course's R syntax.
