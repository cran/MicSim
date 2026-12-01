## ----setup, include=FALSE-----------------------------------------------------
# The code needs the suggested packages dplyr, tidyr and ggplot2; without
# them, the vignette is built without running it.
knitr::opts_chunk$set(
  echo = TRUE,
  error = FALSE,
  eval = all(vapply(c("dplyr", "tidyr", "ggplot2"), requireNamespace,
                    logical(1), quietly = TRUE))
)

## ----libraries, warning=FALSE, message=FALSE----------------------------------
# loading libraries
library(MicSim)
library(knitr)
library(dplyr)
library(tidyr)
library(ggplot2)

# Clearing the environment
rm(list = ls())
invisible(gc())

## ----sim frame----------------------------------------------------------------
startDate <- 20180101
endDate   <- 20651231
simHorizon <- c(startDate, endDate)

N <- 1000

minage <- 18
maxage <- 65

## ----sim frame state space----------------------------------------------------
stateSpace <- state_space(
  health    = c("NoMDD", "MDD"),
  education = c("Low", "High"),
  sex       = c("Male", "Female")
)

stateSpace

## ----init states--------------------------------------------------------------
set.seed(1234)

birthDates <- runif(N, min = getInDays(20000101), max = getInDays(20001231))

prev <- c(
  "Low/Male"    = 0.0122,
  "Low/Female"  = 0.0191,
  "High/Male"   = 0.0014,
  "High/Female" = 0.0022
)

initStates <- names(prev) |>
  lapply(function(group) {
    sample(
      x    = paste0(c("MDD/", "NoMDD/"), group),
      prob = c(prev[[group]], 1 - prev[[group]]),
      size = N / 4, replace = TRUE
    )
  }) |>
  unlist()

## ----init pop-----------------------------------------------------------------
initPop <- data.frame(
  ID        = 1:N,
  birthDate = getInDateFormat(birthDates),
  initState = initStates,
  stringsAsFactors = FALSE
)

initPop |>
  head() |>
  kable("pipe", caption = "**Example of what initPop should look like**")

## ----transition rates data----------------------------------------------------
rates <- rates_mdd_groups

rates |>
  head(n = c(6, 8)) |>
  kable("html", caption = "**Annual transition rates by age group (midpoints)**")

## ----transition rates---------------------------------------------------------
# Fit a curve through the age-group estimates and return a function for all ages.
fit_rate_curve <- function(rate, group_age, shape) {
  estimates <- data.frame(age = group_age, rate = rate)

  if (shape == "line") {
    b <- coef(lm(rate ~ age, data = estimates))
    function(age) ifelse(age < 18, 0, b[1] + b[2] * age)
  } else if (shape == "quadratic") {
    b <- coef(lm(rate ~ age + I(age^2), data = estimates))
    function(age) ifelse(age < 18, 0, b[1] + b[2] * age + b[3] * age^2)
  }
}

# Skip the age column and keep one function per rate column.
rateFn <- list()
for (column in names(rates)[-1]) {
  shape <- if (grepl("remission", column)) "quadratic" else "line"
  rateFn[[column]] <- fit_rate_curve(rates[[column]], rates$age, shape)
}

## ----transition definition----------------------------------------------------
groups <- expand.grid(
  education = c("Low", "High"),
  sex       = c("Male", "Female"),
  stringsAsFactors = FALSE
)

# Match the education and sex codes in the rate-table column names.
groupKey <- function(row) {
  paste0(if (row$education == "Low") "lo" else "hi", "_",
         if (row$sex == "Male") "m" else "f")
}

build_transitions <- function(prefix = "") {
  seq_len(nrow(groups)) |>
    lapply(function(k) {
      row <- groups[k, ]
      key <- groupKey(row)
      well <- paste("NoMDD", row$education, row$sex, sep = "/")
      ill  <- paste("MDD",   row$education, row$sex, sep = "/")
      list(
        transition(well, ill,
                   rateFn[[paste0(prefix, "incidence_", key)]]),
        transition(ill, well,
                   rateFn[[paste0(prefix, "remission_", key)]])
      )
    }) |>
    unlist(recursive = FALSE) |>
    unname()
}

observedTransitions <- build_transitions()
length(observedTransitions)

## ----model--------------------------------------------------------------------
model <- micsim_model(
  state_space = stateSpace,
  transitions = do.call(
    transitions, observedTransitions),
  population = initPop,
  horizon    = simHorizon,
  max_age    = maxage
)

model

## ----cf model-----------------------------------------------------------------
cf_model <- micsim_model(
  state_space = stateSpace,
  transitions = do.call(
    transitions, build_transitions(prefix = "cf_")),
  population = initPop,
  horizon    = simHorizon,
  max_age    = maxage
)

## ----run sims-----------------------------------------------------------------
simpop    <- model    |> validate() |> simulate(seed = 1234)
cf_simpop <- cf_model |> validate() |> simulate(seed = 1234)

simpop

## ----processing output--------------------------------------------------------
clamp_ages <- function(long, label) {
  long |>
    mutate(
      agestart = pmin(pmax(getAgeInDays(Tstart, birthDate) / 365.25,
                           minage), maxage),
      agestop  = pmin(pmax(getAgeInDays(Tstop, birthDate) / 365.25,
                           minage), maxage),
      sim      = label
    )
}

simpop_long    <- simpop    |> as_long() |> clamp_ages("Observed")
cf_simpop_long <- cf_simpop |> as_long() |> clamp_ages("Counterfactual")

mydata <- simpop_long |>
  bind_rows(cf_simpop_long) |>
  mutate(
    sim = factor(sim, levels = c("Observed", "Counterfactual")),
    table_order = case_when(
      sim == "Observed"       & education == "High" ~ 0,
      sim == "Observed"       & education == "Low"  ~ 1,
      sim == "Counterfactual" & education == "Low"  ~ 2
    )
  )

## ----age-specific prev, fig.width=8,fig.height=8------------------------------
prev <- minage:maxage |>
  lapply(function(i) {
    simpop_long |>
      filter(health == "MDD", agestart <= i, agestop >= i) |>
      group_by(sex, education) |>
      summarise(prev = n() / (N * .25) * 100, .groups = "keep") |>
      mutate(age = i) |>
      ungroup()
  }) |>
  bind_rows()

prev |>
  ggplot() +
  geom_line(
    aes(age, prev, color = sex, linetype = education),
    linewidth = 1
  ) +
  scale_y_continuous(breaks = c(1, 2, 3, 4, 5)) +
  labs(
    y = "Prevalence of MDD %",
    x = "Age (years)",
    colour = "Sex",
    linetype = "Education"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.box.margin = margin(0, 0, 0, 0),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.margin = margin(0, 0, 0, 0)
  )

## ----life course prev---------------------------------------------------------
mydata |>
  filter(Episode <= 2, health == "MDD", !is.na(table_order)) |>
  group_by(sim, education, sex) |>
  summarise(proportion_MDD = round(n() / (N * .25) * 100, 1),
            .groups = "drop") |>
  pivot_wider(
    names_from = c(sex), names_glue = "{sex} (n%)",
    values_from = proportion_MDD
  ) |>
  rename(Scenario = sim, Education = education) |>
  kable()

