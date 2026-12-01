## ----setup, include=FALSE-----------------------------------------------------
# The plots need the suggested package ggplot2; without it, the vignette
# is built without running it.
knitr::opts_chunk$set(
  echo = TRUE,
  error = FALSE,
  eval = requireNamespace("ggplot2", quietly = TRUE),
  fig.width  = 7,
  fig.height = 4.5,
  out.width  = "100%"
)

## ----libraries, warning=FALSE, message=FALSE----------------------------------
# Loading libraries
library(MicSim)
library(ggplot2)

# Clearing the environment
rm(list = ls())
invisible(gc())

## ----setup_options------------------------------------------------------------
# Setting the random seed
SEED <- 1234
set.seed(SEED)

## ----simulation_framework-----------------------------------------------------
startDate <- 20000101 # yyyymmdd
endDate   <- 20501231 # yyyymmdd
simHorizon <- c(startDate, endDate)

N <- 10000

minage <- 18
maxage <- 100

sprintf("The simulation runs from %d to %d, which is %d days.", 
        startDate, endDate, getInDays(endDate) - getInDays(startDate))

## ----state_space--------------------------------------------------------------
stateSpace <- state_space(
  sex = c("m", "f"),
  fert = c("0", "1"),
  education = c("none", "primary")
)

stateSpace

## ----initial_population-------------------------------------------------------
birthDates <- runif(N,
  min = getInDays(startDate) - round(90 * 365.25),
  max = getInDays(startDate) - round(minage * 365.25)
) |>
  getInDateFormat()

sex  <- sample(stateSpace$sex, N, replace = TRUE)
fert <- ifelse(sex == "f", sample(stateSpace$fert, N, replace = TRUE), "0")

initPop <- data.frame(
  ID        = seq_len(N),
  birthDate = birthDates,
  initState = paste(sex, fert, "primary", sep = "/")
)

head(initPop)

## ----initial_population_plot--------------------------------------------------
  initAges <- data.frame(
    age = getAgeInDays(startDate, initPop$birthDate) / 365.25,
    sex = factor(sub("/.*", "", initPop$initState), levels = c("f", "m"),
             labels = c("Female", "Male"))
  )

  ggplot(initAges, aes(x = age, fill = sex)) +
    geom_histogram(binwidth = 5, boundary = minage, position = "dodge") +
    labs(x = "Age at the start of the simulation", y = "Count",
         fill = "Sex", title = "Initial population") +
    theme_minimal()

## ----mortality rate-----------------------------------------------------------
mortMale   <- function(age) 0.00005 * exp(0.095 * age)
mortFemale <- function(age) 0.00002 * exp(0.098 * age)

# Plot the rates
age <- seq(0, 100, 0.5)
ggplot() +
  geom_line(aes(x = age, y = mortMale(age), color = "Male")) +
  geom_line(aes(x = age, y = mortFemale(age), color = "Female")) +
  labs(x = "Age", y = "Mortality rate", colour = "Sex",
       title = "Mortality rates") +
  theme_minimal()


## ----fertility rate-----------------------------------------------------------
fertRate <- function(age, calTime) {
  b <- ifelse(calTime <= 2020, 3.5, 3.0)
  c <- ifelse(calTime <= 2020, 28, 29)
  rate <- (b / c) * (c / age)^(3 / 2) * exp(-b^2 * (c / age + age / c - 2))
  rate[age <= 15 | age >= 45] <- 0
  rate
}

age <- seq(15, 45, 0.25)
ggplot() +
  geom_line(aes(x = age, y = fertRate(age, 2010), colour = "Until 2020")) +
  geom_line(aes(x = age, y = fertRate(age, 2030), colour = "After 2020")) +
  labs(x = "Age", y = "First-birth rate", colour = "Period",
       title = "First-birth rates") +
  theme_minimal()

## ----school_enrolment_rate----------------------------------------------------
enrolRate <- function(age) ifelse(age == 6, Inf, 0)

## ----transitions--------------------------------------------------------------
mortTransitions_m <- transition(
  from = c("m/0/none", "m/0/primary"),
  to = "dead",
  rate = mortMale
)

mortTransitions_f <- transition(
  from = c("f/0/none", "f/0/primary", "f/1/none", "f/1/primary"),
  to = "dead",
  rate = mortFemale
)

birthEdge <- move("fert", from = "0", to = "1", where = sex == "f")
enrolEdge <- move("education", from = "none", to = "primary")

fertTransition <- transition(birthEdge, rate = fertRate)
enrolTransition <- transition(enrolEdge, rate = enrolRate)

all_transitions <- transitions(
  fertTransition,
  enrolTransition,
  mortTransitions_m,
  mortTransitions_f
)

## ----model--------------------------------------------------------------------
newborn <- newborn_rule(
  sex       = c(m = 0.515, f = 0.485),
  fert      = "0",
  education = "none"
)

model <- micsim_model(
  state_space = stateSpace,
  transitions = all_transitions,
  population  = initPop,
  horizon     = simHorizon,
  max_age     = maxage,
  exits       = c(dead = "death")
) |>
  add_subsystem(fertility(births = birthEdge, newborn = newborn)) |>
  add_subsystem(school_enrolment(transition = enrolEdge, month = 9L))

model

## ----simulate-----------------------------------------------------------------
result <- model |>
  validate() |>
  simulate(seed = SEED + 1L, cores = 1L)

result

## ----summary------------------------------------------------------------------
summary(result)

## ----subsystem_reports--------------------------------------------------------
head(result$extensions$fertility$births)

enrolment <- result$extensions$school_enrolment
enrolment$n_enrolments
head(enrolment$enrolments)

## ----population---------------------------------------------------------------
pop <- as.data.frame(result)
head(pop)

## ----age_at_death-------------------------------------------------------------
deaths <- pop[pop$To %in% "dead", ]
tapply(deaths$transitionAge, sub("/.*", "", deaths$From), mean)

## ----reestimation-------------------------------------------------------------
result$reestimation

## ----reestimation_bands-------------------------------------------------------
bands <- as.data.frame(result$reestimation)
head(bands[bands$events > 0, ])

## ----reestimation_plot, fig.width = 11, fig.height = 5.5----------------------
plot(result)

## ----reestimation_width-------------------------------------------------------
reestimate(result, width = 5)

