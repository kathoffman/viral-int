library(survival)

# Example: treatment starts at time 5 for subject 1, and at time 4 for subject 2
dat_td_cov <- data.frame(
  id     = c(1, 1, 2, 2),
  tstart = c(0, 5, 0, 4),
  tstop  = c(5, 8, 4, 10),
  status = c(0, 1, 0, 0),   # event only marked on final interval if event occurs
  trt    = c(0, 1, 1, 0),   # time-dependent covariate
  age    = c(60, 60, 55, 55)
)

fit_td_cov <- coxph(Surv(tstart, tstop, status) ~ trt + age, data = dat_td_cov)
summary(fit_td_cov)

dat_td_coef <- data.frame(
  time   = c(8, 10, 7, 12, 9, 6),
  status = c(1, 0, 1, 0, 1, 1),
  age    = c(60, 55, 70, 50, 65, 58),
  x      = c(1, 0, 1, 0, 1, 0)   # fixed baseline covariate
)

fit_td_coef <- coxph(
  Surv(time, status) ~ x + age + tt(x),
  data = dat_td_coef,
  tt = function(x, t, ...) x * log(t)
)

summary(fit_td_coef)
