library(ggplot2)
library(gridExtra)
library(MCuptake)
library(rstan)

## Male circumcision uptake rates over time
mc_model_rate_vmmc_stopped = function(year, par, stop_year=2025) {
  z1 = 1.0 / (1.0 + exp(-par$mc_uptake_1[1] * (year - 1970 - par$mc_uptake_1[3])))
  z2 = 1.0 / (1.0 + exp(+par$mc_uptake_1[2] * (year - 1970 - par$mc_uptake_1[3])))
  mc_rate_1 = z1 * (2 * par$mc_uptake_1[4] * z2 + par$mc_uptake_1[5])
  mc_rate_1[(year - 1970) > (stop_year - 1970)] = 0.0
  mc_rate_2 = rep(par$mc_uptake_2, length(year))
  return(cbind(mc_rate_1, mc_rate_2))
}

mc_model_vmmc_stopped = function(year, age, par, stop_year=2025) {
  mc_rate = mc_model_rate_vmmc_stopped(year, par, stop_year=stop_year)
  mc_dist = MCuptake:::mc_model_dist(age,  par)
  return(outer(mc_rate[,1], mc_dist[,1]) + outer(mc_rate[,2], mc_dist[,2]))
}

write_mc_prev_vmmc_stopped = function(csvname, imis_fit, pop_data) {
  par_list = MCuptake:::unpack_pars(imis_fit$resample)
  ind_best = which.max(imis_fit$posterior)
  par_best = par_list[[ind_best]]

  ## BGN TMP
  year = unique(pop_data$Year)
  ages = unique(pop_data$Age)
  mc_rate = mc_model_vmmc_stopped(year, ages, par=par_best, stop_year=2030)
  mod_best = MCuptake:::model_sim(pop_data, rates=mc_rate)
  ## END TMP

  # mod_best = model_sim(pop_data, par=par_best)

  age_groups = data.frame(age_min  = c(seq(15, 45, 5), 15),
                          age_max  = c(seq(19, 49, 5), 49))
  age_groups$AgeGroup = sprintf("%d-%d", age_groups$age_min, age_groups$age_max)
  mod_prev = plyr::ddply(age_groups, .variables=c("AgeGroup"), function(df) {
    age_min = df$age_min[1]
    age_max = df$age_max[1]
    numer = rowSums(mod_best$pop_crc[,age_min:age_max + 1])
    denom = rowSums(mod_best$pop_sum[,age_min:age_max + 1])
    data.frame(Age   = df$AgeGroup[1],
               Year  = mod_best$year,
               Value = numer / denom)
  })
  mod_prev$AgeGroup = NULL
  mod_wide = reshape2::dcast(mod_prev, Age~Year, value.var = "Value")
  write.csv(mod_wide, csvname, row.names=FALSE)
}

fit_data = readRDS("fits/2026/uga-fit.rds")
country_code = "UGA"
prev_csv = sprintf("%s-mc-prev-vmmc-stopped-2030.csv", tolower(fit_data$iso_code))

fit_data$pop_data = subset(mc_pop_data, ISO_Alpha_3==fit_data$iso_code & Year >= 1970 & Year <= 2100)
write_mc_prev_vmmc_stopped(prev_csv, fit_data$imis_fit, fit_data$pop_data)
