#------load packages------
rm(list = ls());gc()
require(extRemes);require(VineCopula);require(abind);require(segmented);
require(lmom);require(foreach);require(doParallel);require(parallel);
require(snow);require(ncdf4);require(countrycode)


#tada = readRDS("E:/23Attribution/0data/0obs_standardized_index/sti_1month_scale_era5_1950-2023_2.5degree_summer")
#y = tada[120,40,]; x = as.vector(co2_summer)
cal_gev_i = function(tada, co2_obs_1950_2023, whether_sample = "no") {
  
  co2_monthly = matrix(
    rep(co2_obs_1950_2023, each = 12),
    ncol = length(co2_obs_1950_2023)
  )
  co2_summer = as.vector(co2_monthly[c(6, 7, 8), ])
  
  n_time = length(co2_summer)
  n_lat  = dim(tada)[1]
  n_lon  = dim(tada)[2]
  
  if (whether_sample == "yes") {
    sample_index = sample(seq_len(n_time), replace = TRUE)
  } else {
    sample_index = seq_len(n_time)
  }
  
  outda = array(NA, dim = c(n_lat, n_lon, n_time))
  template = matrix(NA, nrow = n_lat, ncol = n_lon)
  
  fitness_gev = template
  par_mu0     = template
  par_mu1     = template
  par_sigma0  = template
  par_sigma1  = template
  par_shape   = template
  
  min_valid_n = n_time / 12
  
  for (i in seq_len(n_lat)) {
    for (j in seq_len(n_lon)) {
      if (is.na(tada[i, j, 1])) next#i=120;j=40
      
      y_full = tada[i, j, ]
      x_full = co2_summer
      
      mydata_full = data.frame(y = y_full, x = x_full)
      
      if (nrow(na.omit(mydata_full)) < min_valid_n) next
      
      y_sample = y_full[sample_index]
      x_sample = x_full[sample_index]
      
      outda[i, j, ] = y_sample
      
      fit_result = try(
        fit_gev_one_cell(y = y_sample, x = x_sample),
        silent = TRUE
      )
      
      if (inherits(fit_result, "try-error")) next
      
      fitness_gev[i, j] = fit_result$fitness_p
      
      par_mu0   [i, j] = fit_result$par[1]
      par_mu1   [i, j] = fit_result$par[2]
      par_sigma0[i, j] = fit_result$par[3]
      par_sigma1[i, j] = fit_result$par[4]
      par_shape [i, j] = fit_result$par[5]
    }
  }
  
  list(
    outda = outda,
    
    fitness_gev = fitness_gev,
    
    par_mu0    = par_mu0,
    par_mu1    = par_mu1,
    par_sigma0 = par_sigma0,
    par_sigma1 = par_sigma1,
    par_shape  = par_shape,
    
    sample_index0 = sample_index
  )
}


cal_fit_compound <- function(
    ta_gev_fit,
    sm_gev_fit,
    threshold,
    co2_obs_present_day,
    output_length,
    tas_sequence,
    family_use
) {
  #sm_gev_fit = readRDS("D:/23Attribution_onlyco2/0results/1hot_dry_gev_fitness_only_summer/spi/spi_opposite_1month_scale_era5_1950-2023_2.5degree_summer_gev_fitness_times1_sample_no")
  #ta_gev_fit = readRDS("D:/23Attribution_onlyco2/0results/1hot_dry_gev_fitness_only_summer/sti/sti_1month_scale_era5_1950-2023_2.5degree_summer_gev_fitness_times1_sample_no")
  #output_length = 150
  #family_use = 5
  #tas_sequence = seq(0, 110, length.out=150)
  ta_data = ta_gev_fit$outda
  sm_data = sm_gev_fit$outda
  
  n_lat = dim(ta_data)[1]
  n_lon = dim(ta_data)[2]
  
  lmf_all = array(NA, dim = c(n_lat, n_lon, output_length))
  
  for (i in seq_len(n_lat)) {
    for (j in seq_len(n_lon)) {
      
      ta_cell = ta_data[i, j, ]
      sm_cell = sm_data[i, j, ]
      
      if (all(is.na(ta_cell)) || all(is.na(sm_cell))) next
      
      par_ta = c(ta_gev_fit$par_mu0   [i,j],
                 ta_gev_fit$par_mu1   [i,j],
                 ta_gev_fit$par_sigma0[i,j], 
                 ta_gev_fit$par_sigma1[i,j], 
                 ta_gev_fit$par_shape [i,j])  
      par_sm = c(sm_gev_fit$par_mu0   [i,j],
                 sm_gev_fit$par_mu1   [i,j],
                 sm_gev_fit$par_sigma0[i,j], 
                 sm_gev_fit$par_sigma1[i,j], 
                 sm_gev_fit$par_shape [i,j]) 

      if (anyNA(par_ta) || anyNA(par_sm)) next
      
      copula_par = BiCopEst(
        pobs(ta_cell),
        pobs(sm_cell),
        family = family_use
      )
      
      copula_future = BiCop(
        family = family_use,
        par    = copula_par$par,
        par2   = copula_par$par2
      )
      
      lmf_by_tas = c()
      for (k in 1:length(tas_sequence)) {#k=50
        lmf_by_tas = c(lmf_by_tas, 
                       calpr_compound(par_ta        = par_ta,
                                      par_sm        = par_sm,
                                      threshold     = threshold,
                                      copula_future = copula_future,
                                      tas_i         = tas_sequence[k]))
      }
      ncolda = length(lmf_by_tas)/length(tas_sequence)
      lmf_by_tas = matrix(lmf_by_tas, ncol=ncolda, byrow=T)
      
      lmf_present_day = calpr_compound(
        par_ta        = par_ta,
        par_sm        = par_sm,
        threshold     = threshold,
        copula_future = copula_future,
        tas_i         = co2_obs_present_day
      )
      
      lmf_all[i, j, ] = c(
        matrix(lmf_by_tas, ncol=1),
        lmf_present_day[1:5],
        copula_par$par,
        copula_par$par2
      )
    }
  }
  
  lmf_all
}


fit_segmented_prediction = function(
    response_data,
    co2_model_each_group_loo,
    co2_model_present_day,   
    co2_model_all_group_loo, 
    n_breakpoints) {
  
  seg_model = tryCatch(
    segmented(
      lm(y ~ x, data = response_data),
      seg.Z = ~ x,
      npsi = n_breakpoints
    ),
    error = function(e) NULL
  )
  
  if (is.null(seg_model)) return(NULL)
  
  slope_values = tryCatch(slope(seg_model)$x[, 1], error = function(e) NULL)
  intercept_values = tryCatch(intercept(seg_model)$x[, 1], error = function(e) NULL)
  model_summary = tryCatch(summary(seg_model), error = function(e) NULL)
  
  if (
    is.null(slope_values) ||
    is.null(intercept_values) ||
    is.null(model_summary)
  ) {
    return(NULL)
  }
  
  co2_model_each_group_loo = as.numeric(co2_model_each_group_loo)
  
  lmf_group_loo = predict(seg_model, 
                          newdata = data.frame(x = co2_model_present_day)) - 
    predict(seg_model,
            newdata = data.frame(x = co2_model_each_group_loo))
  
  lmf_all_group_loo = predict(seg_model,
                              newdata = data.frame(x = unique(co2_model_present_day))) - 
    predict(seg_model, 
            newdata = data.frame(x = co2_model_all_group_loo))
  
  obs_mod_last_value = c(
    observed_last = tail(response_data$y, 1),
    fitted_last   = tail(seg_model$fitted.values, 1)
  )
  
  #lmf_group_loo[lmf_group_loo < 0] = 0
  #lmf_all_group_loo[lmf_all_group_loo < 0] = 0
  
  list(
    lmf_group_loo    = lmf_group_loo,
    lmf_all_group_loo = lmf_all_group_loo,
    slope            = slope_values,
    intercept        = intercept_values,
    r_squared        = model_summary$r.squared,
    obs_mod_last_value = obs_mod_last_value
  )
}
