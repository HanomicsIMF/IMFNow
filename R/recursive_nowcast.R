#' Recursive Nowcasting with Modeltime
#'
#' Performs recursive nowcasting using a set of models organized in a Modeltime table.
#' The function calibrates each model on test data, recursively updates predictions,
#' and generates forecasts with conformal confidence intervals.
#'
#' @param mdltime_table A Modeltime table containing trained models.
#' @param data_train A data frame with the training data used for actual values in forecasting.
#' @param data_test A data frame with test data used for generating forecasts.
#' @param depvar A string specifying the dependent variable to forecast.
#' @param model_names A character vector of model names used to label forecasts.
#' @param FORECAST_HORIZON An integer specifying the number of periods to forecast recursively.
#' @param conf_level A numeric value between 0 and 1 indicating the confidence level for prediction intervals. Default is 0.9.
#' @param seed An integer for setting the random seed before each model's conformal prediction to ensure reproducibility. Default is 1234.
#'
#' @return A tibble containing forecasted values for each model, including actual values and conformal prediction intervals.
#'
#' @examples
#' \dontrun{
#' recursive_nowcast(
#'   mdltime_table = my_modeltime_table,
#'   data_train = training_data,
#'   data_test = test_data,
#'   depvar = "target_variable",
#'   model_names = c("ARIMA", "XGBoost"),
#'   FORECAST_HORIZON = 12,
#'   conf_level = 0.9
#' )
#' }
#'
#' @export


recursive_nowcast    <- function(mdltime_table, data_train, data_test, depvar, model_names, FORECAST_HORIZON, conf_level=0.9, seed=1234){
    
	data_test <- data_test[c(1:FORECAST_HORIZON),]
	
	## The Modeltime Table organizes the models with IDs 
	# and creates generic descriptions to help us keep 
	# track of our models. 
	# Let's add the models to a modeltime_table().
	
	# Calibrate all the other models 
	calibration_table <- mdltime_table %>%
							modeltime::modeltime_calibrate(new_data = data_test, quiet = FALSE)
							
	
	# Create tibble with actual data for plotting
	forecast_data <- calibration_table[1,] %>%
				  modeltime::modeltime_forecast(new_data = data_test, actual_data = data_train)
	forecast_data <- forecast_data[forecast_data$.model_desc == "ACTUAL",]

	for(l in 1:nrow(calibration_table)){
		  data_temp <- data_test
		  data_temp[1,][depvar] <- calibration_table$.calibration_data[[l]]$.prediction[1]
		  for(j in 2:FORECAST_HORIZON){
  			data_temp[j,][paste0("l",c(1:(j-1)),depvar)] <- t(data_temp[j-c(1:(j-1)),][depvar])
  			calibration_temp <- mdltime_table[l,] %>%
  				  modeltime::modeltime_calibrate(new_data = data_temp[j,])
  			data_temp[j,][depvar] <- calibration_temp$.calibration_data[[1]]$.prediction[1]
  			calibration_table$.calibration_data[[l]]$.prediction[j] <- data_temp[j,][depvar]  
		  }
		
		  set.seed(seed)
		  temp_forecast <- calibration_table[l,] %>%
								modeltime::modeltime_forecast(new_data = data_temp, actual_data = data_train,
								                              conf_interval = conf_level,
								                              conf_method = "conformal_split")
		  temp_forecast <- temp_forecast[!(temp_forecast$.model_desc == "ACTUAL"),]
		  temp_forecast$.model_desc <- model_names[l]
		  
		  forecast_data <- rbind(forecast_data,temp_forecast)
		 
	}   
    
    return(forecast_data)

}