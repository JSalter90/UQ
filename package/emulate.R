#' Training emulators
#'
#' A function for fitting 1 or more emulators.
#'
#' The default behaviour is to fit a single emulator, with output given by the final column of `em_data`, and all preceding columns assumed as inputs.
#'
#' The exception is if a column named C1 is found. If this exists, then this output and all subsequent columns are emulated, using all columns prior to C1 as inputs.
#'
#' This default behaviour can be overriden by explicitly providing which columns relate to inputs and/or outputs.
#'
#' @param em_data A data frame containing the training data, with column(s) relating to all inputs and all outputs to be emulated. May also contain a noise column. May be the output of `ProcessData`.
#' @param method Which method to use for fitting the emulator(s). Defaults to rgasp `RobustGaSP`. Other options hetGP, gp, dgp (both use `dgpsi`).
#' @param input Column names or indices corresponding to emulator inputs. Defaults to `NULL`, in which case all columns prior to the first output column are assumed to be inputs. Can be provided as numeric or character vectors. If fitting multiple emulators, can be provided as a list of input vectors, otherwise assumes the same inputs are used for each output.
#' @param output Column names or indices corresponding to emulator outputs. Defaults to `NULL`, in which case either a column named C1 and all subsequent columns are emulated, or only the final column of `em_data` is emulated.
#' @param output_cols Deprecated, can provide column indices in `output`.
#' @param mean_fn Mean function for each emulator. Defaults to 'constant', can be set as 'linear' or given a specific formula.
#' @param covariance Covariance function. Defaults to `matern5_2`. If fitting multiple emulators, can be provided as a vector of the same length, otherwise assumes the same inputs are used for each output.
#' @param nugget Logical, whether to estimate a nugget. Defaults to `TRUE`. If fitting multiple emulators, can be provided as a vector of the same length, otherwise assumes the same inputs are used for each output.
#' @param n_cores Number of cores to use for parallel emulator fitting. Defaults to `ceiling(parallel::detectCores()/2)`. To switch from `mclapply` to `lapply`, set to 1.
#' @param ... arguments for [build_gasp()], [build_het()], [build_gp()] or [build_dgp()].
#'
#' @returns A list of emulators. See [build_gasp()], [build_het()], [build_gp()], [build_dgp()] for the specific output given by each emulator type.
#'
#' @export
fit_emulators <- function(em_data, method = 'rgasp', input = NULL, output = NULL, output_cols = NULL,
                          mean_fn = 'constant', covariance = 'matern5_2', nugget = TRUE, 
                          n_cores = ceiling(parallel::detectCores()/2), ...){

  n <- nrow(em_data)
  p1 <- ncol(em_data)

  # To ensure consistency with previous version:
  # output <- output_names
  # output_cols <- output_inds

  # If provided both output and output_cols, check these are consistent
  if (!(is.null(output)) & !(is.null(output_cols))){

    if (!(length(output) == length(output_cols))){
      stop('output and output_cols have different length, please provide consistent names/indices, or provide only one of these')
    }

    else {
      output1 <- sort(output)
      output2 <- sort(colnames(em_data)[output_cols])
      if (!(all(output1 == output2))){
        stop('Inconsistent outputs selected by output and output_cols, please provide consistent names/indices, or provide only one of these')
      }
      rm(output1, output2)
    }
  }

  # To handle previous version, map input provided by output_cols to output
  if (!(is.null(output_cols))){
    output <- output_cols
  }

  # If nothing specific provided, first search for column named C1, and emulate this and all subsequent columns
  if (is.null(output)){
    c1_ind <- which(colnames(em_data) == 'C1')
    if (length(c1_ind) > 0){
      output_inds <- c1_ind:p1
      output_names <- colnames(em_data)[output_inds]
    }

    # Otherwise select final column of em_data to train emulator
    else {
      output_inds <- p1
      output_names <- colnames(em_data)[output_inds]
    }
  }

  # output might be specified as a numeric or character vector, match up to names/indices in em_data and check exist
  else if (is.numeric(output)){
    output_inds <- output
    output_names <- colnames(em_data)[output_inds]

    if (any(is.na(output_names))){
      missing_output <- output_inds[which(is.na(output_names))]
      stop(paste('em_data is missing the following output indices that were chosen to be emulated, please provide or select different outputs:', paste(missing_output, collapse = ', ')))
    }
  }

  else if (is.character(output)){
    output_names <- output
    output_inds <- match(output_names, colnames(em_data))

    if (any(is.na(output_inds))){
      missing_output <- output[which(is.na(output_inds))]
      stop(paste('em_data is missing the following outputs that were chosen to be emulated, please provide or select different outputs:', paste(missing_output, collapse = ', ')))
    }
  }

  else {
    stop('Format of outputs not recognised, please provide either a numeric or character vector relating to columns of em_data.')
  }

  n_em <- length(output_inds) # number of emulators to be fitted

  # n_em may be empty if provided names are not contained in em_data
  # if (n_em < 1){
  #   stop('Please provide valid column indices or column names to be emulated')
  # }

  # If nothing specific provided, set inputs as all but emulated columns for each emulator
  if (is.null(input)){
    if (n_em == 1){
      input <- c(1:p1)[-output_inds]
    }
    else {
      for (i in 1:n_em){
        input[[i]] <- c(1:p1)[-output_inds]
      }
    }
  }

  # Require either a single vector to be used for all, or a list of input vectors equivalent to
  else {
    if (is.list(input)){
      if (!(length(input) == n_em)){
        stop('Number of provided input sets needs to be either a single vector, or a list of vectors with length equal to the number of outputs.')
      }

      # If provided as character vectors, convert to indices
      for (i in 1:n_em){
        if (is.character(input[[i]])){
          input_names <- input[[i]]
          input[[i]] <- match(input_names, colnames(em_data))

          if (any(is.na(input[[i]]))){
            missing_input <- input_names[which(is.na(input[[i]]))]
            stop(paste('em_data is missing the following inputs, please provide or select different inputs:', paste(missing_input, collapse = ', ')))
          }
        }
      }
    }

    else {
      if (is.character(input)){
        input_names <- input
        input <- match(input_names, colnames(em_data))

        if (any(is.na(input))){
          missing_input <- input_names[which(is.na(input))]
          stop(paste('em_data is missing the following inputs, please provide or select different inputs:', paste(missing_input, collapse = ', ')))
        }
      }

      # If multiple emulators, repeat this input vector for each
      if (n_em > 1){
        tmp_input <- NULL
        for (i in 1:n_em){
          tmp_input[[i]] <- input
        }
        input <- tmp_input
      }
    }
  }

  # Combine all inputs
  if (n_em == 1){
    all_inputs <- input
  }

  else {
    all_inputs <- unique(unlist(input))
  }

  if (length(all_inputs) == 0){
    stop('Please provide a data frame with more columns than those to be emulated')
  }

  # Attempt to select columns with too high index
  if (any(output_inds > p1) | any(all_inputs > p1)){
    stop('At least one provided index is higher than the number of columns of em_data, please remove')
  }

  # Check haven't included output column in input set
  if (any(all_inputs %in% output_inds)){
    duplicated_input <- colnames(em_data)[all_inputs[which(all_inputs %in% output_inds)]]
    stop(paste('Following columns have been included as both input and output, please refine:', paste(duplicated_input, collapse = ', ')))
  }

  # If n_em > 1, check that either correct number of mean/cov/nugget assumptions provided, or 1 is provided for all
  if (n_em > 1){
    n_mean <- length(mean_fn)
    if (n_mean == 1){
      mean_fn <- rep(mean_fn, n_em)
    }
    else {
      if (!(n_mean == n_em)){
        stop('Incorrect number of mean functions provided. Please provide either 1, or the same number as the number of outputs to be emulated')
      }
    }

    n_cov <- length(covariance)
    if (n_cov == 1){
      covariance <- rep(covariance, n_em)
    }
    else {
      if (!(n_cov == n_em)){
        stop('Incorrect number of covariance functions provided. Please provide either 1, or the same number as the number of outputs to be emulated')
      }
    }

    n_nugget <- length(nugget)
    if (n_nugget == 1){
      nugget <- rep(nugget, n_em)
    }
    else {
      if (!(n_nugget == n_em)){
        stop('Incorrect number of nugget assumptions provided. Please provide either 1, or the same number as the number of outputs to be emulated')
      }
    }
  }

  if (n_em == 1){
    if (length(mean_fn) > 1){
      stop('Incorrect number of mean functions provided. Please provide either 1, or the same number as the number of outputs to be emulated')
    }
    if (length(covariance) > 1){
      stop('Incorrect number of covariance functions provided. Please provide either 1, or the same number as the number of outputs to be emulated')
    }
    if (length(nugget) > 1){
      stop('Incorrect number of nugget assumptions provided. Please provide either 1, or the same number as the number of outputs to be emulated')
    }
  }

  # Fit emulator(s)
  if (method %in% c('rgasp', 'gasp', 'Rgasp', 'Gasp')){
    if (n_em == 1){
      ems <- build_gasp(response = output_names[1], em_data = em_data, input = input, mean_fn = mean_fn, covariance = covariance, nugget = nugget, ...)
    }

    else {
      if (n_cores > 1){
        ems <- parallel::mclapply(1:n_em,
                                  function(k) build_gasp(response = output_names[k], em_data = em_data, input = input[[k]], mean_fn = mean_fn[k], covariance = covariance[k], nugget = nugget[k], ...),
                                  mc.cores = n_cores)
      }
      else {
        ems <- lapply(1:n_em,
                      function(k) build_gasp(response = output_names[k], em_data = em_data, input = input[[k]], mean_fn = mean_fn[k], covariance = covariance[k], nugget = nugget[k], ...))
      }
    }
  }

  else if (method %in% c('gp')){
    if (n_em == 1){
      ems <- build_gp(response = output_names[1], em_data = em_data, input = input, mean_fn = mean_fn, covariance = covariance, nugget = nugget, ...)
    }

    else {
      ems <- lapply(1:n_em,
                    function(k) build_gp(response = output_names[k], em_data = em_data, input = input[[k]], mean_fn = mean_fn[k], covariance = covariance[k], nugget = nugget[k], ...))
    }
  }

  else if (method %in% c('dgp', 'dgpsi')){
    if (n_em == 1){
      ems <- build_dgp(response = output_names[1], em_data = em_data, input = input, mean_fn = mean_fn, covariance = covariance, nugget = nugget, ...)
    }

    else {
      ems <- lapply(1:n_em,
                    function(k) build_dgp(response = output_names[k], em_data = em_data, input = input[[k]], mean_fn = mean_fn[k], covariance = covariance[k], nugget = nugget[k], ...))
    }
  }

  else if (method %in% c('het', 'Het', 'hetgp', 'hetGP', 'HetGP')){
    if (n_em == 1){
      ems <- build_het(response = output_names[1], em_data = em_data, input = input, mean_fn = mean_fn, covariance = covariance, ...)
    }

    else {
      if (n_cores > 1){
        ems <- parallel::mclapply(1:n_em,
                                  function(k) build_het(response = output_names[k], em_data = em_data, input = input[[k]], mean_fn = mean_fn[k], covariance = covariance[k], ...),
                                  mc.cores = n_cores)
      }
      else {
        ems <- lapply(1:n_em,
                      function(k) build_het(response = output_names[k], em_data = em_data, input = input[[k]], mean_fn = mean_fn[k], covariance = covariance[k], ...))
      }
    }
  }

  else {
    stop("method not recognised, please provide a valid selection (see ?fit_emulator)")
  }

  return(ems)
}


#' Replacing an emulator in a list
#'
#' Retrains and replaces a specific emulator in a list of emulators (e.g., with a different emulator method or assumptions used).
#'
#' By default, uses the same set of inputs as the original emulator (as only these are stored in the training data). To override this, a different training dataset can be provided here.
#'
#' @param emulator A list of emulators, likely the output of [fit_emulators()].
#' @param response The name of the output to be emulated.
#' @param em_data A data frame containing the training data, with column(s) relating to all inputs and a column for the output to be emulated. Defaults to `NULL`, in which case inherits the training data from the previously fitted emulator. Can provide different set of inputs here.
#' @param method Which method to use for fitting the emulator(s). Defaults to rgasp `RobustGaSP`. Other options hetGP, gp, dgp (both use `dgpsi`).
#' @param ... Other options to pass to [fit_emulators()].
#'
#' @returns A list of emulators, with the emulator relating to `response` replaced with the new fitted emulator.
#'
#' @export
refit_emulator <- function(emulator, response, em_data = NULL, method = 'rgasp', ...){

  n_em <- length(emulator)
  all_responses <- unlist(lapply(1:n_em, function(k) emulator[[k]]$response))
  em_ind <- which(all_responses == response)

  if (length(em_ind) == 0){
    stop('response is not consistent with any component of emulator')
  }

  if (length(em_ind) > 1){
    stop('Chosen response has multiple matches in emulator, unclear which to replace')
  }

  # Extract training data, if an alternative em_data is not provided
  if (is.null(em_data)){
    em_data <- emulator[[em_ind]]$train_data
  }

  # Fit new emulator
  new_em <- fit_emulators(em_data, method = method, ...)

  # Replace in emulators
  emulator[[em_ind]] <- new_em

  return(emulator)
}



#' Output names
#' 
#' Function for extracting output names for each emulator in a list
#'
#' @param emulator A list of emulators.
#'
#' @returns Character vector
#'
#' @export
get_output_names <- function(emulator){
  if (is.null(emulator$response)){
    unlist(lapply(1:length(emulator), function(k) emulator[[k]]$response))
  }
  else {
    emulator$response
  }
}



#### DF vs matrix ####

#' Scale design
#'
#' Scales input parameters to a common range.
#'
#' @param design Design to be scaled, where each row as an input vector, each column is a particular input. The column names need to match with those provided in `input_ranges`.
#' @param input_ranges Matrix or data frame providing input ranges. Should contain 3 columns (name, minimum value, maximum value) which can have any names, with each row corresponding to a different input parameter.
#' @param range The range to scale inputs to. Defaults to (0,1).
#'
#' @returns Scaled design, with same dimension as provided design.
#'
#' @export
scale_inputs <- function(design, input_ranges, range = c(0,1)){

  # Rename columns
  input_ranges <- as.data.frame(input_ranges)
  colnames(input_ranges) <- c('Input', 'Min', 'Max')

  # Check all provided
  if (any(!(colnames(design) %in% input_ranges$Input))){
    stop('Please provide ranges for each input in design')
  }

  scaled_design <- design

  r1 <- range[1]
  r2 <- range[2]
  r <- r2 - r1

  for (i in 1:ncol(design)){
    ind <- which(input_ranges$Input == colnames(design)[i])
    scaled_design[,i] <- design[,i] - input_ranges$Min[ind]
    scaled_design[,i] <- scaled_design[,i] / ((input_ranges$Max[ind] - input_ranges$Min[ind])/r)
    scaled_design[,i] <- scaled_design[,i] + r1
  }

  return(scaled_design)
}


#' Unscale design
#'
#' Unscales input parameters to their original range.
#'
#' @param scaled_design The scaled design to be unscaled.
#' @param input_ranges Matrix or data frame providing input ranges. Should contain 3 columns (name, minimum value, maximum value) which can have any names, with each row corresponding to a different input parameter.
#' @param range The range the scaled inputs are on. Defaults to (0,1).
#'
#' @returns Unscaled design, with same dimension as provided design.
#'
#' @export
unscale_inputs <- function(scaled_design, input_ranges, range = c(0,1)){

  # Rename columns
  colnames(input_ranges) <- c('Input', 'Min', 'Max')

  # Check all provided
  if (any(!(colnames(scaled_design) %in% input_ranges$Input))){
    stop('Please provide ranges for each input in design')
  }

  design <- scaled_design

  r1 <- range[1]
  r2 <- range[2]
  r <- r2 - r1

  for (i in 1:ncol(scaled_design)){
    ind <- which(input_ranges$Input == colnames(scaled_design)[i])
    design[,i] <- scaled_design[,i] - r1
    design[,i] <- design[,i] * ((input_ranges$Max[ind] - input_ranges$Min[ind])/r)
    design[,i] <- design[,i] + input_ranges$Min[ind]
  }

  return(design)
}




#' Train/test sets
#'
#' Splits a dataset into training and validation data randomly using a given training proportion.
#'
#' @param data Dataset to split into training and test sets.
#' @param train Proportion to assign to the training set. Defaults to 0.75.
#' @param seed Numeric seed that can be provided for reproducibility. Defaults to `NULL`.
#'
#' @returns \item{train_data}{Training dataset.}
#' \item{train_inds}{Which rows of `data` were assigned to the training dataset.}
#' \item{val_data}{Test/validation dataset.}
#' \item{val_inds}{Which rows of `data` were assigned to the test/validation dataset.}
#'
#' @export
train_test_split <- function(data, train = 0.75, seed = NULL){
  n <- nrow(data)
  n_train <- ceiling(train * n)
  if (!(is.null(seed))){
    set.seed(seed)
  }
  samp_inds <- sample(1:n, size = n)
  train_inds <- samp_inds[1:n_train]
  val_inds <- samp_inds[-c(1:n_train)]

  train_data <- data[train_inds,]
  val_data <- data[val_inds,]

  return(list(train_data = train_data,
              train_inds = train_inds,
              val_data = val_data,
              val_inds = val_inds))
}




#' Building a single HetGP emulator
#'
#' Given emulator assumptions and training data, fits an emulator for the selected output using [hetGP::mleHetGP()].
#'
#' @param response A string indicating which output is being emulated. Must be consistent with a column of `em_data`.
#' @param em_data Data frame containing training data. As a minimum, requires columns relating to the inputs and the `response` to be emulated.
#' @param input Column indices corresponding to emulator inputs. Defaults to `NULL`, in which case all columns prior to that containing `response` are assumed to be inputs.
#' @param mean_fn The assumed mean function. The default is `constant`, which estimates a constant mean. If `linear`, fits a model with a linear term in each of the inputs. Alternatively, a specific formula can be provided, as long as all inputs included are present in `em_data`.
#' @param covariance Covariance function. Defaults to `matern5_2`.
#' @param ... Other options to pass to [hetGP::mleHetGP()].
#'
#' @returns \item{em}{The fitted HetGP emulator.}
#' \item{method}{Label indicating that the emulator was fitted with [hetGP::mleHetGP()].}
#' \item{response}{Name of the emulated output.}
#' \item{mean_fn}{Which mean function was used.}
#' \item{train_data}{The subset of the data that was used to fit the emulator. Unlike `em_data`, this output contains only the columns relating to the emulator inputs and output.}
#'
#' @export
build_het <- function(response, em_data, input = NULL, mean_fn = 'constant', covariance = 'Matern5_2', ...){

  ind_response <- which(colnames(em_data) == response)

  # If inputs not provided explicitly, use all columns before response
  if (is.null(input)){
    input <- 1:(ind_response-1)
  }

  em_data_input <- em_data[,input]
  em_data_response <- em_data[,ind_response]

  # Convert to correct naming for covariance
  if (covariance %in% c('matern5_2', 'matern_5_2', 'matern52', 'matern2.5', 'Matern5_2')){
    covariance <- 'Matern5_2'
  }

  else if (covariance %in% c('matern3_2', 'matern_3_2', 'matern32', 'matern1.5', 'Matern3_2')){
    covariance <- 'Matern3_2'
  }

  else if (covariance %in% c('sexp', 'squared_exp', 'pow_exp', 'gaussian', 'Gaussian')){
    covariance <- 'Gaussian'
  }

  else {
    stop('Please provide a valid covariance function for hetGP (Matern5_2, Matern3_2, Gaussian)')
  }

  if (mean_fn == 'linear'){
    linModel <- stats::lm(paste(response, '~', paste(colnames(em_data_input), collapse = '+')), data = em_data)
    em_data_response <- as.numeric(stats::resid(linModel))
  }

  # Other option is to provide a specific formula
  else if (!(mean_fn == 'constant')){
    linModel <- stats::lm(paste(response, '~', mean_fn), data = em_data)
    em_data_response <- as.numeric(stats::resid(linModel))
  }

  # Process em_data to handle replicates
  het_input <- hetGP::find_reps(X = as.matrix(em_data_input), Z = em_data_response)

  # Fit emulator
  em <- hetGP::mleHetGP(X = list(X0 = het_input$X0, Z0 = het_input$Z0, mult = het_input$mult),
                        Z = het_input$Z, covtype = covariance, ...)

  #train_data <- cbind(train_input, train_response)
  #colnames(train_data)[dim(train_data)[2]] <- response
  #validation_data <- cbind(validation_input, validation_response)

  train_data <- em_data[,c(input, ind_response)]

  return(list(em = em,
              method = 'het',
              response = response,
              mean_fn = mean_fn,
              train_data = train_data))
}





#' Building a single GaSP emulator
#'
#' Given emulator assumptions and training data, fits an emulator for the selected output using [RobustGaSP::rgasp()].
#'
#' @param response A string indicating which output is being emulated. Must be consistent with a column of `em_data`.
#' @param em_data Data frame containing training data. As a minimum, requires columns relating to the inputs and the `response` to be emulated.
#' @param input Column indices corresponding to emulator inputs. Defaults to `NULL`, in which case all columns prior to that containing `response` are assumed to be inputs.
#' @param mean_fn The assumed mean function. The default is `constant`, which estimates a constant mean. If `linear`, fits a model with a linear term in each of the inputs. Alternatively, a specific formula can be provided, as long as all inputs included are present in `em_data`.
#' @param covariance Covariance function. Defaults to `matern5_2`.
#' @param nugget Logical, whether to estimate a nugget. Defaults to `TRUE`.
#' @param maxdf maximum number of terms allowed in the mean function, if step used. Defaults to 0.1*size of training data
#' @param ... Other options to pass to [RobustGaSP::rgasp()].
#'
#' @returns \item{em}{The fitted rgasp emulator.}
#' \item{method}{Label indicating that the emulator was fitted with [RobustGaSP::rgasp()].}
#' \item{response}{Name of the emulated output.}
#' \item{mean_fn}{Which mean function was used.}
#' \item{train_data}{The subset of the data that was used to fit the emulator. Unlike `em_data`, this output contains only the columns relating to the emulator inputs and output.}
#'
#' @export
build_gasp <- function(response, em_data, input = NULL, mean_fn = 'constant', covariance = 'matern_5_2', nugget = TRUE, maxdf = NULL, ...){

  n <- nrow(em_data)
  ind_response <- which(colnames(em_data) == response)

  # If inputs not provided explicitly, use all columns before response
  if (is.null(input)){
    input <- 1:(ind_response-1)
  }

  em_data_input <- em_data[,input]
  em_data_response <- em_data[,ind_response]
  train_data <- em_data[,c(input, ind_response)]

  # Convert to correct naming for covariance
  if (covariance %in% c('matern5_2', 'matern_5_2', 'matern52', 'matern2.5', 'Matern5_2')){
    covariance <- 'matern_5_2'
  }

  else if (covariance %in% c('matern3_2', 'matern_3_2', 'matern32', 'matern1.5', 'Matern3_2')){
    covariance <- 'matern_3_2'
  }

  else if (covariance %in% c('sexp', 'squared_exp', 'pow_exp', 'gaussian', 'Gaussian')){
    covariance <- 'pow_exp'
  }

  else {
    stop('Please provide a valid covariance function for rgasp (matern_5_2, matern_3_2, pow_exp)')
  }

  # 'Trend' option defines mean function
  # Default is constant
  if (mean_fn == 'constant'){
    em <- RobustGaSP::rgasp(design = em_data_input, response = em_data_response, kernel_type = covariance, nugget.est = nugget, ...)
  }

  else if (mean_fn == 'linear'){
    # For linear mean, design matrix is columns of 1s followed by design
    X <- cbind(rep(1,n), em_data_input)
    em <- RobustGaSP::rgasp(design = em_data_input, response = em_data_response, trend = as.matrix(X), kernel_type = covariance, nugget.est = nugget, ...)
  }

  # else if (mean_fn == 'lm'){
  #   # In case linear model wasn't fitted with exact same data:
  #   tt <- stats::terms(linModel)
  #   tt <- stats::delete.response(tt)
  #   mm <- stats::model.frame(tt, em_data_input)
  #   X <- stats::model.matrix(tt, mm)
  #   em <- RobustGaSP::rgasp(design = em_data_input, response = em_data_response, trend = as.matrix(X), kernel_type = covariance, nugget.est = nugget, ...)
  # }

  # Other option is to provide a specific formula
  else {
    # Create model matrix
    mm <- stats::model.frame(paste('~', mean_fn), em_data_input)
    X <- stats::model.matrix(mm, em_data_input)
    em <- RobustGaSP::rgasp(design = em_data_input, response = em_data_response, trend = as.matrix(X), kernel_type = covariance, nugget.est = nugget, ...)
  }

  return(list(em = em, method = 'rgasp', response = response, mean_fn = mean_fn, train_data = train_data))
}






#' Building a single GP emulator using dgpsi
#'
#' Given emulator assumptions and training data, fits an emulator for the selected output using [dgpsi::gp()].
#'
#' @param response A string indicating which output is being emulated. Must be consistent with a column of `em_data`.
#' @param em_data Data frame containing training data. As a minimum, requires columns relating to the inputs and the `response` to be emulated.
#' @param input Column indices corresponding to emulator inputs. Defaults to `NULL`, in which case all columns prior to that containing `response` are assumed to be inputs.
#' @param mean_fn The assumed mean function. The default is `constant`, which estimates a constant mean. If `linear`, fits a model with a linear term in each of the inputs. Alternatively, a specific formula can be provided, as long as all inputs included are present in `em_data`.
#' @param covariance Covariance function. Defaults to `matern5_2`.
#' @param nugget Logical, whether to estimate a nugget. Defaults to `TRUE`.
#' @param ... Other options to pass to [dgpsi::gp()].
#'
#' @returns \item{em}{The fitted gp emulator.}
#' \item{method}{Label indicating that the emulator was fitted with [dgpsi::gp()].}
#' \item{response}{Name of the emulated output.}
#' \item{mean_fn}{Which mean function was used.}
#' \item{train_data}{The subset of the data that was used to fit the emulator. Unlike `em_data`, this output contains only the columns relating to the emulator inputs and output.}
#'
#' @export
#'
#' @examples
build_gp <- function(response, em_data, input = NULL, mean_fn = 'constant', covariance = 'matern5_2', nugget = TRUE, ...){

  ind_response <- which(colnames(em_data) == response)

  # If input not provided explicitly, use all columns before response
  if (is.null(input)){
    input <- 1:(ind_response-1)
  }

  em_data_input <- em_data[,input]
  em_data_response <- em_data[,ind_response]

  # Convert to correct naming for covariance
  if (covariance %in% c('matern5_2', 'matern_5_2', 'matern52', 'matern2.5', 'Matern5_2')){
    covariance <- 'matern2.5'
  }

  else if (covariance %in% c('sexp', 'squared_exp', 'pow_exp', 'gaussian', 'Gaussian')){
    covariance <- 'sexp'
  }

  else {
    stop('Please provide a valid covariance function for dgspi::gp (sexp, matern2.5)')
  }

  if (mean_fn == 'linear'){
    linModel <- stats::lm(paste(response, '~', paste(colnames(em_data_input), collapse = '+')), data = em_data)
    em_data_response <- as.numeric(stats::resid(linModel))
  }

  # Other option is to provide a specific formula
  else if (!(mean_fn == 'constant')){
    linModel <- stats::lm(paste(response, '~', mean_fn), data = em_data)
    em_data_response <- as.numeric(stats::resid(linModel))
  }

  # Fit emulator
  em <- dgpsi::gp(as.matrix(em_data_input), em_data_response, name = covariance, nugget_est = nugget, verb = FALSE, ...)

  train_data <- em_data[,c(input, ind_response)]

  return(list(em = em,
              method = 'gp',
              response = response,
              mean_fn = mean_fn,
              train_data = train_data))
}


#' Building a single DGP emulator using dgpsi
#'
#' Given emulator assumptions and training data, fits an emulator for the selected output using [dgpsi::dgp()].
#'
#' @param response A string indicating which output is being emulated. Must be consistent with a column of `em_data`.
#' @param em_data Data frame containing training data. As a minimum, requires columns relating to the inputs and the `response` to be emulated.
#' @param input Column indices corresponding to emulator inputs. Defaults to `NULL`, in which case all columns prior to that containing `response` are assumed to be inputs.
#' @param mean_fn The assumed mean function. The default is `constant`, which estimates a constant mean. If `linear`, fits a model with a linear term in each of the inputs. Alternatively, a specific formula can be provided, as long as all inputs included are present in `em_data`.
#' @param covariance Covariance function. Defaults to `matern5_2`.
#' @param nugget Logical, whether to estimate a nugget. Defaults to `TRUE`.
#' @param vecchia Whether to use the Vecchia approximation. Default is `NULL`, which will automatically apply the approximation if the number of training points is 500+.
#' @param ... Other options to pass to [dgpsi::dgp()].
#'
#' @returns \item{em}{The fitted dgp emulator.}
#' \item{method}{Label indicating that the emulator was fitted with [dgpsi::dgp()].}
#' \item{response}{Name of the emulated output.}
#' \item{mean_fn}{Which mean function was used.}
#' \item{train_data}{The subset of the data that was used to fit the emulator. Unlike `em_data`, this output contains only the columns relating to the emulator inputs and output.}
#'
#' @export
#'
#' @examples
build_dgp <- function(response, em_data, input = NULL, mean_fn = 'constant', covariance = 'matern5_2', nugget = TRUE, vecchia = NULL, ...){

  ind_response <- which(colnames(em_data) == response)

  # If input not provided explicitly, use all columns before response
  if (is.null(input)){
    input <- 1:(ind_response-1)
  }

  em_data_input <- em_data[,input]
  em_data_response <- em_data[,ind_response]

  # Convert to correct naming for covariance
  if (covariance %in% c('matern5_2', 'matern_5_2', 'matern52', 'matern2.5', 'Matern5_2')){
    covariance <- 'matern2.5'
  }

  else if (covariance %in% c('sexp', 'squared_exp', 'pow_exp', 'gaussian', 'Gaussian')){
    covariance <- 'sexp'
  }

  else {
    stop('Please provide a valid covariance function for dgspi::dgp (sexp, matern2.5)')
  }

  if (mean_fn == 'linear'){
    linModel <- stats::lm(paste(response, '~', paste(colnames(em_data_input), collapse = '+')), data = em_data)
    em_data_response <- as.numeric(stats::resid(linModel))
  }

  # Other option is to provide a specific formula
  else if (!(mean_fn == 'constant')){
    linModel <- stats::lm(paste(response, '~', mean_fn), data = em_data)
    em_data_response <- as.numeric(stats::resid(linModel))
  }

  if (is.null(vecchia)){
    vecchia <- ifelse(nrow(em_data) >= 500, TRUE, FALSE)
  }

  # Fit emulator
  em <- dgpsi::dgp(as.matrix(em_data_input), em_data_response, name = covariance, nugget_est = nugget, verb = FALSE, vecchia = vecchia, ...)

  train_data <- em_data[,c(input, ind_response)]

  return(list(em = em,
              method = 'dgp',
              response = response,
              mean_fn = mean_fn,
              train_data = train_data))
}



#' Emulator prediction
#'
#' Wrapper of 1D predict functions, for single or multiple emulators, that returns the expectation and variance at each input vector.
#'
#' @param emulator A single emulator, or list of emulators, usually fitted with [fit_emulators()] or calls of specific functions like [build_gasp()].
#' @param design Input data frame, where each row is a point at which to evaluate the emulators. Must contain named columns for all inputs that were used in training the provided emulators.
#' @param n_cores Number of cores to use for parallel emulator fitting. Defaults to `ceiling(parallel::detectCores()/2)`. To switch from `mclapply` to `lapply`, set to 1.
#'
#' @returns \item{expectation}{A matrix containing emulator expectations, where the rows correspond to the rows of `design`, and the columns correspond to `emulator`.}
#' \item{variance}{A matrix containing emulator variances, arranged in same way as `expectation`.}
#'
#' @export
#'
#' @examples
#' # example code
predict_em <- function(emulator, design, n_cores = ceiling(parallel::detectCores()/2)){

  # Find number of emulators
  if (!(is.null(emulator$method))){
    n_em <- 1
    all_inputs <- colnames(emulator$train_data)[-ncol(emulator$train_data)]
  }

  else {
    n_em <- length(emulator)
    all_inputs <- unlist(lapply(1:n_em, function(k) colnames(emulator[[k]]$train_data)[-ncol(emulator[[k]]$train_data)]))
    all_inputs <- unique(all_inputs)
  }

  # Check all required inputs have been provided
  if (!(all(all_inputs %in% colnames(design)))){
    missing_inputs <- all_inputs[which(!(all_inputs %in% colnames(design)))]
    stop(paste('design is missing the following inputs that were used to train emulator, please provide:', paste(missing_inputs, collapse = ', ')))
  }

  expectation <- variance <- matrix(0, nrow = nrow(design), ncol = n_em)

  if (n_em == 1){
    preds <- predict_single(emulator, design)
    expectation[,1] <- preds$expectation
    variance[,1] <- preds$variance
  }

  else {
    if (n_cores > 1){
      preds <- parallel::mclapply(1:n_em,
                                  function(k) predict_single(emulator[[k]], design),
                                  mc.cores = n_cores)
    }
    else {
      preds <- lapply(1:n_em,
                      function(k) predict_single(emulator[[k]], design))
    }

    for (j in 1:n_em){
      expectation[,j] <- preds[[j]]$expectation
      variance[,j] <- preds[[j]]$variance
    }
  }

  return(list(expectation = expectation,
              variance = variance))
}





#' Single prediction
#'
#' Helper function to allow easier paralellisation of predictions. Not exported, call [predict_em()] instead.
#'
#' @param emulator A single emulator, usually fitted with [fit_emulators()] or calls of specific functions like [build_gasp()].
#' @param design Input data frame, where each row is a point at which to evaluate the emulators. Must contain named columns for all inputs that were used in training the provided emulator.
#'
#' @returns Emulator expectation and variance at each design point.
#'
#' @noRd
predict_single <- function(emulator, design){

  # Check all required inputs have been provided
  all_inputs <- colnames(emulator$train_data)[-ncol(emulator$train_data)]
  if (!(all(all_inputs %in% colnames(design)))){
    missing_inputs <- all_inputs[which(!(all_inputs %in% colnames(design)))]
    stop(paste('design is missing the following inputs that were used to train emulator, please provide:', paste(missing_inputs, collapse = ', ')))
  }

  if (emulator$method == 'rgasp'){
    preds <- predict_gasp(emulator, design)
    preds$expectation <- preds$mean
    preds$variance <- preds$sd^2
  }

  else if (emulator$method == 'dgp-cat'){
    preds <- predict_dgp(emulator, design)
    preds$expectation <- apply(preds$label, 1, mean)
    preds$variance <- apply(preds$label, 1, var)
  }

  else if (emulator$method %in% c('gp', 'dgp')){
    preds <- predict_dgp(emulator, design)
    preds$expectation <- c(preds$mean)
    preds$variance <- c(preds$var)
  }

  else if (emulator$method == 'het'){
    preds <- predict_het(emulator, design)
    preds$expectation <- preds$mean
    preds$variance <- preds$sd2 + preds$nugs
  }

  return(preds)
}





#' Evaluating hetGP emulator predictions
#'
#' Given an object output by [build_het()], makes predictions for a set of inputs.
#'
#' @param emulator A single emulator object output by [build_het()].
#' @param design Input data frame, where each row is a point at which to evaluate the emulator. Must contain named columns for all inputs that were used in training the provided emulator.
#'
#' @returns An object containing the mean, variance (with nugget removed), and nugget variance, at each input location.
#'
#' @export
predict_het <- function(emulator, design){
  # Ensure columns are ordered in the same way as when the emulator was trained
  col_names <- colnames(emulator$train_data)[-ncol(emulator$train_data)]
  design <- design[,col_names]

  #try(hetGP::predict(emulator$em, as.matrix(design)), silent = TRUE)

  if (emulator$mean_fn == 'constant'){
    preds <- predict(emulator$em, as.matrix(design))
  }

  else if (emulator$mean_fn == 'linear'){
    linModel <- stats::lm(paste(emulator$response, '~', paste(colnames(emulator$train_data)[-ncol(emulator$train_data)], collapse = '+')), data = emulator$train_data)
    linPreds <- predict(linModel, design)
    preds <- predict(emulator$em, as.matrix(design))
    preds$mean <- preds$mean + as.numeric(linPreds)
  }

  else {
    linModel <- stats::lm(paste(emulator$response, '~', emulator$mean_fn), data = emulator$train_data)
    linPreds <- predict(linModel, design)
    preds <- predict(emulator$em, as.matrix(design))
    preds$mean <- preds$mean + as.numeric(linPreds)
  }

  return(preds)
}


#' Evaluating GaSP emulator predictions
#'
#' Given an object output by [build_gasp()], makes predictions for a set of inputs.
#'
#' @param emulator A single emulator object output by [build_gasp()].
#' @param design Input data frame, where each row is a point at which to evaluate the emulator. Must contain named columns for all inputs that were used in training the provided emulator.
#'
#' @returns An object containing the mean, standard deviation, and lower and upper bounds of the 95% posterior credible interval (see predict,rgasp-method).
#'
#' @export
predict_gasp <- function(emulator, design){
  # Ensure columns are ordered in the same way as when the emulator was trained
  col_names <- colnames(emulator$train_data)[-ncol(emulator$train_data)]
  design <- design[,col_names]

  if (emulator$mean_fn == 'constant'){
    preds <- predict(emulator$em, design)
  }

  else if (emulator$mean_fn == 'linear'){
    X <- cbind(rep(1,dim(design)[1]), design)
    preds <- predict(emulator$em, design, testing_trend = as.matrix(X))
  }

  else if (emulator$mean_fn == 'lm'){
    tt <- stats::terms(emulator$lm)
    Terms <- stats::delete.response(tt)
    mm <- stats::model.frame(Terms, design, xlev = emulator$lm$xlevels)
    X <- stats::model.matrix(Terms, mm, contrasts.arg = emulator$lm$contrasts)
    preds <- predict(emulator$em, design, testing_trend = as.matrix(X))
  }

  else {
    mm <- stats::model.frame(paste('~', emulator$mean_fn), design)
    X <- stats::model.matrix(mm, design)
    preds <- predict(emulator$em, design, testing_trend = as.matrix(X))
  }

  return(preds)
}




#' Evaluating dgpsi emulator predictions
#'
#' Given an object output by [build_gp()] or [build_dgp()], makes predictions for a set of inputs.
#'
#' @param emulator A single emulator object output by [build_gp()] or [build_dgp()].
#' @param design Input data frame, where each row is a point at which to evaluate the emulator. Must contain named columns for all inputs that were used in training the provided emulator.
#'
#' @returns An object containing the mean and variance at each input location.
#'
#' @export
#'
#' @examples
predict_dgp <- function(emulator, design){
  # Ensure columns are ordered in the same way as when the emulator was trained
  col_names <- colnames(emulator$train_data)[-ncol(emulator$train_data)]
  design <- design[,col_names]

  if (emulator$mean_fn == 'constant'){
    preds <- predict(emulator$em, as.matrix(design))$results
  }

  else if (emulator$mean_fn == 'linear'){
    linModel <- stats::lm(paste(emulator$response, '~', paste(colnames(emulator$train_data)[-ncol(emulator$train_data)], collapse = '+')), data = emulator$train_data)
    linPreds <- predict(linModel, design)
    preds <- predict(emulator$em, as.matrix(design))$results
    preds$mean <- preds$mean + as.numeric(linPreds)
  }

  else {
    linModel <- stats::lm(paste(emulator$response, '~', emulator$mean_fn), data = emulator$train_data)
    linPreds <- predict(linModel, design)
    preds <- predict(emulator$em, as.matrix(design))$results
    preds$mean <- preds$mean + as.numeric(linPreds)
  }

  return(preds)
}




#' Emulator validation
#'
#' Predicting and plotting out-of-sample predictions vs the true output.
#'
#' @param emulator A single emulator, or a list of emulators.
#' @param val_data Data frame of input vectors and true simulator output corresponding to each output in `emulator`. Set of input vectors used to evaluate the emulators, and plot the emulator predictions vs the truth.
#' @param interval Prediction interval to plot as error bars. Defaults to 0.95, can be in (0,1).
#' @param by_index Whether the x axis should be the true simulator output (`FALSE`, the default) or the training point index.
#' @param by_input Whether to additionally produce plots with each input in turn on the x axis. Defaults to `FALSE`.
#' @param obs Observation vector. If provided, adds horizontal and/or vertical lines to show the location of the observation(s) relative to the emulator predictions. Defaults to `NULL`.
#' @param obs_var Observation variance vector. If provided, adds horizontal and/or vertical dashed lines representing 100*interval % uncertainty around the observation(s), assuming Normality. Defaults to `NULL`.
#' @param n_cores Number of cores to use for parallel emulator fitting. Defaults to `ceiling(parallel::detectCores()/2)`. To switch from `mclapply` to `lapply`, set to 1.
#'
#' @returns
#' @export
#'
#' @examples
validate <- function(emulator, val_data, interval = 0.95, by_index = FALSE, by_input = FALSE, obs = NULL, obs_var = NULL, n_cores = ceiling(parallel::detectCores()/2)){

  if (interval <= 0 | interval >= 1){
    stop('interval must be between 0 and 1')
  }

  # Find number of emulators
  if (!(is.null(emulator$method))){
    n_em <- 1
  }

  else {
    n_em <- length(emulator)
  }

  if (!(is.null(obs))){
    if (!(length(obs) == n_em)){
      stop('Number of observations must be the same as number of emulators.')
    }
  }

  if (is.null(obs) & !(is.null(obs_var))){
    stop('If provide obs_var, also need to provide obs.')
  }

  if (!(is.null(obs_var))){
    if (!(length(obs_var) == n_em)){
      stop('Number of observation variances must be the same as number of emulators.')
    }
  }

  # List emulator types (if any are dgp, don't use mclapply later)
  if (n_em > 1){
    em_types <- unlist(lapply(1:n_em, function(k) emulator[[k]]$method))
  }

  if (n_em == 1){
    plot <- validate_single(emulator, val_data, interval = interval, by_index = by_index, by_input = by_input, obs = obs, obs_var = obs_var)
  }

  else if (any(em_types %in% c('gp', 'dgp'))){
    plot <- lapply(1:n_em,
                   function(k) validate_single(emulator[[k]], val_data, interval = interval, by_index = by_index, by_input = by_input, obs = obs[k], obs_var = obs_var[k]))
  }

  else {
    if (n_cores > 1){
      plot <- parallel::mclapply(1:n_em,
                                 function(k) validate_single(emulator[[k]], val_data, interval = interval, by_index = by_index, by_input = by_input, obs = obs[k], obs_var = obs_var[k]),
                                 mc.cores = n_cores)
    }
    else {
      plot <- lapply(1:n_em,
                     function(k) validate_single(emulator[[k]], val_data, interval = interval, by_index = by_index, by_input = by_input, obs = obs[k], obs_var = obs_var[k]))
    }
  }

  if (n_em > 1 & !(by_input)){
    print(cowplot::plot_grid(plotlist = plot))
  }

  else if (n_em > 1 & by_input) {
    print(cowplot::plot_grid(plotlist = lapply(1:n_em, function(k) plot[[k]]$plot)))
  }

  return(plot)
}





#' Given a validation dataset, predicts and plots the mean and 95% uncertainty interval against the true output
#'
#' @param emulator either a single output from [build_gasp()], or a list of emulators
#' @param val_data a validation data frame containing inputs and true output
#' @param interval Prediction interval to plot as error bars. Defaults to 0.95, can be in (0,1).
#' @param by_index Whether the x axis should be the true simulator output (`FALSE`, the default) or the training point index.
#' @param by_input Whether to additionally produce plots with each input in turn on the x axis. Defaults to `FALSE`.
#' @param obs Observation vector. If provided, adds horizontal and/or vertical lines to show the location of the observation(s) relative to the emulator predictions. Defaults to `NULL`.
#' @param obs_var Observation variance vector. If provided, adds horizontal and/or vertical dashed lines representing 100*interval % uncertainty around the observation(s), assuming Normality. Defaults to `NULL`.
#'
#' @returns Plot(s).
#'
#' @noRd
validate_single <- function(emulator, val_data, interval = 0.95, by_index = FALSE, by_input = FALSE, obs = NULL, obs_var = NULL){

  if (interval <= 0 | interval >= 1){
    stop('interval must be between 0 and 1')
  }

  interval <- c((1-interval)/2, 1 - (1-interval)/2)

  val_data <- val_data[,colnames(emulator$train_data)]
  resp_ind <- ncol(val_data)
  design <- val_data[,-resp_ind]
  response <- val_data[,resp_ind]

  # If only 1 input, make sure formatted properly
  if (ncol(emulator$train_data) == 2){
    design <- as.matrix(design, ncol = 1)
    colnames(design) <- colnames(emulator$train_data)[1]
  }

  if (emulator$method == 'rgasp'){
    preds <- predict_gasp(emulator, design)
    preds$lower95 <- preds$upper95 <- NULL
    preds$lower <- preds$mean + stats::qnorm(interval[1])*preds$sd
    preds$upper <- preds$mean + stats::qnorm(interval[2])*preds$sd
    preds$sd <- NULL
  }

  if (emulator$method %in% c('gp', 'dgp')){
    preds <- predict_dgp(emulator, design)
    preds$lower <- preds$mean + stats::qnorm(interval[1])*sqrt(preds$var)
    preds$upper <- preds$mean + stats::qnorm(interval[2])*sqrt(preds$var)
    preds$var <- preds$M <- NULL
  }

  if (emulator$method == 'het'){
    preds <- predict_het(emulator, design)
    vars <- preds$sd2 + preds$nugs
    preds$lower <- preds$mean + stats::qnorm(interval[1])*sqrt(vars)
    preds$upper <- preds$mean + stats::qnorm(interval[2])*sqrt(vars)
    preds$sd2var <- preds$cov <- preds$sd2 <- preds$nugs <- NULL
  }

  upp <- max(c(preds$upper, response))
  low <- min(c(preds$lower, response))
  preds$truth <- response

  preds$In95 <- preds$truth >= preds$lower & preds$truth <= preds$upper
  perc_outside <- round(sum(preds$In95 == FALSE) / length(preds$In95) * 100, 1)

  cols <- c('darkgrey', viridis::viridis(100)[31], viridis::viridis(100)[81])
  # Ensuring good points still coloured green if no points outside
  if (perc_outside == 0){
    cols[2:3] <- cols[3]
  }

  if (by_index){
    preds$ind <- 1:length(preds$mean)
    plot1 <- ggplot(as.data.frame(preds), aes(x = .data$ind, y = .data$mean)) +
      geom_errorbar(aes(ymin = .data$lower, ymax = .data$upper), col = cols[1]) +
      geom_point(col = cols[1]) +
      geom_point(aes(x = .data$ind, y = .data$truth, col = .data$In95)) +
      scale_colour_manual(values = c(cols[2:3])) +
      labs(y = 'Prediction', x = 'Index', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot1 <- plot1 + geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  else {
    plot1 <- ggplot(as.data.frame(preds), aes(x = .data$truth, y = .data$mean, col = .data$In95)) +
      geom_errorbar(aes(ymin = .data$lower, ymax = .data$upper), col = cols[1]) +
      geom_point() +
      scale_colour_manual(values = c(cols[2:3])) +
      geom_abline(slope = 1, alpha = 0.6) +
      labs(y = 'Prediction', x = 'True Output', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  if (by_input){
    plot_df <- data.frame(design, as.data.frame(preds))
    plot_df$ind <- NULL
    plot_df <- reshape2::melt(plot_df, id.vars = c('mean', 'lower', 'upper', 'truth', 'In95'))
    plot2 <- ggplot(plot_df, aes(x = .data$value, y = .data$mean)) +
      geom_errorbar(aes(ymin = .data$lower, ymax = .data$upper), col = cols[1]) +
      geom_point(col = cols[1]) +
      geom_point(aes(x = .data$value, y = .data$truth, col = .data$In95)) +
      facet_wrap(vars(.data$variable), scales = 'free_x') +
      scale_colour_manual(values = c(cols[2:3])) +
      labs(y = 'Prediction', x = 'Input', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot2 <- plot2 + geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot2 <- plot2 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  if (by_input == FALSE){
    return(plot1)
  }

  else{
    return(list(plot = plot1,
                input = plot2))
  }
}







#' Emulator leave-one-out predictions
#'
#' Plotting emulator leave-one-out predictions vs the true output.
#'
#' @param emulator A single emulator, or a list of emulators.
#' @param interval Prediction interval to plot as error bars. Defaults to 0.95, can be in (0,1).
#' @param by_index Whether the x axis should be the true simulator output (`FALSE`, the default) or the training point index.
#' @param by_input Whether to additionally produce plots with each input in turn on the x axis. Defaults to `FALSE`.
#' @param obs Observation vector. If provided, adds horizontal and/or vertical lines to show the location of the observation(s) relative to the emulator predictions. Defaults to `NULL`.
#' @param obs_var Observation variance vector. If provided, adds horizontal and/or vertical dashed lines representing 100*interval % uncertainty around the observation(s), assuming Normality. Defaults to `NULL`.
#' @param n_cores Number of cores to use for parallel emulator fitting. Defaults to `ceiling(parallel::detectCores()/2)`. To switch from `mclapply` to `lapply`, set to 1.
#'
#' @returns Leave-one-out plots for each emulator.
#' @export
#'
#' @examples
leave_one_out <- function(emulator, interval = 0.95, by_index = FALSE, by_input = FALSE, obs = NULL, obs_var = NULL, n_cores = ceiling(parallel::detectCores()/2)){

  # Find number of emulators
  if (!(is.null(emulator$method))){
    n_em <- 1
  }

  else {
    n_em <- length(emulator)
  }

  if (!(is.null(obs))){
    if (!(length(obs) == n_em)){
      stop('Number of observations must be the same as number of emulators.')
    }
  }

  if (is.null(obs) & !(is.null(obs_var))){
    stop('If provide obs_var, also need to provide obs.')
  }

  if (!(is.null(obs_var))){
    if (!(length(obs_var) == n_em)){
      stop('Number of observation variances must be the same as number of emulators.')
    }
  }

  # List emulator types (if any are dgp, don't use mclapply later)
  if (n_em > 1){
    em_types <- unlist(lapply(1:n_em, function(k) emulator[[k]]$method))
  }

  if (n_em == 1){
    plot <- leave_one_out_single(emulator, interval = interval, by_index = by_index, by_input = by_input, obs = obs, obs_var = obs_var)
  }

  else if (any(em_types %in% c('gp', 'dgp'))){
    plot <- lapply(1:n_em,
                   function(k) leave_one_out_single(emulator[[k]], interval = interval, by_index = by_index, by_input = by_input, obs = obs[k], obs_var = obs_var[k]))
  }

  else {
    if (n_cores > 1){
      plot <- parallel::mclapply(1:n_em,
                                 function(k) leave_one_out_single(emulator[[k]], interval = interval, by_index = by_index, by_input = by_input, obs = obs[k], obs_var = obs_var[k]),
                                 mc.cores = n_cores)
    }
    else {
      plot <- lapply(1:n_em,
                     function(k) leave_one_out_single(emulator[[k]], interval = interval, by_index = by_index, by_input = by_input, obs = obs[k], obs_var = obs_var[k]))
    }
  }

  if (n_em > 1 & !(by_input)){
    print(cowplot::plot_grid(plotlist = plot))
  }

  else if (n_em > 1 & by_input) {
    print(cowplot::plot_grid(plotlist = lapply(1:n_em, function(k) plot[[k]]$plot)))
  }

  return(plot)
}






#' A single leave-one-out prediction
#'
#'
#'
#' @param emulator A single emulator.
#' @param interval Prediction interval to plot as error bars. Defaults to 0.95, can be in (0,1).
#' @param by_index Whether the x axis should be the true simulator output (`FALSE`, the default) or the training point index.
#' @param by_input Whether to additionally produce plots with each input in turn on the x axis. Defaults to `FALSE`.
#' @param obs Observation vector. If provided, adds horizontal and/or vertical lines to show the location of the observation(s) relative to the emulator predictions. Defaults to `NULL`.
#' @param obs_var Observation variance vector. If provided, adds horizontal and/or vertical dashed lines representing 100*interval % uncertainty around the observation(s), assuming Normality. Defaults to `NULL`.
#'
#' @returns Leave-one-out plot(s).
#'
#' @noRd
leave_one_out_single <- function(emulator, interval = 0.95, by_index = FALSE, by_input = FALSE, obs = NULL, obs_var = NULL){

  if (interval <= 0 | interval >= 1){
    stop('interval must be between 0 and 1')
  }

  interval <- c((1-interval)/2, 1 - (1-interval)/2)

  response <- emulator$train_data[,dim(emulator$train_data)[2]]

  if (emulator$method == 'rgasp'){
    loo_preds <- RobustGaSP::leave_one_out_rgasp(emulator$em)
    loo_preds$lower <- loo_preds$mean + stats::qnorm(interval[1])*loo_preds$sd
    loo_preds$upper <- loo_preds$mean + stats::qnorm(interval[2])*loo_preds$sd
    loo_preds$sd <- NULL
  }

  if (emulator$method %in% c('gp', 'dgp')){
    loo_preds <- dgpsi::validate(emulator$em, verb = FALSE)$loo

    if (emulator$mean_fn == 'linear'){
      linModel <- stats::lm(paste(emulator$response, '~', paste(colnames(emulator$train_data)[-ncol(emulator$train_data)], collapse = '+')), data = emulator$train_data)
      linPreds <- predict(linModel)
      loo_preds$mean <- loo_preds$mean + as.numeric(linPreds)
    }

    else if (!(emulator$mean_fn == 'constant')) {
      linModel <- stats::lm(paste(emulator$response, '~', emulator$mean_fn), data = emulator$train_data)
      linPreds <- predict(linModel)
      loo_preds$mean <- loo_preds$mean + as.numeric(linPreds)
    }

    loo_preds$lower <- loo_preds$mean + stats::qnorm(interval[1])*loo_preds$std
    loo_preds$upper <- loo_preds$mean + stats::qnorm(interval[2])*loo_preds$std
    loo_preds$M <- loo_preds$x_train <- loo_preds$y_train <- loo_preds$std <- loo_preds$rmse <- loo_preds$nrmse <- NULL
  }

  if (emulator$method == 'het'){
    loo_preds <- hetGP::LOO_preds(emulator$em)

    if (emulator$mean_fn == 'linear'){
      linModel <- stats::lm(paste(emulator$response, '~', paste(colnames(emulator$train_data)[-ncol(emulator$train_data)], collapse = '+')), data = emulator$train_data)
      linPreds <- predict(linModel)
      loo_preds$mean <- loo_preds$mean + as.numeric(linPreds)
    }

    else if (!(emulator$mean_fn == 'constant')) {
      linModel <- stats::lm(paste(emulator$response, '~', emulator$mean_fn), data = emulator$train_data)
      linPreds <- predict(linModel)
      loo_preds$mean <- loo_preds$mean + as.numeric(linPreds)
    }

    loo_preds$lower <- loo_preds$mean + stats::qnorm(interval[1])*sqrt(loo_preds$sd2)
    loo_preds$upper <- loo_preds$mean + stats::qnorm(interval[2])*sqrt(loo_preds$sd2)
    loo_preds$sd2 <- NULL
  }

  loo_preds$truth <- response
  upp <- max(c(loo_preds$upper, response))
  low <- min(c(loo_preds$lower, response))

  loo_preds$In95 <- loo_preds$truth >= loo_preds$lower & loo_preds$truth <= loo_preds$upper
  perc_outside <- round(sum(loo_preds$In95 == FALSE) / length(loo_preds$In95) * 100, 1)

  cols <- c('darkgrey', viridis::viridis(100)[31], viridis::viridis(100)[81])
  # Ensuring good points still coloured green if no points outside
  if (perc_outside == 0){
    cols[2:3] <- cols[3]
  }

  if (by_index){
    loo_preds$ind <- 1:length(loo_preds$mean)
    plot1 <- ggplot(as.data.frame(loo_preds), aes(x = .data$ind, y = .data$mean)) +
      geom_errorbar(aes(ymin = .data$lower, ymax = .data$upper), col = cols[1]) +
      geom_point(col = cols[1]) +
      geom_point(aes(x = .data$ind, y = .data$truth, col = .data$In95)) +
      scale_colour_manual(values = c(cols[2:3])) +
      labs(y = 'Prediction', x = 'Index', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot1 <- plot1 + geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  else {
    plot1 <- ggplot(as.data.frame(loo_preds), aes(x = .data$truth, y = .data$mean, col = .data$In95)) +
      geom_errorbar(aes(ymin = .data$lower, ymax = .data$upper), col = cols[1]) +
      geom_point() +
      scale_colour_manual(values = c(cols[2:3])) +
      geom_abline(slope = 1, alpha = 0.6) +
      labs(y = 'Prediction', x = 'True Output', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  if (by_input){
    plot_df <- data.frame(emulator$train_data[,-ncol(emulator$train_data)], as.data.frame(loo_preds))
    plot_df$ind <- NULL
    plot_df <- reshape2::melt(plot_df, id.vars = c('mean', 'lower', 'upper', 'truth', 'In95'))
    plot2 <- ggplot(plot_df, aes(x = .data$value, y = .data$mean)) +
      geom_errorbar(aes(ymin = .data$lower, ymax = .data$upper), col = cols[1]) +
      geom_point(col = cols[1]) +
      geom_point(aes(x = .data$value, y = .data$truth, col = .data$In95)) +
      facet_wrap(vars(.data$variable), scales = 'free_x') +
      scale_colour_manual(values = c(cols[2:3])) +
      labs(y = 'Prediction', x = 'Input', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot2 <- plot2 + geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot2 <- plot2 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  if (by_input == FALSE){
    return(plot1)
  }

  else{
    return(list(plot = plot1,
                input = plot2))
  }
}




#' Validating predictions based on aggregations
#'
#' For a set of samples, and chosen output indices/locations, compares the emulator expectation and variance for this subset to the true values
#'
#' @param emulator A single emulator, or a list of emulators.
#' @param design Data frame of input vectors and true simulator output corresponding to each output in `emulator`. Set of input vectors used to evaluate the emulators, and plot the emulator predictions vs the truth.
#' @param data_basis Output of [create_data_basis()]
#' @param interval Prediction interval to plot as error bars. Defaults to 0.95, can be in (0,1).
#' @param output_inds Indices of locations (across the output field) to average over. Defaults to `NULL`, which uses all outputs
#' @param data_inds Which (simulation) data to plot, corresponding to the columns of `data` or `data$centred_field`. If `NULL`, plots all contained in `data_basis`.
#' @param plot_sum Whether to plot as the sum or mean (default).
#' @param by_index Whether the x axis should be the true simulator output (`FALSE`, the default) or the training point index.
#' @param obs Observation vector. If provided, adds horizontal and/or vertical lines to show the location of the observation(s) relative to the emulator predictions. Defaults to `NULL`.
#' @param obs_var Observation variance vector. If provided, adds horizontal and/or vertical dashed lines representing 100*interval % uncertainty around the observation(s), assuming Normality. Defaults to `NULL`.
#' @param ns Number of samples. Defaults to 1000.
#'
#' @returns Validation plot comparing truth and emulator samples
#'
#' @export
validate_summary <- function(emulator, design, data_basis, interval = 0.95, output_inds = NULL, data_inds = NULL, plot_sum = FALSE, by_index = FALSE, obs = NULL, obs_var = NULL, ns = 1000){

  if (interval <= 0 | interval >= 1){
    stop('interval must be between 0 and 1')
  }

  interval <- c((1-interval)/2, 1 - (1-interval)/2)

  if (is.null(data_inds)){
    data_inds <- 1:nrow(design)
  }

  else if (!(nrow(design) == length(data_inds))) {
    stop('Mismatch between number of rows of design and number of indices in data_inds')
  }

  # Predict
  preds <- predict_em(emulator, design)

  # Draw samples
  Samples <- sample_basis_em(data_basis, predictions = preds, ns = ns)

  # Construct truth
  Truth <- data_basis$centred_field[,data_inds] + data_basis$ensemble_mean

  ell <- dim(Samples)[1]
  ns <- dim(Samples)[2]

  # If not provided with a subset of locations, use all
  if (is.null(output_inds)){
    output_inds <- 1:ell
  }

  # Find average or sum across output_inds for each sample, run
  if (plot_sum){
    SamplesSummary <- apply(Samples[output_inds,,], c(2,3), sum)

    if (!(is.null(obs))){
      obs <- sum(obs[output_inds])
    }
  }

  else {
    SamplesSummary <- apply(Samples[output_inds,,], c(2,3), mean)

    if (!(is.null(obs))){
      obs <- mean(obs[output_inds])
    }
  }

  # Find mean/95% interval of averages for plotting
  SamplesMean <- apply(SamplesSummary, 2, mean)
  SamplesLower <- apply(SamplesSummary, 2, stats::quantile, prob = interval[1])
  SamplesUpper <- apply(SamplesSummary, 2, stats::quantile, prob = interval[2])

  if (!(nrow(Truth) == length(output_inds))){
    Truth <- Truth[output_inds,]
  }

  if (length(output_inds) == 1){
    TruthMean <- Truth
  }

  else {
    if (plot_sum){
      TruthMean <- apply(Truth, 2, sum)
    }
    else {
      TruthMean <- apply(Truth, 2, mean)
    }
  }

  plot_df <- data.frame(Mean = SamplesMean,
                        Lower = SamplesLower,
                        Upper = SamplesUpper,
                        Truth = TruthMean)

  plot_df$In95 <- plot_df$Truth >= plot_df$Lower & plot_df$Truth <= plot_df$Upper
  perc_outside <- round(sum(plot_df$In95 == FALSE) / length(plot_df$In95) * 100, 1)

  cols <- c('darkgrey', viridis::viridis(100)[31], viridis::viridis(100)[81])
  # Ensuring good points still coloured green if no points outside
  if (perc_outside == 0){
    cols[2:3] <- cols[3]
  }

  if (by_index){
    plot_df$ind <- 1:length(plot_df$Mean)
    plot <- ggplot(plot_df, aes(.data$ind, .data$Mean)) +
      geom_errorbar(aes(ymin = .data$Lower, ymax = .data$Upper), col = cols[1]) +
      geom_point(col = cols[1]) +
      geom_point(aes(x = .data$ind, y = .data$Truth, col = .data$In95)) +
      scale_colour_manual(values = c(cols[2:3])) +
      labs(y = 'Prediction', x = 'Index', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot <- plot + geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  else {
    plot <- ggplot(plot_df, aes(.data$Truth, .data$Mean, col = .data$In95)) +
      geom_errorbar(aes(ymin = .data$Lower, ymax = .data$Upper), col = cols[1]) +
      geom_point() +
      scale_colour_manual(values = c(cols[2:3])) +
      ggplot2::geom_abline(slope = 1, alpha = 0.6) +
      labs(y = 'Prediction', x = 'True Output', title = paste0('Outside ', 100*diff(interval), '% = ', perc_outside, '%')) +
      theme_bw() +
      theme(legend.position = 'none')

    if (!(is.null(obs))){
      plot <- plot +
        geom_hline(aes(yintercept = as.numeric(obs)), alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs)), alpha = 0.5)
    }

    if (!(is.null(obs_var))){
      plot1 <- plot1 +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_hline(aes(yintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs) + stats::qnorm(interval[1])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5) +
        geom_vline(aes(xintercept = as.numeric(obs) + stats::qnorm(interval[2])*as.numeric(sqrt(obs_var))), linetype = 'dashed', alpha = 0.5)
    }
  }

  return(plot)
}


#' Sampling from basis emulator
#'
#' Takes mean/variance from set of basis emulators and samples reconstructed fields
#'
#' @param data_basis Object containing the basis used in emulation (`$basis`), of which the first q columns should relate to the q columns of `predictions$expectation` and `predictions$variance`.
#' @param predictions A list containing components `$expectation` and `$variance`, where each provide the emulator expectation/variance for a set of inputs, where the rows contains the expectations/variances for different inputs, and the columns contain the q emulated basis vectors. The output of [predict_em()] can be provided here.
#' @param emulator A list of emulators for the leading $q$ coefficients of data_basis$basis. If `predictions` are provided, `emulator` is ignored.
#' @param design Input data frame, where each row is a point at which to evaluate the emulators. Must contain named columns for all inputs that were used in training the provided emulators. If `predictions` are provided, `design` is ignored.
#' @param ns Number of samples for each input. Defaults to 100.
#' @param add_mean Whether to add the mean (default), or return centred samples.
#' @param return_all Whether to return all samples (default), or only summaries.
#' @param basis_uncertainty Whether to include basis uncertainty (default).
#' @param ... Options to pass to [project()]
#'
#' @returns description
#'
#' @export
sample_basis_em <- function(data_basis, predictions = NULL, emulator = NULL, design = NULL, ns = 100, add_mean = TRUE, return_all = TRUE, basis_uncertainty = TRUE, ...){

  # Check provided with emulator and design if don't already have predictons
  if (is.null(predictions)){
    if (is.null(emulator)){
      stop('Must provide both an emulator and design, or a set of predictions')
    }

    if (is.null(design)){
      stop('Must provide both an emulator and design, or a set of predictions')
    }
  }

  # If don't have predictions, create
  if (is.null(predictions)){
    predictions <- predict_em(emulator, design)
  }

  n <- nrow(predictions$expectation)
  q <- ncol(predictions$expectation)

  if (is.null(n)){ # i.e. a single vector has been provided
    n <- 1
    q <- length(predictions$expectation)
  }

  ell <- nrow(data_basis$basis)
  Basis <- data_basis$basis[,1:q]

  if (add_mean){
    mu <- data_basis$ensemble_mean
  }
  else {
    mu <- 0*data_basis$ensemble_mean
  }

  if (basis_uncertainty){
    BasMinusQ <- data_basis$basis[,-(1:q)] # get deleted vectors
    DeletedCoeffs <- project(data_basis$centred_field, BasMinusQ, ...) # project onto these vectors
    EstVar <- apply(DeletedCoeffs, 2, stats::var) # variance on these vectors

    # Want full basis when reconstructing now
    Basis <- data_basis$basis

    # Append zero means and these variances to $expectation, $variance
    if (n == 1){
      predictions$expectation <- c(predictions$expectation, rep(0, ncol(Basis)-q))
      predictions$variance <- c(predictions$variance, EstVar)
    }

    if (n > 1){
      predictions$expectation <- cbind(predictions$expectation, matrix(0, n, ncol(Basis) - q))
      predictions$variance <- cbind(predictions$variance, matrix(rep(EstVar, each = n), n, ncol(Basis) - q))
    }

    q <- ncol(Basis)
  }

  if (n == 1){
    samp <- matrix(stats::rnorm(q*ns,
                                mean = rep(predictions$expectation),
                                sd = rep(sqrt(predictions$variance))), nrow = ns, byrow = TRUE)
    em_samp <- mu + Basis %*% t(samp)
  }

  if (n > 1){
    em_samp <- array(0, dim = c(ell, ns, n))
    for (i in 1:n){
      samp <- matrix(stats::rnorm(q*ns,
                                  mean = rep(predictions$expectation[i,]),
                                  sd = rep(sqrt(predictions$variance[i,]))), nrow = ns, byrow = TRUE)
      em_samp[,,i] <- mu + Basis %*% t(samp)
    }
  }

  if (return_all){
    return(em_samp)
  }

  else {

    if (n == 1){
      samp_mean <- apply(em_samp, 1, mean)
      lower <- apply(em_samp, 1, stats::quantile, probs = 0.025)
      upper <- apply(em_samp, 1, stats::quantile, probs = 0.975)
    }

    if (n > 1){
      samp_mean <- apply(em_samp, c(1,3), mean)
      lower <- apply(em_samp, c(1,3), stats::quantile, probs = 0.025)
      upper <- apply(em_samp, c(1,3), stats::quantile, probs = 0.975)
    }

    return(list(mean = samp_mean,
                lower = lower,
                upper = upper))
  }
}




#' Sampling from independent emulators
#'
#'
#'
#' @param predictions A list containing components `$expectation` and `$variance`, where each provide the emulator expectation/variance for a set of inputs, where the rows contains the expectations/variances for different inputs, and the columns contain the q emulated basis vectors. The output of [predict_em()] can be provided here.
#' @param emulator A list of emulators for the leading $q$ coefficients of data_basis$basis. If `predictions` are provided, `emulator` is ignored.
#' @param design Input data frame, where each row is a point at which to evaluate the emulators. Must contain named columns for all inputs that were used in training the provided emulators. If `predictions` are provided, `design` is ignored.
#' @param ns Number of samples for each input. Defaults to 100.
#' @param return_all Whether to return all samples (default), or only summaries.
#'
#' @returns description
#'
#' @export
sample_ind_em <- function(predictions = NULL, emulator = NULL, design = NULL, ns = 100, return_all = TRUE){

  # Check provided with emulator and design if don't already have predictons
  if (is.null(predictions)){
    if (is.null(emulator)){
      stop('Must provide both an emulator and design, or a set of predictions')
    }

    if (is.null(design)){
      stop('Must provide both an emulator and design, or a set of predictions')
    }
  }

  # If don't have predictions, create
  if (is.null(predictions)){
    predictions <- predict_em(emulator, design)
  }

  n <- nrow(predictions$expectation)
  ell <- ncol(predictions$expectation)

  if (is.null(n)){ # i.e. a single vector has been provided
    n <- 1
    ell <- length(predictions$expectation)
  }

  if (n == 1){
    em_samp <- matrix(stats::rnorm(ell*ns,
                                   mean = rep(predictions$expectation, each = ns),
                                   sd = rep(sqrt(predictions$variance), each = ns)), nrow = ell, byrow = TRUE)
  }

  else if (n > 1){
    em_samp <- array(0, dim = c(ell, ns, n))
    for (i in 1:n){
      em_samp[,,i] <- matrix(stats::rnorm(ell*ns,
                                          mean = rep(predictions$expectation[i,], each = ns),
                                          sd = rep(sqrt(predictions$variance[i,]), each = ns)), nrow = ell, byrow = TRUE)
    }
  }

  if (return_all){
    return(em_samp)
  }

  else {

    if (n == 1){
      samp_mean <- apply(em_samp, 1, mean)
      lower <- apply(em_samp, 1, stats::quantile, probs = 0.025)
      upper <- apply(em_samp, 1, stats::quantile, probs = 0.975)
    }

    if (n > 1){
      samp_mean <- apply(em_samp, c(1,3), mean)
      lower <- apply(em_samp, c(1,3), stats::quantile, probs = 0.025)
      upper <- apply(em_samp, c(1,3), stats::quantile, probs = 0.975)
    }

    return(list(mean = samp_mean,
                lower = lower,
                upper = upper))
  }
}



