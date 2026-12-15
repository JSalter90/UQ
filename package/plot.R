#' Plotting basis vectors
#'
#' Plots the first q basis vectors
#'
#' @param data_basis Output of [create_data_basis()]
#' @param q The number of basis vectors to plot, defaults to 9.
#' @param output_inds A vector of indices indicating which dimensions to plot. Defaults to `NULL`, which plots all \eqn{\ell} outputs.
#'
#' @returns Plotted basis vectors.
#'
#' @export
plot_basis <- function(data_basis, q = 9, output_inds = NULL){

  # Dimension of basis
  ell <- nrow(data_basis$basis)

  # If a specific subset hasn't been selected, use all ell dimensions
  if (is.null(output_inds)){
    output_inds <- 1:ell
  }

  if (any(output_inds > ell)){
    stop('Selected output_inds contain indices larger than the size of the data')
  }

  # Extract dimension names and locations from data_basis
  input_names <- colnames(data_basis$output_grid)
  input_values <- data_basis$output_grid[output_inds,]

  # If not provided, set
  if (is.null(input_names)){
    input_names <- 'Input'
  }

  if (is.null(input_values)){
    input_values <- output_inds
  }

  # Flag for whether the 2nd dimension relates to grid values or multiple variables
  if (length(input_names) > 1){
    multi_var <- ifelse(length(unique(input_values[,2])) < 10, TRUE, FALSE)
  }

  if (length(input_names) == 1){
    plot_df <- data.frame(Input = input_values,
                          Vector = rep(1:q, each = length(output_inds)),
                          Weight = c(data_basis$basis[output_inds,1:q]))

    plot <- ggplot(plot_df, aes(x = .data$Input, y = .data$Weight)) +
      geom_line() +
      facet_wrap(vars(.data$Vector)) +
      labs(x = input_names) +
      theme_bw() +
      theme(legend.position = 'none')
  }

  else if (length(input_names) == 2 & !multi_var){
    plot_df <- data.frame(Input1 = input_values[,1],
                          Input2 = input_values[,2],
                          Vector = rep(1:q, each = length(output_inds)),
                          Weight = c(data_basis$basis[output_inds,1:q]))

    plot <- ggplot(plot_df, aes(.data$Input1, .data$Input2, fill = .data$Weight)) +
      geom_tile() +
      facet_wrap(vars(.data$Vector)) +
      labs(x = input_names[1], y = input_names[2]) +
      ggplot2::scale_fill_gradient2(low = 'blue', mid = 'white', high = 'red') +
      theme_bw()
  }

  else if (length(input_names) == 2 & multi_var){
    plot_df <- data.frame(Input = input_values[,1],
                          Variable = input_values[,2],
                          Vector = rep(1:q, each = length(output_inds)),
                          Weight = c(data_basis$basis[output_inds,1:q]))

    plot <- ggplot(plot_df, aes(.data$Input, .data$Weight)) +
      geom_line() +
      facet_grid(.data$Variable ~ .data$Vector) +
      labs(x = input_names[1]) +
      theme_bw()
  }

  else if (length(input_names) == 3){


  }

  return(plot)
}




# Extend to 2D, in which case need to select inds

# Adding obs only works where 1D profiles, not 2D output. But could add as a panel?

#' Plotting simulations
#'
#' Plots set of simulations, whether the output of a simulation is a single 1D profile, multiple 1D profiles, or a 2D field.
#'
#' @param data Either an ell x n matrix or data frame, where the rows correspond to output dimensions and columns correspond to different simulations, or the output of [create_data_basis()]
#' @param output_grid Optional. Provides labels for each input, which are used to determine whether to plot as a single curve, multiple curves, or a 2D field.
#' @param add_mean Whether to add the mean (default), or plot the centred data.
#' @param data_inds Which (simulation) data to plot, corresponding to the columns of `data` or `data$centred_field`. If `NULL`, plots all contained in `data_basis`.
#' @param output_inds Which output locations to plot, corresponding to the rows of `data` or `data$centred_field` If `NULL`, plots all.
#' @param obs Optional. If provided, a vector with length equal to the number of rows of `data` or `data$centred_field`, to be plotted in red over the other simulations.
#' @param mean_only If `TRUE`, plots the ensemble mean instead of every simulation.
#' @param col_vec Optional. If provided, gives a colour scale for the different simulations. Should be a vector with length equal to the number of columns of `data$centred_field`. Can be a continuous set of values or a factor with any number of levels.
#'
#' @returns Plot of simulator output.
#'
#' @export
plot_data <- function(data, output_grid = NULL, add_mean = TRUE, data_inds = NULL, output_inds = NULL, obs = NULL, mean_only = FALSE, col_vec = NULL){

  # If a matrix is provided
  if (is.matrix(data) | is.data.frame(data)){
    if (is.data.frame(data)){
      data <- as.matrix(data)
    }
    ell <- nrow(data)
    n <- ncol(data)
    EnsMean <- apply(data, 1, mean)
    SimOutput <- data
    # If want to plot centred, remove mean
    if (!(add_mean)){
      SimOutput <- SimOutput - EnsMean
    }
    DB <- FALSE
  }

  # If data_basis is provided
  else {
    ell <- nrow(data$basis)
    n <- ncol(data$centred_field)
    EnsMean <- data$ensemble_mean
    SimOutput <- data$centred_field
    DB <- TRUE
  }

  # If a specific subset hasn't been selected, use all ell dimensions
  if (is.null(output_inds)){
    output_inds <- 1:ell
  }

  if (any(output_inds > ell)){
    stop('Selected output_inds contain indices larger than the size of the data')
  }

  # If a specific subset hasn't been selected, plot all n outputs in data_basis$centred_field
  if (is.null(data_inds)){
    data_inds <- 1:n
  }

  if (any(data_inds > n)){
    stop('Selected data_inds contain indices larger than the number of available simulations')
  }

  # Extract dimension names and locations
  if (!(is.null(output_grid))){
    input_values <- output_grid[output_inds,]
    input_names <- colnames(output_grid)
  }

  else if (DB){
    input_values <- data$output_grid[output_inds,]
    input_names <- colnames(data$output_grid)
  }

  else {
    input_values <- NULL
    input_names <- NULL
  }

  # If not provided, set
  if (is.null(input_names)){
    input_names <- 'Input'
  }

  if (is.null(input_values)){
    input_values <- output_inds
  }

  if (mean_only){
    SimOutput <- 0*SimOutput
    mu <- EnsMean
    data_inds <- 1
  }

  # If data was just a matrix, assume it's already uncentered, and hence can set mu = 0
  else if (add_mean & DB){
    mu <- EnsMean[output_inds]
  }

  else {
    mu <- rep(0, length(output_inds))
  }

  # Process obs if provided
  if (!(is.null(obs))){
    obs <- obs[output_inds]

    if (!(add_mean)){
      obs <- obs - EnsMean[output_inds]
    }
  }

  # If col_vec not provided (for colouring different simulations), set equal to data_inds
  if (is.null(col_vec)){
    col_vec <- as.factor(data_inds)
    add_col_legend <- FALSE
  }

  else {
    add_col_legend <- TRUE
  }

  # Flag for whether the 2nd dimension relates to grid values or multiple variables
  if (length(input_names) > 1){
    multi_var <- ifelse(length(unique(input_values[,2])) < 10, TRUE, FALSE)
  }

  if (length(input_names) == 1){
    plot_df <- data.frame(Input = input_values,
                          Output = c(SimOutput[output_inds,data_inds] + mu),
                          Run = rep(data_inds, each = length(output_inds)),
                          Colour = rep(col_vec, each = length(output_inds)))

    if (mean_only){
      plot_df$Run <- 'Mean'
    }

    plot <- ggplot(plot_df, aes(x = .data$Input, y = .data$Output, linetype = as.factor(.data$Run), col = .data$Colour)) +
      geom_line() +
      labs(x = input_names) +
      scale_linetype_manual(values = rep(1, length(data_inds)), guide = 'none') +
      theme_bw()

    if (is.null(levels(col_vec))){
      plot <- plot +
        viridis::scale_colour_viridis() +
        labs(col = '')
    }

    else {
      plot <- plot +
        viridis::scale_colour_viridis(discrete = TRUE) +
        labs(col = '')
    }

    if (!(add_col_legend)){
      plot <- plot +
        theme(legend.position = 'none')
    }

    if (!(is.null(obs))){
      obs <- data.frame(Input = input_values,
                        Output = obs)
      plot <- plot + geom_line(data = obs, aes(x = .data$Input, y = .data$Output), col = 'red', linetype = 1, linewidth = 1.5)
    }

  }

  else if (length(input_names) == 2 & !multi_var){
    plot_df <- data.frame(Input1 = input_values[,1],
                          Input2 = input_values[,2],
                          Output = c(SimOutput[output_inds,data_inds] + mu),
                          Run = rep(data_inds, each = length(output_inds)))

    if (mean_only){
      plot_df$Run <- 'Mean'
    }

    plot <- ggplot(plot_df, aes(x = .data$Input1, y = .data$Input2, fill = .data$Output)) +
      geom_tile() +
      labs(x = input_names[1], y = input_names[2]) +
      facet_wrap(vars(.data$Run), scales = 'fixed') +
      viridis::scale_fill_viridis() +
      theme_bw()
  }

  else if (length(input_names) == 2 & multi_var){
    plot_df <- data.frame(Input = input_values[,1],
                          Variable = input_values[,2],
                          Output = c(SimOutput[output_inds,data_inds] + mu),
                          Run = rep(data_inds, each = length(output_inds)),
                          Colour = rep(col_vec, each = length(output_inds)))

    if (mean_only){
      plot_df$Run <- 'Mean'
    }

    plot <- ggplot(plot_df, aes(x = .data$Input, y = .data$Output, linetype = as.factor(.data$Run), col = .data$Colour)) +
      geom_line() +
      labs(x = input_names[1], y = input_names[2]) +
      scale_linetype_manual(values = rep(1, length(data_inds)), guide = 'none') +
      facet_wrap(vars(.data$Variable)) +
      theme_bw()

    if (is.null(levels(col_vec))){
      plot <- plot +
        viridis::scale_colour_viridis() +
        labs(col = '')
    }

    else {
      plot <- plot +
        viridis::scale_colour_viridis(discrete = TRUE) +
        labs(col = '')
    }

    if (!(add_col_legend)){
      plot <- plot +
        theme(legend.position = 'none')
    }

    if (!(is.null(obs))){
      obs <- data.frame(Input = input_values[,1],
                        Variable = input_values[,2],
                        Output = obs)
      plot <- plot + geom_line(data = obs, aes(x = .data$Input, y = .data$Output), col = 'red', linetype = 1, linewidth = 1.5)
    }
  }

  else if (length(input_names) == 3){
    plot_df <- data.frame(Input = input_values[,1],
                          Variable1 = input_values[,2],
                          Variable2 = input_values[,3],
                          Output = c(SimOutput[output_inds,data_inds] + mu),
                          Run = rep(data_inds, each = length(output_inds)),
                          Colour = rep(col_vec, each = length(output_inds)))
    
    if (mean_only){
      plot_df$Run <- 'Mean'
    }
    
    plot <- ggplot(plot_df, aes(x = .data$Input, y = .data$Output, linetype = as.factor(.data$Run), col = .data$Colour)) +
      geom_line() +
      labs(x = input_names[1], y = input_names[2]) +
      scale_linetype_manual(values = rep(1, length(data_inds)), guide = 'none') +
      facet_grid(.data$Variable2 ~ .data$Variable1, scales = 'free_y') +
      theme_bw()
    
    if (is.null(levels(col_vec))){
      plot <- plot +
        viridis::scale_colour_viridis() +
        labs(col = '')
    }
    
    else {
      plot <- plot +
        viridis::scale_colour_viridis(discrete = TRUE) +
        labs(col = '')
    }
    
    if (!(add_col_legend)){
      plot <- plot +
        theme(legend.position = 'none')
    }
    
    if (!(is.null(obs))){
      obs <- data.frame(Input = input_values[,1],
                        Variable1 = input_values[,2],
                        Variable2 = input_values[,3],
                        Output = obs)
      plot <- plot + geom_line(data = obs, aes(x = .data$Input, y = .data$Output), col = 'red', linetype = 1, linewidth = 1.5)
    }
  }

  return(plot)
}


#' Plotting basis residuals
#'
#' For a given basis, plots the difference between the original data and the reconstructed data.
#'
#' @param data_basis Output of [create_data_basis()]
#' @param q Single value indicating where to truncate `data_basis$basis`, defaults to 1.
#' @param obs Optional. If provided, overlays the residual for the reconstruction of this field. Should be uncentred, i.e., the function removes `data_basis$ensemble_mean` automatically.
#' @param data_inds Which (simulation) data to plot, corresponding to the columns of `data_basis$centred_field`. If `NULL`, plots all contained in `data_basis`.
#' @param output_inds Which output locations to plot, corresponding to the rows of `data_basis$centred_field` If `NULL`, plots all.
#' @param col_vec Optional. If provided, gives a colour scale for the different simulations. Should be a vector with length equal to the number of columns of `data_basis$centred_field`. Can be a continuous set of values or a factor with any number of levels.
#' @param ... Options to pass to [recon_field()]
#'
#' @returns Plot of residuals.
#'
#' @export
plot_resid <- function(data_basis, q = 1, obs = NULL, data_inds = NULL, output_inds = NULL, col_vec = NULL, ...){

  # Reconstruct ensemble
  n <- ncol(data_basis$centred_field)
  resid <- 0*data_basis$centred_field
  for (i in 1:n){
    tmp_field <- data_basis$centred_field[,i]
    tmp_recon <- recon_field(tmp_field, data_basis$basis[,1:q], ...)
    resid[,i] <- tmp_field - tmp_recon
  }

  # Reconstruct observations
  if (!(is.null(obs))){
    centred_obs <- obs - data_basis$ensemble_mean
    obs_recon <- recon_field(centred_obs, data_basis$basis[,1:q], ...)
    obs_resid <- centred_obs - obs_recon
  }

  else {
    obs_resid <- NULL
  }

  # Plot via plot_data
  plot <- plot_data(resid, output_grid = data_basis$output_grid, add_mean = FALSE, obs = obs_resid, data_inds = data_inds, output_inds = output_inds, col_vec = col_vec)

  return(plot)
}



# similar plotting to PlotData?
# need to allow alternative fields?

#' Plotting reconstructions
#' 
#' 
#'
#' @param data_basis Output of [create_data_basis()]
#' @param q Single value indicating where to truncate `data_basis$basis`, defaults to 1.
#' @param data_inds Which (simulation) data to plot, corresponding to the columns of `data_basis$centred_field`. If `NULL`, plots all contained in `data_basis`.
#' @param add_mean Whether to add the mean (default), or plot the centred data.
#' @param residual Whether to plot the residual, or the reconstruction and true output (default).
#' @param output_name Output name. If not provided, labels as 'Output'.
#'
#' @returns description
#'
#' @export
plot_recon <- function(data_basis, q = 1, data_inds = 1:16, add_mean = TRUE, residual = FALSE, output_name = NULL){

  ell <- nrow(data_basis$basis)
  n <- ncol(data_basis$centred_field)

  if (any(data_inds > n)){
    stop('Selected data_inds contain indices larger than the number of available simulations')
  }

  fields <- data_basis$centred_field[,data_inds]
  basis <- data_basis$basis[,1:q]
  recons <- recon_field(fields, basis)

  # Extract dimension names and locations from data_basis
  input_values <- data_basis$output_grid
  input_names <- colnames(data_basis$output_grid)

  # If not provided, set
  if (is.null(input_names)){
    input_names <- 'Input'
  }

  if (is.null(input_values)){
    input_values <- 1:ell
  }

  if (is.null(output_name)){
    output_name <- 'Output'
  }

  if (add_mean){
    mu <- data_basis$ensemble_mean
  }

  else {
    mu <- 0*data_basis$ensemble_mean
  }

  # Flag for whether the 2nd dimension relates to grid values or multiple variables
  if (length(input_names) > 1){
    multi_var <- ifelse(length(unique(input_values[,2])) < 10, TRUE, FALSE)
  }

  if (length(input_names) == 1){
    if (!(residual)){
      plot_df <- data.frame(Input = input_values,
                            Output = c(c(recons) + mu, c(fields) + mu),
                            Type = rep(c('Recon', 'Simulator'), each = ell*length(data_inds)),
                            Run = rep(data_inds, each = ell))

      plot <- ggplot(plot_df, aes(.data$Input, .data$Output, col = .data$Type)) +
        geom_line(linewidth = 1) +
        scale_colour_manual(values = c('red', 'black')) +
        facet_wrap(vars(.data$Run)) +
        theme_bw() +
        labs(x = input_names[1], y = output_name)
    }

    if (residual){
      plot_df <- data.frame(Input = input_values,
                            Residual = c(fields - recons),
                            Run = rep(data_inds, each = ell))

      plot <- ggplot(plot_df, aes(.data$Input, .data$Residual)) +
        geom_line(col = 'red', linewidth = 1) +
        facet_wrap(vars(.data$Run)) +
        theme_bw() +
        theme(legend.position = 'none') +
        labs(x = input_names[1], y = output_name)
    }
  }

  else if (length(input_names) == 2 & !multi_var){
    if (!(residual)){
      plot_df <- data.frame(Input1 = input_values[,1],
                            Input2 = input_values[,2],
                            Output = c(recons) + mu,
                            Run = rep(data_inds, each = ell))

      plot <- ggplot(plot_df, aes(x = .data$Input1, y = .data$Input2, fill = .data$Output)) +
        geom_tile() +
        viridis::scale_fill_viridis() +
        facet_wrap(vars(.data$Run), scales = 'fixed') +
        theme_bw() +
        labs(x = input_names[1], y = input_names[2])
    }

    if (residual){
      plot_df <- data.frame(Input1 = input_values[,1],
                            Input2 = input_values[,2],
                            Residual = c(fields - recons),
                            Run = rep(data_inds, each = ell))

      plot <- ggplot(plot_df, aes(x = .data$Input1, y = .data$Input2, fill = .data$Residual)) +
        geom_tile() +
        ggplot2::scale_fill_gradient2(low = 'blue', mid = 'white', high = 'red') +
        facet_wrap(vars(.data$Run), scales = 'fixed') +
        theme_bw() +
        labs(x = input_names[1], y = input_names[2])
    }

  }

  else if (length(input_names) == 2 & multi_var){
    if (!(residual)){
      plot_df <- data.frame(Input = input_values[,1],
                            Variable = input_values[,2],
                            Output = c(c(recons) + mu, c(fields) + mu),
                            Type = rep(c('Recon', 'Simulator'), each = ell*length(data_inds)),
                            Run = rep(data_inds, each = ell))

      plot <- ggplot(plot_df, aes(.data$Input, .data$Output, col = .data$Type)) +
        geom_line(linewidth = 1) +
        scale_colour_manual(values = c('red', 'black')) +
        facet_grid(.data$Variable ~ .data$Run) +
        theme_bw() +
        labs(x = input_names[1], y = output_name)
    }

    if (residual){
      plot_df <- data.frame(Input = input_values[,1],
                            Variable = input_values[,2],
                            Residual = c(fields - recons),
                            Run = rep(data_inds, each = ell))

      plot <- ggplot(plot_df, aes(.data$Input, .data$Residual)) +
        geom_line(col = 'red', linewidth = 1) +
        facet_grid(.data$Variable ~ .data$Run) +
        theme_bw() +
        theme(legend.position = 'none') +
        labs(x = input_names[1], y = output_name)
    }
  }

  return(plot)
}








#' Plotting emulator samples
#'
#' Plots the mean, prediction interval and samples from an emulator for given input parameters.
#'
#' Can either be provided with an emulator and design, with predictions and samples evaluated within the function by calling [sample_ind_em()] or [sample_basis_em()]), or simply with a set of samples to plot.
#'
#' Where available, the true simulator output can be overlaid on each prediction panel, as can a common output vector (likely observations) across all panels.
#'
#' @param data Either an \eqn{\ell \times n} matrix or data frame, where the rows correspond to output dimensions and columns correspond to different simulations, or the output of [create_data_basis()]
#' @param output_grid Optional. Provides labels for each input, which are used to determine whether to plot as a single curve, multiple curves, or a 2D field.
#' @param emulator A single emulator, or list of emulators, usually fitted with [fit_emulators()] or calls of specific functions like [build_gasp()].
#' @param design Input data frame, where each row is a point at which to evaluate the emulators. Must contain named columns for all inputs that were used in training the provided emulators.
#' @param samples Samples to be plotted, likely the output of [sample_ind_em()] or [sample_basis_em]. If not provided, creates samples via `emulator` and `design`.
#' @param data_inds If provided, plots the true simulator output over the emulator samples. The indices should be ordered in the same way as in `design` or `samples`, and correspond to the columns of `data_basis$centred_field`.
#' @param output_inds Which output locations to plot, corresponding to the rows of `data_basis$centred_field` If `NULL`, plots all.
#' @param sample_inds If provided, plots the selected samples only (whilst still using all samples to calculate the mean and prediction interval).
#' @param interval Prediction interval to plot. Defaults to 0.95, can be in \eqn{(0,1)}.
#' @param add_mean Whether to add the mean (default), or plot the centred data.
#' @param obs If provided, overlays this vector on all panels as a common reference point.
#' @param output_name Output name. If not provided, labels as 'Output'.
#' @param ... Options to pass to [sample_ind_em()] or [sample_basis_em]
#'
#' @returns Plot of emulator predictions, with different panels representing different input settings.
#'
#' @export
plot_samples <- function(data, output_grid = NULL, emulator = NULL, design = NULL, samples = NULL, data_inds = NULL, output_inds = NULL, sample_inds = NULL, interval = 0.95, add_mean = TRUE, obs = NULL, output_name = NULL, ...){

  # If samples not provided, check have both an emulator and design
  if (is.null(samples)){
    if (is.null(emulator)){
      stop('Must provide both an emulator and design for prediction, or a set of samples')
    }

    if (is.null(design)){
      stop('Must provide both an emulator and design for prediction, or a set of samples')
    }
  }

  if (interval <= 0 | interval >= 1){
    stop('interval must be between 0 and 1')
  }

  interval <- c((1-interval)/2, 1 - (1-interval)/2)

  # Determine whether provided with data or data_basis, process accordingly
  # If a matrix is provided
  if (is.matrix(data) | is.data.frame(data)){
    if (is.data.frame(data)){
      data <- as.matrix(data)
    }
    ell <- nrow(data) # dimension of field
    EnsMean <- apply(data, 1, mean) # in case need to centre
    DB <- FALSE
  }

  # If data_basis is provided
  else {
    ell <- nrow(data$basis) # dimension of field
    EnsMean <- data$ensemble_mean
    DB <- TRUE
  }

  # If samples not provided, create
  if (is.null(samples)){
    if (length(emulator) == ell){
      samples <- sample_ind_em(emulator = emulator, design = design, ...)
    }

    else {
      samples <- sample_basis_em(data, emulator = emulator, design = design, add_mean = add_mean, ...)
    }
  }

  ns <- dim(samples)[2] # number of samples
  n <- ifelse(is.na(dim(samples)[3]), 1, dim(samples)[3]) # number of input locations

  # Construct true output if given indices
  if (!(is.null(data_inds))){
    # Check that same number of indices provided as contained in samples or design
    if (!(length(data_inds) == n)){
      stop('Inconsistency between number of inputs in design or samples, and number of true indices provided in data_inds')
    }

    if (add_mean & DB){
      truth <- data$centred_field[,data_inds] + EnsMean
    }
    else if (!(add_mean) & DB){
      truth <- data$centred_field[,data_inds]
    }
    else if (add_mean & !(DB)){
      truth <- data[,data_inds]
    }
    else {
      truth <- data[,data_inds] - EnsMean
    }
  }

  else {
    data_inds <- 1:n
    truth <- NULL
  }

  # If don't provide a subset to plot, use all
  if (is.null(output_inds)){
    output_inds <- 1:ell
  }

  if (any(output_inds > ell)){
    stop('Selected output_inds contain indices larger than the size of the data')
  }

  # Extract dimension names and locations
  if (!(is.null(output_grid))){
    input_values <- output_grid[output_inds,]
    input_names <- colnames(output_grid)
  }

  else if (DB){
    input_values <- data$output_grid[output_inds,]
    input_names <- colnames(data$output_grid)
  }

  else {
    input_values <- NULL
    input_names <- NULL
  }

  # If not provided, set
  if (is.null(input_names)){
    input_names <- 'Input'
  }

  if (is.null(input_values)){
    input_values <- output_inds
  }

  if (is.null(output_name)){
    output_name <- 'Output'
  }

  # If have multiple inputs and a set of locations was provided
  if (n > 1 & !(is.null(output_inds))){
    samples <- samples[output_inds,,]
    if (!(is.null(truth))){
      truth <- truth[output_inds,]
    }
  }

  # If have a single input
  if (n == 1 & !(is.null(output_inds))){
    samples <- samples[output_inds,]
    if (!(is.null(truth))){
      truth <- truth[output_inds]
    }
  }

  # If didn't provide subset of samples to plot in background, plot all
  if (is.null(sample_inds)){
    sample_inds <- 1:ns
  }

  # If obs provided, select plotting inds
  if (!(is.null(obs))){
    obs <- obs[output_inds]

    # If add_mean = FALSE, centre
    if (!(add_mean)){
      obs <- obs - EnsMean[output_inds]
    }
  }

  # Flag for whether the 2nd dimension relates to grid values or multiple variables
  if (length(input_names) > 1){
    multi_var <- ifelse(length(unique(input_values[,2])) < 10, TRUE, FALSE)
  }

  if (length(input_names) == 1){
    plot_df <- process_samples(samples, input_values, input_names, multi_var = FALSE, output_inds, ns, data_inds, interval, sample_inds)

    plot <- ggplot(plot_df, aes(.data$Input, .data$Output, linetype = .data$Type, linewidth = as.factor(.data$s), col = .data$Type)) +
      geom_line() +
      scale_linetype_manual(values = c(1, 1, 2)) +
      scale_linewidth_manual(values = c(rep(0.5,length(sample_inds)), 1, 1, 1), guide = 'none') +
      scale_colour_manual(values = c('grey', 'darkred', 'darkred')) +
      theme_bw() +
      labs(x = input_names[1], y = output_name, col = '', linetype = '')

    # If plotting multiple runs, facet by run
    if (n > 1){
      plot <- plot + facet_wrap(vars(.data$Run))
    }

    # If provided with true output to overlay
    if (!(is.null(truth))){
      truth_data <- data.frame(Input = input_values,
                               Output = c(truth),
                               s = max(plot_df$s)-2,
                               Run = rep(data_inds, each = length(output_inds)),
                               Type = 'Simulator')

      plot <- plot +
        geom_line(data = truth_data) +
        scale_linetype_manual(values = c(1, 1, 2, 1)) +
        scale_colour_manual(values = c('grey', 'darkred', 'darkred', viridis::viridis(100)[65]))
    }

    # If obs provided, add
    if (!(is.null(obs))){
      obs_data <- data.frame(Input = input_values[,1],
                             Output = c(obs),
                             s = max(plot_df$s)-2,
                             Run = rep(data_inds, each = length(output_inds)),
                             Type = 'Observations')
      plot <- plot +
        geom_line(data = obs_data, aes(x = .data$Input, y = .data$Output))

      if (is.null(truth)){
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', viridis::viridis(100)[31]))
      }
      
      else {
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', viridis::viridis(100)[65], viridis::viridis(100)[31]))
      }
    }
  }


  else if (length(input_names) == 2 & !multi_var){

  }

  else if (length(input_names) == 2 & multi_var){
    plot_df <- process_samples(samples, input_values, input_names, multi_var, output_inds, ns, data_inds, interval, sample_inds)

    plot <- ggplot(plot_df, aes(.data$Input, .data$Output, linetype = .data$Type, linewidth = as.factor(.data$s), col = .data$Type)) +
      geom_line() +
      scale_linetype_manual(values = c(1, 1, 2)) +
      scale_linewidth_manual(values = c(rep(0.5,length(sample_inds)), 1, 1, 1), guide = 'none') +
      scale_colour_manual(values = c('grey', 'darkred', 'darkred')) +
      theme_bw() +
      labs(x = input_names[1], y = output_name, col = '', linetype = '')

    # If plotting multiple runs, facet by run
    if (n > 1){
      plot <- plot + facet_grid(.data$Variable ~ .data$Run)
    }

    else {
      plot <- plot + facet_wrap(vars(.data$Variable))
    }

    # If provided with true output to overlay
    if (!(is.null(truth))){
      truth_data <- data.frame(Input = input_values[,1],
                               Variable = input_values[,2],
                               Output = c(truth),
                               s = max(plot_df$s)-2,
                               Run = rep(data_inds, each = length(output_inds)),
                               Type = 'Simulator')

      plot <- plot +
        geom_line(data = truth_data) +
        scale_linetype_manual(values = c(1, 1, 2, 1)) +
        scale_colour_manual(values = c('grey', 'darkred', 'darkred', viridis::viridis(100)[65]))
    }

    if (!(is.null(obs))){
      obs_data <- data.frame(Input = input_values[,1],
                             Variable = input_values[,2],
                             Output = c(obs),
                             s = max(plot_df$s)-2,
                             Run = rep(data_inds, each = length(output_inds)),
                             Type = 'Observations')

      plot <- plot +
        geom_line(data = obs_data)

      if (is.null(truth)){
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', viridis::viridis(100)[31]))
      }
      
      else {
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', viridis::viridis(100)[65], viridis::viridis(100)[31]))
      }
    }
  }

  return(plot)
}


#' Plotting pairs of inputs/outputs
#'
#' Plot pairs of coefficients and/or inputs, potentially coloured by a 3rd variable.
#'
#' @param data A data frame where each row is a data point, and the columns include (at least) those selected by `x`, `y` and `col`.
#' @param x Name of variable to plot on the x axis. Defaults to `NULL`, which selects the 1st column of `data`.
#' @param y Name of variable to plot on the y axis. Defaults to `NULL`, which selects the 2nd column of `data`.
#' @param col Name of variable to colour points by. Defaults to `NULL`, i.e. colours all points the same.
#' @param obs Observations to plot. Can be a data frame or matrix with 1 row with column names corresponding to `x`, `y`. If these names aren't found (because not present, or because a numeric vector was provided instead), the first 2 entries are used.
#' @param obs_var Observation variance for plotting uncertainty. Can be a data frame or matrix with 1 row with column names corresponding to `x`, `y`. If these names aren't found (because not present, or because a numeric vector was provided instead), the first 2 entries are used.
#' @param interval If `obs` and `obs_var` are provided, plots observational error at chosen level. Defaults to 0.95, can be in (0,1).
#'
#' @returns Pairs plot.
#'
#' @export
plot_pair <- function(data, x = NULL, y = NULL, col = NULL, obs = NULL, obs_var = NULL, interval = 0.95){

  data <- as.data.frame(data)

  if (is.null(x)){
    x <- colnames(data)[1]
  }

  if (is.null(y)){
    y <- colnames(data)[2]
  }

  plot_df <- data.frame(x = data[,x],
                        y = data[,y])

  if (!(is.null(col))){
    plot_df$col <- data[,col]
  }

  else {
    plot_df$col <- NA
  }

  if (is.null(obs) & !(is.null(obs_var))){
    stop('If provide obs_var, also need to provide obs')
  }

  if (!(is.null(obs))){
    if (is.numeric(obs)){
      obs <- as.data.frame(t(obs))
    }
    else {
      obs <- as.data.frame(obs)
    }

    if (all(c(x,y) %in% colnames(obs))){
      plot_df_obs <- data.frame(x = obs[,x],
                                y = obs[,y])
    }
    # If required names columns aren't present, assume 1st 2
    else {
      plot_df_obs <- data.frame(x = obs[,1],
                                y = obs[,2])
    }
  }

  # Repeat for obs_var if required
  if (!(is.null(obs_var))){
    if (interval <= 0 | interval >= 1){
      stop('interval must be between 0 and 1')
    }
    interval <- c((1-interval)/2, 1 - (1-interval)/2)

    if (is.numeric(obs_var)){
      obs_var <- as.data.frame(t(obs_var))
    }
    else {
      obs_var <- as.data.frame(obs_var)
    }

    if (all(c(x,y) %in% colnames(obs_var))){
      plot_df_var <- data.frame(x = obs_var[,x],
                                y = obs_var[,y])
    }
    else {
      plot_df_var <- data.frame(x = obs_var[,1],
                                y = obs_var[,2])
    }
  }

  plot <- ggplot(plot_df, aes(.data$x, .data$y, col = .data$col)) +
    geom_point(size = 2) +
    labs(x = x, y = y, col = col) +
    theme_bw()

  if (is.null(col)){
    plot <- plot + scale_colour_discrete(guide = 'none')
  }

  else if (scale_type(plot_df$col) == 'discrete') {
    plot <- plot + viridis::scale_colour_viridis(discrete = TRUE)
  }

  else {
    plot <- plot + viridis::scale_colour_viridis()
  }

  if (!(is.null(obs))){
    plot <- plot + geom_point(data = plot_df_obs, col = 'red', size = 4, shape = 17)
  }

  if (!(is.null(obs_var))){
    plot <- plot +
      geom_vline(aes(xintercept = as.numeric(plot_df_obs$x) + stats::qnorm(interval[1])*as.numeric(sqrt(plot_df_var$x))), linetype = 'dashed', alpha = 0.5) +
      geom_vline(aes(xintercept = as.numeric(plot_df_obs$x) + stats::qnorm(interval[2])*as.numeric(sqrt(plot_df_var$x))), linetype = 'dashed', alpha = 0.5) +
      geom_hline(aes(yintercept = as.numeric(plot_df_obs$y) + stats::qnorm(interval[1])*as.numeric(sqrt(plot_df_var$y))), linetype = 'dashed', alpha = 0.5) +
      geom_hline(aes(yintercept = as.numeric(plot_df_obs$y) + stats::qnorm(interval[2])*as.numeric(sqrt(plot_df_var$y))), linetype = 'dashed', alpha = 0.5)
  }

  return(plot)
}




#' Plotting reconstruction error
#'
#' Plots the reconstruction error for each basis truncation
#'
#' @param data_basis Output of [create_data_basis()]
#' @param obs Optional. If provided, a vector with length equal to the number of rows of `data` or `data$centred_field`, to be plotted in red over the other simulations.
#' @param q Maximum basis size to plot, defaults to `NULL` which uses all basis vectors in `data_basis$basis`.
#' @param ... Options to pass to [errors()]
#'
#' @returns description
#'
#' @export
plot_recon_error <- function(data_basis, obs, q = NULL, ...){

  n <- ncol(data_basis$basis)

  if (is.null(q)){
    qmax <- n
  }

  # Calculate R_W for each truncation
  RW <- errors(data_basis$basis[,1:q], obs, ...)

  # Theoretical bound
  bound <- stats::qchisq(0.995, length(obs))/length(obs)

  plot <- ggplot(data.frame(q = 1:q, y = RW), aes(x = .data$q, y = .data$y)) +
    geom_line(col = 'red') +
    geom_point(col = 'red', size = 0.75) +
    ylim(0,RW[1]) +
    labs(x = 'Vector', y = 'Reconstruction Error') +
    theme_bw() +
    geom_hline(yintercept = bound, linetype = 'dashed')

  return(plot)
}


#' Plotting variance explained
#'
#' Plots the proportion of variance cumulatively explained by each basis vector, either individually or cumulatively.
#'
#' @param data_basis Output of [create_data_basis()]
#' @param type Whether to plot the 'cumulative' variance explained, or the variance explained by each 'individual' vector.
#' @param q Maximum basis size to plot, defaults to `NULL` which uses all basis vectors in `data_basis$basis`.
#' @param ... Options to pass to [var_explained()]
#'
#' @returns Plot.
#'
#' @export
plot_explained <- function(data_basis, type = 'cumulative', q = NULL, ...){

  if (is.null(q)){
    q <- ncol(data_basis$basis)
  }

  vars <- var_explained(data_basis, q = q, ...)

  if (type == 'cumulative'){
    plot <- ggplot(vars, aes(x = .data$q, y = .data$Total)) +
      geom_line() +
      ylim(0,1) +
      labs(x = 'Vector', y = 'Cumulative proportion') +
      theme_bw()
  }
  if (type == 'individual'){
    plot <- ggplot(vars, aes(x = .data$q, y = .data$Var)) +
      geom_point() +
      ylim(0,1) +
      labs(x = 'Vector', y = 'Proportion') +
      theme_bw()
  }
  return(plot)
}







#' Plotting emulator predictions
#'
#' Plots 2D surface of emulator mean and variance across input space
#'
#' @param predictions Either the output of [history_match()], in which case it contains both `$preds` and the corresponding `$design`, or a list containing components `$expectation` and `$variance`, where each provide the emulator expectation/variance for a set of inputs, where the rows contains the expectations/variances for different inputs, and the columns contain the q emulated basis vectors. The output of [predict_em()] can be provided here.
#' @param design If `predictions` is the output of [predict_em()], or similarly has only components `$expectation` and `$variance`, the corresponding set of inputs is required. Defaults to `NULL`, in which case it searches for a design in `predictions`.
#' @param inputs Names of inputs to plot on the x and y axis respectively. Defaults to `NULL`, in which case the first two columns of the design are used.
#' @param output_ind Which column of predictions to use. Defaults to `NULL`, in which case the first output is plotted.
#' @param plots Which plots to produce. Options are `mean`, `var` and `both` (the default, which plots both the mean and variance).
#'
#' @returns Plot of mean and/or variance
#' @export
#'
#' @examples
plot_predictions <- function(predictions, design = NULL, inputs = NULL, output_ind = NULL, plots = 'both'){

  # Check whether predictions is output of history_match
  if (!(is.null(predictions$preds))){
    design <- predictions$design
    predictions <- predictions$preds
  }

  # Otherwise assumes that predictions are output of predict_em, and have $expectation and $variance
  if (is.null(predictions$expectation)){
    stop('Expected predictions to have component $expectation or $preds$expectation')
  }

  if (is.null(predictions$variance)){
    stop('Expected predictions to have component $variance or $preds$variance')
  }

  if (is.null(inputs)){
    inputs <- colnames(design)[1:2]
  }

  else if (!(length(inputs) == 2)){
    stop('inputs should contain exactly 2 named inputs')
  }

  if (!(all(inputs %in% colnames(design)))){
    stop('inputs should be contained in design or predictions$design')
  }

  if (is.null(output_ind)){
    output_ind <- 1
  }

  if (output_ind > ncol(predictions$expectation)){
    stop('Chosen output index too large. Please select a valid output')
  }

  plot_df <- data.frame(design[,inputs],
                        Mean = predictions$expectation[,output_ind],
                        variance = predictions$variance[,output_ind])
  colnames(plot_df)[1:2] <- c('x', 'y')

  if (plots %in% c('both', 'mean')){
    plot1 <- ggplot(plot_df, aes(.data$x, .data$y, col = .data$Mean)) +
      geom_point() +
      scale_colour_viridis_c() +
      theme_bw() +
      labs(x = inputs[1], y = inputs[2])
  }

  if (plots %in% c('both', 'var')){
    plot2 <- ggplot(plot_df, aes(.data$x, .data$y, col = .data$variance)) +
      geom_point() +
      scale_colour_viridis_c(option = 'A') +
      theme_bw() +
      labs(x = inputs[1], y = inputs[2])
  }

  if (plots == 'both'){
    plot <- cowplot::plot_grid(plot1, plot2)
  }

  else if (plots == 'mean'){
    plot <- plot1
  }

  else if (plots == 'var'){
    plot <- plot2
  }

  return(plot)
}


#' Plotting NROY space
#'
#' Pairs plots and 1D densities of NROY space
#'
#' @param design Data frame of inputs, possibly with a `TRUE`/`FALSE` final column named `NROY`, or the output of [history_match()], in which case the function uses the stored `$design`.
#' @param k Indices relating to which columns of `design` to plot. If `NULL`, plots all.
#' @param NROY Vector of `TRUE`/`FALSE` labels, corresponding to rows of `design`. If `NULL`, uses the final column of `design`.
#' @param impl Vector of implausibility values, corresponding to rows of `design`. If provided, the lower pairs plots are coloured by implausibility instead of by whether points are in NROY. Defaults to `NULL`.
#' @param truth A point in input space to be added to the pairs plots, perhaps representing a known true input value, or a default setting. Defaults to `NULL`, in which case no point is added.
#'
#' @returns Pairs plot.
#' @export
#'
#' @examples
plot_NROY <- function(design, k = NULL, NROY = NULL, impl = NULL, truth = NULL){

  # If provided with history_match output, extract the design
  if (is.null(nrow(design))){
    design <- design$design
  }

  # If a vector of NROY labels is not provided, assume this is the final column of design
  if (is.null(NROY)){
    colnames(design)[ncol(design)] <- 'NROY'
  }

  else {
    if (!(length(NROY) == nrow(design))){
      stop('Length of provided NROY labels is different from number of rows in design')
    }
    design <- data.frame(design, NROY = NROY)
  }

  # If columns to be plotted aren't provided, use all prior to the final column
  if (is.null(k)){
    k <- 1:(ncol(design)-1)
  }

  # If impl is provided, colour points with this instead
  if (!(is.null(impl))){
    if (!(length(impl) == nrow(design))){
      stop('Length of provided implausibilities is different from number of rows in design')
    }
    design$NROY <- impl
  }

  size <- ifelse(nrow(design) < 1000, 2, 0.5)

  # If all points are in NROY, remove FALSE from colour scale
  cols <- c(viridis::viridis(100)[31], viridis::viridis(100)[81])
  if (sum(design$NROY) == nrow(design)){
    cols <- cols[2]
  }

  # If only 2 inputs provided, single pairs plot
  if (length(k) == 2){
    design$input1 <- design[,k[1]]
    design$input2 <- design[,k[2]]

    plot <- ggplot(design, aes(.data$input1, .data$input2, col = .data$NROY)) +
      geom_point(size = size) +
      labs(x = colnames(design)[k[1]], y = colnames(design)[k[2]]) +
      theme_bw()

    if (is.null(impl)){
      plot <- plot + scale_colour_manual(values = cols)
    }
    else {
      plot <- plot + viridis::scale_color_viridis()
    }

    if (!is.null(truth)){
      truth <- as.data.frame(truth)
      truth$input1 <- truth[,k[1]]
      truth$input2 <- truth[,k[2]]
      plot <- plot + geom_point(data = truth, col = 'red', shape = 17, size = 4)
    }
  }

  else {
    if (is.null(impl)){
      plot <- GGally::ggpairs(design, columns = k, aes(col = .data$NROY, alpha = .data$NROY, size = .data$NROY),
                              upper = list(continuous = GGally::wrap("density", alpha = 0.5, size = 0.5), combo = "box_no_facet"),
                              lower = list(continuous = GGally::wrap("points"), combo = GGally::wrap("dot_no_facet", alpha = 0.4)),
                              diag = list(continuous = GGally::wrap("densityDiag", alpha = 0.3, size = 0.5)),
                              legend = c(1,1)) +
        theme_bw() +
        theme(legend.position = "bottom") +
        scale_fill_manual(values = cols) +
        scale_colour_manual(values = cols)

      if (mean(design$NROY) < 0.2){
        plot <- plot +
          scale_alpha_manual(values = c(0.05,1)) +
          scale_size_manual(values = c(size, 2*size))
      }

      else {
        plot <- plot +
          scale_alpha_manual(values = c(0.3,0.3)) +
          scale_size_manual(values = c(size, size))
      }

    }

    else {
      plot <- GGally::ggpairs(design, columns = k, aes(col = .data$NROY, fill = .data$NROY<3),
                              upper = list(continuous = GGally::wrap("points", alpha = 0.3, size = size), combo = GGally::wrap("dot_no_facet", alpha = 0.4)),
                              lower = list(continuous = GGally::wrap("points", alpha = 0.3, size = size), combo = GGally::wrap("dot_no_facet", alpha = 0.4)),
                              diag = list(continuous = GGally::wrap("densityDiag", alpha = 0.3)),
                              legend = c(2,1)) +
        theme_bw() +
        theme(legend.position = "bottom") +
        labs(col = 'Implausibility') +
        scale_fill_manual(values = c('darkgrey', viridis::viridis(100)[31], viridis::viridis(100)[81]), guide = 'none') +
        viridis::scale_color_viridis()
    }

    # Add truth
    if (!is.null(truth)){
      truth$NROY <- NA
      for (i in 2:length(k)){
        for (j in 1:(i-1)){
          tmp <- truth
          tmp$input1 <- truth[,k[j]]
          tmp$input2 <- truth[,k[i]]
          p1 <- GGally::getPlot(plot, i, j) + geom_point(data = tmp, aes(x = .data$input1, y = .data$input2), col = 'red', shape = 17, size = 4)
          plot <- GGally::putPlot(plot, p1, i, j)
          p2 <- GGally::getPlot(plot, j, i) + geom_point(data = tmp, aes(x = .data$input2, y = .data$input1), col = 'red', shape = 17, size = 4)
          plot <- GGally::putPlot(plot, p2, j, i)
        }
      }
    }
  }
  return(plot)
}



#' Plotting NROY samples
#'
#' Given emulator/predictions, reconstructs data and plots emulator (expectation) for a set of runs, perhaps predictions within an NROY space. Allows comparison between sets of runs.
#'
#' @param data_basis Output of [create_data_basis()]
#' @param emulator A single emulator, or list of emulators, usually fitted with [fit_emulators()], corresponding to basis coefficients.
#' @param design Input data frame, where each row is a point at which to evaluate the emulators. Must contain named columns for all inputs that were used in training the provided emulators.
#' @param simulations If provided, plots another set of predictions/simulations in the background, for example simulator output itself for comparison.
#' @param output_grid Optional. If `NULL`, inherits from `data_basis`. Provides labels for each input, which are used to determine whether to plot as a single curve, multiple curves, or a 2D field.
#' @param obs Optional. If provided, a vector with length equal to the number of rows of `data_basis$centred_field`, to be plotted in red over the other simulations.
#' 
#' @export
plot_nroy_samples <- function(data_basis = NULL, emulator = NULL, design = NULL, simulations = NULL, output_grid = NULL, obs = NULL){

  # Create samples
  samps <- sample_basis_em(data_basis, emulator = emulator, design = design, return_all = FALSE)$mean

  # If other sets of simulations/predictions are provided, combine
  # By default, assumes samps are the 'newest' / latest NROY, and so gives highest integer
  if (!(is.null(simulations))){
    
    if (is.list(simulations)){
      col_vec <- NULL
      tmp_samps <- NULL
      for (i in 1:length(simulations)){
        tmp_samps <- cbind(tmp_samps, simulations[[i]])
        col_vec <- c(col_vec, rep(i-1, ncol(simulations[[i]])))
      }
      samps <- cbind(tmp_samps, samps)
      col_vec <- as.factor(c(col_vec, rep(length(simulations), nrow(design))))
    }
    
    else {
      samps <- cbind(simulations, samps)
      col_vec <- as.factor(c(rep(0, ncol(simulations)), rep(1, nrow(design))))
    }
  }

  else {
    col_vec <- NULL
  }

  # Find output_grid for plotting, else keep as NULL
  if (is.null(output_grid)){
    if (!(is.null(data_basis))){
      output_grid <- data_basis$output_grid
    }
  }

  # Plot via plot_data
  plot <- plot_data(samps, output_grid = output_grid, obs = obs, col_vec = col_vec)

  return(plot)
}





#' Processing samples
#'
#' Function for processing samples and creating plotting object with [plot_samples()]. Not for general use.
#'
#'
#' @param samples
#' @param input_values
#' @param input_names
#' @param multi_var
#' @param output_inds
#' @param ns
#' @param data_inds
#' @param interval
#' @param sample_inds
#'
#' @noRd
process_samples <- function(samples, input_values, input_names, multi_var, output_inds, ns, data_inds, interval, sample_inds){

  if (length(input_names) == 1){
    plot_df <- data.frame(Input = input_values,
                          Output = c(samples),
                          s = rep(1:ns, each = length(output_inds)),
                          Run = rep(data_inds, each = length(output_inds)*ns),
                          Type = 'Samples')

    # Calculate summaries using all samples
    plot_df_summary <- rbind(data.frame(stats::aggregate(Output ~ Input + Run, plot_df, mean), Type = 'Mean'),
                             data.frame(stats::aggregate(Output ~ Input + Run, plot_df, stats::quantile, probs = interval[1]), Type = 'Lower'),
                             data.frame(stats::aggregate(Output ~ Input + Run, plot_df, stats::quantile, probs = interval[2]), Type = 'Upper'))

  }

  if (length(input_names) == 2 & multi_var){
    plot_df <- data.frame(Input = input_values[,1],
                          Variable = input_values[,2],
                          Output = c(samples),
                          s = rep(1:ns, each = length(output_inds)),
                          Run = rep(data_inds, each = length(output_inds)*ns),
                          Type = 'Samples')

    plot_df_summary <- rbind(data.frame(stats::aggregate(Output ~ Input + Variable + Run, plot_df, mean), Type = 'Mean'),
                             data.frame(stats::aggregate(Output ~ Input + Variable + Run, plot_df, stats::quantile, probs = interval[1]), Type = 'Lower'),
                             data.frame(stats::aggregate(Output ~ Input + Variable + Run, plot_df, stats::quantile, probs = interval[2]), Type = 'Upper'))
  }

  plot_df_summary$s <- max(plot_df$s)+1
  plot_df_summary$s[which(plot_df_summary$Type == 'Lower')] <- max(plot_df$s)+2 # to allow to set different linetype
  plot_df_summary$s[which(plot_df_summary$Type == 'Upper')] <- max(plot_df$s)+3 # to allow to set different linetype
  plot_df_summary$Type[which(plot_df_summary$Type %in% c('Lower','Upper'))] <- paste0(100*diff(interval), '%')
  plot_df_summary <- plot_df_summary[,colnames(plot_df)]

  # Filter out unneeded samples
  plot_df <- subset(plot_df, s %in% sample_inds)

  # Combine summaries with samples
  plot_df <- rbind(plot_df, plot_df_summary)
  plot_df$Type <- factor(plot_df$Type, levels = c('Samples', 'Mean', paste0(100*diff(interval), '%')))

  return(plot_df)
}



