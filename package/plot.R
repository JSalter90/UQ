#' Functions for plotting

#' Plotting basis vectors
#' 
#' Plots the first q basis vectors
#'
#' @param DataBasis Output of [MakeDataBasis()]
#' @param q The number of basis vectors to plot, defaults to 9.
#' @param output_inds A vector of indices indicating which dimensions to plot. Defaults to `NULL`, which plots all \ell outputs.
#' 
#' @returns Plotted basis vectors.
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_line geom_errorbar scale_colour_manual labs vars geom_abline theme theme_bw facet_wrap
#' @importFrom rlang .data
NULL
#' 
#' @export
PlotBasis <- function(DataBasis, q = 9, output_inds = NULL){
  
  # Dimension of basis
  ell <- nrow(DataBasis$tBasis)
  
  # If a specific subset hasn't been selected, use all ell dimensions
  if (is.null(output_inds)){
    output_inds <- 1:ell
  }
  
  if (any(output_inds > ell)){
    stop('Selected output_inds contain indices larger than the size of the data')
  }
  
  # Extract dimension names and locations from DataBasis
  input_names <- colnames(DataBasis$grid)
  input_values <- DataBasis$grid[output_inds,]
  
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
    plot_data <- data.frame(Input = input_values,
                            Vector = rep(1:q, each = length(output_inds)),
                            Weight = c(DataBasis$tBasis[output_inds,1:q]))
    
    plot <- ggplot(plot_data, aes(x = .data$Input, y = .data$Weight)) +
      geom_line() +
      facet_wrap(vars(.data$Vector)) +
      labs(x = input_names) +
      theme_bw() +
      theme(legend.position = 'none')
  }
  
  else if (length(input_names) == 2 & !multi_var){
    plot_data <- data.frame(Input1 = input_values[,1],
                            Input2 = input_values[,2],
                            Vector = rep(1:q, each = length(output_inds)),
                            Weight = c(DataBasis$tBasis[output_inds,1:q]))
    
    point_size <- ifelse(length(output_inds) >= 1000 & q > 3, 0.25, 0.75)
    
    plot <- ggplot(plot_data, aes(.data$Input1, .data$Input2, col = .data$Weight)) +
      geom_point(size = point_size) +
      facet_wrap(vars(.data$Vector)) +
      labs(x = input_names[1], y = input_names[2]) +
      viridis::scale_colour_viridis() +
      theme_bw()
  }
  
  else if (length(input_names) == 2 & multi_var){
    plot_data <- data.frame(Input = input_values[,1],
                            Variable = input_values[,2],
                            Vector = rep(1:q, each = length(output_inds)),
                            Weight = c(DataBasis$tBasis[output_inds,1:q]))
    
    plot <- ggplot(plot_data, aes(.data$Input, .data$Weight)) +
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
#' @param Data Either an ell x n matrix or data frame, where the rows correspond to output dimensions and columns correspond to different simulations, or the output of [MakeDataBasis()]
#' @param data_grid Optional. Provides labels for each input, which are used to determine whether to plot as a single curve, multiple curves, or a 2D field.
#' @param AddMean Whether to add the mean (default), or plot the centred data.
#' @param data_inds Which (simulation) data to plot, corresponding to the columns of `Data` or `Data$CentredField`. If NULL, plots all contained in `DataBasis`.
#' @param output_inds Which output locations to plot, corresponding to the rows of `Data` or `Data$CentredField` If NULL, plots all.
#' @param Obs Optional. If provided, a vector with length equal to the number of rows of `Data` or `Data$CentredField`, to be plotted in red over the other simulations.
#' @param MeanOnly If TRUE, plots the ensemble mean instead of every simulation.
#' @param col_vec Optional. If provided, gives a colour scale for the different simulations. Should be a vector with length equal to the number of columns of `Data$CentredField`. Can be a continuous set of values or a factor with any number of levels.
#' 
#' @returns Plot of simulator output.
#' 
#' @export
PlotData <- function(Data, data_grid = NULL, AddMean = TRUE, data_inds = NULL, output_inds = NULL, Obs = NULL, MeanOnly = FALSE, col_vec = NULL){
  
  # If a matrix is provided
  if (is.matrix(Data) | is.data.frame(Data)){
    if (is.data.frame(Data)){
      Data <- as.matrix(Data)
    }
    ell <- nrow(Data)
    n <- ncol(Data)
    EnsMean <- apply(Data, 1, mean)
    SimOutput <- Data
    DB <- FALSE
  }
  
  # If DataBasis is provided
  else {
    ell <- nrow(Data$tBasis)
    n <- ncol(Data$CentredField)
    EnsMean <- Data$EnsembleMean
    SimOutput <- Data$CentredField
    DB <- TRUE
  }

  # If a specific subset hasn't been selected, use all ell dimensions
  if (is.null(output_inds)){
    output_inds <- 1:ell
  }
  
  if (any(output_inds > ell)){
    stop('Selected output_inds contain indices larger than the size of the data')
  }
  
  # If a specific subset hasn't been selected, plot all n outputs in DataBasis$CentredField
  if (is.null(data_inds)){
    data_inds <- 1:n
  }
  
  if (any(data_inds > n)){
    stop('Selected data_inds contain indices larger than the number of available simulations')
  }
  
  # Extract dimension names and locations
  if (!(is.null(data_grid))){
    input_values <- data_grid[output_inds,]
    input_names <- colnames(data_grid)
  }
  
  else if (DB){
    input_values <- Data$grid[output_inds,]
    input_names <- colnames(Data$grid)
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

  if (MeanOnly){
    SimOutput <- 0*SimOutput
    mu <- EnsMean
    data_inds <- 1
  }
  
  # If Data was just a matrix, assume it's already uncentered, and hence can set mu = 0
  else if (AddMean & DB){
    mu <- EnsMean[output_inds]
  }
  
  else {
    mu <- rep(0, length(output_inds))
  }
  
  # Process obs if provided
  if (!(is.null(Obs))){
    Obs <- Obs[output_inds]
    
    if (!(AddMean)){
      Obs <- Obs - EnsMean[output_inds]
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
    plot_data <- data.frame(Input = input_values,
                            Output = c(SimOutput[output_inds,data_inds] + mu),
                            Run = rep(data_inds, each = length(output_inds)),
                            Colour = rep(col_vec, each = length(output_inds)))
    
    if (MeanOnly){
      plot_data$Run <- 'Mean'
    }
    
    plot <- ggplot(plot_data, aes(x = .data$Input, y = .data$Output, linetype = as.factor(.data$Run), col = .data$Colour)) +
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
    
    if (!(is.null(Obs))){
      Obs <- data.frame(Input = input_values,
                        Output = Obs)
      plot <- plot + geom_line(data = Obs, aes(x = .data$Input, y = .data$Output), col = 'red', linetype = 1, linewidth = 1.5)
    }
    
  }
  
  else if (length(input_names) == 2 & !multi_var){
    plot_data <- data.frame(Input1 = input_values[,1],
                            Input2 = input_values[,2],
                            Output = c(SimOutput[output_inds,data_inds] + mu),
                            Run = rep(data_inds, each = length(output_inds)))
    
    if (MeanOnly){
      plot_data$Run <- 'Mean'
    }
    
    point_size <- ifelse(length(output_inds) >= 1000 & length(data_inds) > 3, 0.25, 0.75)
    
    plot <- ggplot(plot_data, aes(x = .data$Input1, y = .data$Input2, col = .data$Output)) +
      geom_point(size = point_size) +
      labs(x = input_names) +
      facet_wrap(vars(.data$Run), scales = 'fixed') +
      viridis::scale_colour_viridis() +
      theme_bw()
  }
  
  else if (length(input_names) == 2 & multi_var){
    plot_data <- data.frame(Input = input_values[,1],
                            Variable = input_values[,2],
                            Output = c(SimOutput[output_inds,data_inds] + mu),
                            Run = rep(data_inds, each = length(output_inds)),
                            Colour = rep(col_vec, each = length(output_inds)))
    
    if (MeanOnly){
      plot_data$Run <- 'Mean'
    }
    
    plot <- ggplot(plot_data, aes(x = .data$Input, y = .data$Output, linetype = as.factor(.data$Run), col = .data$Colour)) +
      geom_line() +
      labs(x = input_names) +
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

    if (!(is.null(Obs))){
      Obs <- data.frame(Input = input_values[,1],
                        Variable = input_values[,2],
                        Output = Obs)
      plot <- plot + geom_line(data = Obs, aes(x = .data$Input, y = .data$Output), col = 'red', linetype = 1, linewidth = 1.5)
    }
  }
  
  else if (length(input_names) == 3){
    
  }
  
  
  
  return(plot)
}


#' Plotting basis residuals
#'
#' For a given basis, plots the difference between the original data and the reconstructed data.
#'
#' @param DataBasis Output of [MakeDataBasis()]
#' @param q Single value indicating where to truncate `DataBasis$tBasis`, defaults to 1.
#' @param Obs Optional. If provided, overlays the residual for the reconstruction of this field. Should be uncentred, i.e., the function removes `DataBasis$EnsembleMean` automatically.
#' @param data_inds Which (simulation) data to plot, corresponding to the columns of `Data` or `Data$CentredField`. If NULL, plots all contained in `DataBasis`.
#' @param output_inds Which output locations to plot, corresponding to the rows of `Data` or `Data$CentredField` If NULL, plots all.
#' @param col_vec Optional. If provided, gives a colour scale for the different simulations. Should be a vector with length equal to the number of columns of `Data$CentredField`. Can be a continuous set of values or a factor with any number of levels.
#' @param ...
#'
#' @returns Plot of residuals.
#' 
#' @export
PlotResid <- function(DataBasis, q = 1, Obs = NULL, data_inds = NULL, output_inds = NULL, col_vec = NULL, ...){
  
  # Reconstruct ensemble
  n <- ncol(DataBasis$CentredField)
  resid <- 0*DataBasis$CentredField
  for (i in 1:n){
    tmp_field <- DataBasis$CentredField[,i]
    tmp_recon <- ReconField(tmp_field, DataBasis$tBasis[,1:q], ...)
    resid[,i] <- tmp_field - tmp_recon
  }
  
  # Reconstruct observations
  if (!(is.null(Obs))){
    centred_obs <- Obs - DataBasis$EnsembleMean
    obs_recon <- ReconField(centred_obs, DataBasis$tBasis[,1:q], ...)
    obs_resid <- centred_obs - obs_recon
  }
  
  else {
    obs_resid <- NULL
  }
  
  # Plot via PlotData
  plot <- PlotData(resid, data_grid = DataBasis$grid, AddMean = FALSE, Obs = obs_resid, data_inds = data_inds, output_inds = output_inds, col_vec = col_vec)

  return(plot)
}



# similar plotting to PlotData?
# need to allow alternative fields?

#' Projects and reconstructs runs
#'
#' @param DataBasis Output of [MakeDataBasis()]
#' @param q Single value indicating where to truncate `DataBasis$tBasis`, defaults to 1.
#' @param data_inds Which (simulation) data to plot, corresponding to the columns of `Data$CentredField`. If NULL, plots all contained in `DataBasis`.
#' @param output_inds Which output locations to plot, corresponding to the rows of `Data$CentredField` If NULL, plots all.
#' @param AddMean 
#' @param residual 
#' @param input_values 
#' @param input_name 
#' @param output_name 
#' @param ... 
#' 
#' @returns description
#' 
#' @export
PlotRecon <- function(DataBasis, q = 1, data_inds = 1:16, AddMean = TRUE, residual = FALSE, input_values = NULL, input_name = NULL, output_name = NULL, ...){
  
  ell <- nrow(DataBasis$tBasis)
  n <- ncol(DataBasis$CentredField)
  
  if (any(data_inds > n)){
    stop('Selected data_inds contain indices larger than the number of available simulations')
  }
  
  fields <- DataBasis$CentredField[,data_inds]
  basis <- DataBasis$tBasis[,1:q]
  recons <- ReconField(fields, basis)
  
  # Extract dimension names and locations from DataBasis
  input_values <- DataBasis$grid[1:ell,]
  input_names <- colnames(DataBasis$grid)
  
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
  
  if (AddMean){
    mu <- DataBasis$EnsembleMean
  }
  
  else {
    mu <- 0*DataBasis$EnsembleMean
  }
  
  # Flag for whether the 2nd dimension relates to grid values or multiple variables
  if (length(input_names) > 1){
    multi_var <- ifelse(length(unique(input_values[,2])) < 10, TRUE, FALSE)
  }
  
  if (length(input_names) == 1){
    if (!(residual)){
      plot_data <- data.frame(Input = input_values, 
                              Output = c(c(recons) + mu, c(fields) + mu),
                              Type = rep(c('Recon', 'Simulator'), each = ell*length(data_inds)),
                              Run = rep(data_inds, each = ell))
      
      plot <- ggplot(plot_data, aes(.data$Input, .data$Output, col = .data$Type)) + 
        geom_line(linewidth = 1) +
        scale_colour_manual(values = c('red', 'black')) +
        facet_wrap(vars(.data$Run)) +
        theme_bw() +
        labs(x = input_names[1], y = output_name)
    }
    
    if (residual){
      plot_data <- data.frame(Input = input_values, 
                              Residual = c(fields - recons),
                              Run = rep(data_inds, each = ell))
      
      plot <- ggplot(plot_data, aes(.data$Input, .data$Residual)) + 
        geom_line(col = 'red', linewidth = 1) +
        facet_wrap(vars(.data$Run)) +
        theme_bw() +
        theme(legend.position = 'none') +
        labs(x = input_names[1], y = output_name)
    }
  }
  
  else if (length(input_names) == 2 & !multi_var){
    if (!(residual)){
      plot_data <- data.frame(Input1 = input_values[,1],
                              Input2 = input_values[,2],
                              Output = c(recons) + mu,
                              Run = rep(data_inds, each = ell))
      
      point_size <- ifelse(ell >= 1000 & length(data_inds) > 3, 0.25, 0.75)
      
      plot <- ggplot(plot_data, aes(x = .data$Input1, y = .data$Input2, col = .data$Output)) + 
        geom_point(size = point_size) +
        viridis::scale_colour_viridis() +
        facet_wrap(vars(.data$Run), scales = 'fixed') +
        theme_bw() +
        labs(x = input_names[1], y = input_names[2])
    }
    
    if (residual){
      plot_data <- data.frame(Input1 = input_values[,1],
                              Input2 = input_values[,2],
                              Residual = c(fields - recons),
                              Run = rep(data_inds, each = ell))
      
      point_size <- ifelse(ell >= 1000 & length(data_inds) > 3, 0.25, 0.75)
      
      plot <- ggplot(plot_data, aes(x = .data$Input1, y = .data$Input2, col = .data$Residual)) + 
        geom_point(size = point_size) +
        ggplot2::scale_colour_gradient2(low = 'blue', mid = 'white', high = 'red') +
        facet_wrap(vars(.data$Run), scales = 'fixed') +
        theme_bw() +
        labs(x = input_names[1], y = input_names[2])
    }

  }
  
  else if (length(input_names) == 2 & multi_var){
    if (!(residual)){
      plot_data <- data.frame(Input = input_values[,1],
                              Variable = input_values[,2],
                              Output = c(c(recons) + mu, c(fields) + mu),
                              Type = rep(c('Recon', 'Simulator'), each = ell*length(data_inds)),
                              Run = rep(data_inds, each = ell))
      
      plot <- ggplot(plot_data, aes(.data$Input, .data$Output, col = .data$Type)) + 
        geom_line(linewidth = 1) +
        scale_colour_manual(values = c('red', 'black')) +
        facet_grid(.data$Variable ~ .data$Run) +
        theme_bw() +
        labs(x = input_names[1], y = output_name)
    }
    
    if (residual){
      plot_data <- data.frame(Input = input_values[,1],
                              Variable = input_values[,2],
                              Residual = c(fields - recons),
                              Run = rep(data_inds, each = ell))
      
      plot <- ggplot(plot_data, aes(.data$Input, .data$Residual)) + 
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
#' Can either be provided with an emulator and design, with predictions and samples evaluated within the function by calling [IndEmSamples()] or [BasisEmSamples()]), or simply with a set of samples to plot.
#' 
#' Where available, the true simulator output can be overlaid on each prediction panel, as can a common output vector (likely observations) across all panels.
#'
#' @param DataBasis Output of [MakeDataBasis()]
#' @param emulator A single emulator, or list of emulators, usually fitted with [FitEmulators()] or calls of specific functions like [BuildGasp()].
#' @param design Input data frame, where each row is a point at which to evaluate the emulators. Must contain named columns for all inputs that were used in training the provided emulators.
#' @param samples 
#' @param data_inds If provided, plots the true simulator output over the emulator samples. The indices should be ordered in the same way as in `design` or `samples`, and correspond to the columns of `Data$CentredField`.
#' @param output_inds Which output locations to plot, corresponding to the rows of `Data$CentredField` If NULL, plots all.
#' @param sample_inds If provided, plots the selected samples only (whilst still using all samples to calculate the mean and prediction interval).
#' @param interval Prediction interval to plot. Defaults to 0.95, can be in (0,1).
#' @param AddMean Whether to add the mean (default), or plot the centred data.
#' @param Obs If provided, overlays this vector on all panels as a common reference point.
#' @param output_name 
#' @param ... 
#' 
#' @returns Plot of emulator predictions, with different panels representing different input settings.
#' 
#' @export
PlotSamples <- function(DataBasis, emulator = NULL, design = NULL, samples = NULL, data_inds = NULL, output_inds = NULL, sample_inds = NULL, interval = 0.95, AddMean = TRUE, Obs = NULL, output_name = NULL, ...){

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
  
  # If samples not provided, create
  if (is.null(samples)){
    if (length(emulator) == nrow(DataBasis$tBasis)){
      samples <- IndEmSamples(emulator = emulator, design = design, ...)
    }
    
    else {
      samples <- BasisEmSamples(DataBasis, emulator = emulator, design = design, AddMean = AddMean, ...)
    }
  }
  
  ell <- nrow(DataBasis$tBasis) # dimension of field
  ns <- dim(samples)[2] # number of samples
  n <- ifelse(is.na(dim(samples)[3]), 1, dim(samples)[3]) # number of input locations

  # Construct true output if given indices
  if (!(is.null(data_inds))){
    # Check that same number of indices provided as contained in samples or design
    if (!(length(data_inds) == n)){
      stop('Inconsistency between number of inputs in design or samples, and number of true indices provided in data_inds')
    }

    if (AddMean){
      Truth <- DataBasis$CentredField[,data_inds] + DataBasis$EnsembleMean
    }
    else {
      Truth <- DataBasis$CentredField[,data_inds]
    }
  }
  
  else {
    data_inds <- 1:n
    Truth <- NULL
  }

  # If don't provide a subset to plot, use all
  if (is.null(output_inds)){
    output_inds <- 1:ell
  }
  
  if (any(output_inds > ell)){
    stop('Selected output_inds contain indices larger than the size of the data')
  }
  
  # Extract dimension names and locations from DataBasis
  input_values <- DataBasis$grid[output_inds,]
  input_names <- colnames(DataBasis$grid)
  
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
    if (!(is.null(Truth))){
      Truth <- Truth[output_inds,]
    }
  }
  
  # If have a single input
  if (n == 1 & !(is.null(output_inds))){
    samples <- samples[output_inds,]
    if (!(is.null(Truth))){
      Truth <- Truth[output_inds]
    }
  }

  # If didn't provide subset of samples to plot in background, plot all
  if (is.null(sample_inds)){
    sample_inds <- 1:ns
  }
  
  # If Obs provided, select plotting inds
  if (!(is.null(Obs))){
    Obs <- Obs[output_inds]
  }
  
  # Flag for whether the 2nd dimension relates to grid values or multiple variables
  if (length(input_names) > 1){
    multi_var <- ifelse(length(unique(input_values[,2])) < 10, TRUE, FALSE)
  }
  
  if (length(input_names) == 1){
    plot_data <- ProcessSamples(samples, input_values, input_names, multi_var = FALSE, output_inds, ns, data_inds, interval, sample_inds)
    
    plot <- ggplot(plot_data, aes(.data$Input, .data$Output, linetype = .data$Type, linewidth = as.factor(.data$s), col = .data$Type)) + 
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
    if (!(is.null(Truth))){
      truth_data <- data.frame(Input = input_values, 
                               Output = c(Truth), 
                               s = max(plot_data$s)-2,
                               Run = rep(data_inds, each = length(output_inds)),
                               Type = 'Simulator')

      plot <- plot +
        geom_line(data = truth_data) +
        scale_linetype_manual(values = c(1, 1, 2, 1)) +
        scale_colour_manual(values = c('grey', 'darkred', 'darkred', cols_good))
    }
    
    # If Obs provided, add
    if (!(is.null(Obs))){
      obs_data <- data.frame(Input = input_values[,1], 
                             Output = c(Obs), 
                             s = max(plot_data$s)-2,
                             Run = rep(data_inds, each = length(output_inds)),
                             Type = 'Observation')
      plot <- plot + 
        geom_line(data = obs_data, aes(x = .data$Input, y = .data$Output))
      
      if (is.null(Truth)){
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', cols_validate[2]))
      }
      
      else {
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', cols_good, cols_validate[2]))
      }
    }
  }
  
  
  else if (length(input_names) == 2 & !multi_var){

  }
  
  else if (length(input_names) == 2 & multi_var){
    plot_data <- ProcessSamples(samples, input_values, input_names, multi_var, output_inds, ns, data_inds, interval, sample_inds)

    plot <- ggplot(plot_data, aes(.data$Input, .data$Output, linetype = .data$Type, linewidth = as.factor(.data$s), col = .data$Type)) + 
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
    if (!(is.null(Truth))){
      truth_data <- data.frame(Input = input_values[,1], 
                               Variable = input_values[,2], 
                               Output = c(Truth), 
                               s = max(plot_data$s)-2,
                               Run = rep(data_inds, each = length(output_inds)),
                               Type = 'Simulator')

      plot <- plot +
        geom_line(data = truth_data) +
        scale_linetype_manual(values = c(1, 1, 2, 1)) +
        scale_colour_manual(values = c('grey', 'darkred', 'darkred', cols_good))
    }
    
    if (!(is.null(Obs))){
      obs_data <- data.frame(Input = input_values[,1], 
                             Variable = input_values[,2], 
                             Output = c(Obs), 
                             s = max(plot_data$s)-2,
                             Run = rep(data_inds, each = length(output_inds)),
                             Type = 'Observation')
      
      plot <- plot + 
        geom_line(data = obs_data)
      
      if (is.null(Truth)){
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', cols_validate[2]))
      }
      
      else {
        plot <- plot +
          scale_linetype_manual(values = c(1, 1, 2, 1, 1)) +
          scale_colour_manual(values = c('grey', 'darkred', 'darkred', cols_good, cols_validate[2]))
      }
    }
  }
  
  return(plot)
}





#'
#' Function for processing samples and creating plotting object with [PlotSamples()]. Not for general use.
#' 
#'
ProcessSamples <- function(samples, input_values, input_names, multi_var, output_inds, ns, data_inds, interval, sample_inds){
  
  if (length(input_names) == 1){
    plot_data <- data.frame(Input = input_values,
                            Output = c(samples), 
                            s = rep(1:ns, each = length(output_inds)),
                            Run = rep(data_inds, each = length(output_inds)*ns),
                            Type = 'Samples')
    
    # Calculate summaries using all samples
    plot_data_summary <- rbind(data.frame(stats::aggregate(Output ~ Input + Run, plot_data, mean), Type = 'Mean'),
                               data.frame(stats::aggregate(Output ~ Input + Run, plot_data, stats::quantile, probs = interval[1]), Type = 'Lower'),
                               data.frame(stats::aggregate(Output ~ Input + Run, plot_data, stats::quantile, probs = interval[2]), Type = 'Upper'))
    
  }

  if (length(input_names) == 2 & multi_var){
    plot_data <- data.frame(Input = input_values[,1],
                            Variable = input_values[,2],
                            Output = c(samples), 
                            s = rep(1:ns, each = length(output_inds)),
                            Run = rep(data_inds, each = length(output_inds)*ns),
                            Type = 'Samples')
    
    plot_data_summary <- rbind(data.frame(stats::aggregate(Output ~ Input + Variable + Run, plot_data, mean), Type = 'Mean'),
                               data.frame(stats::aggregate(Output ~ Input + Variable + Run, plot_data, stats::quantile, probs = interval[1]), Type = 'Lower'),
                               data.frame(stats::aggregate(Output ~ Input + Variable + Run, plot_data, stats::quantile, probs = interval[2]), Type = 'Upper'))
  }
  
  plot_data_summary$s <- max(plot_data$s)+1
  plot_data_summary$s[which(plot_data_summary$Type == 'Lower')] <- max(plot_data$s)+2 # to allow to set different linetype
  plot_data_summary$s[which(plot_data_summary$Type == 'Upper')] <- max(plot_data$s)+3 # to allow to set different linetype
  plot_data_summary$Type[which(plot_data_summary$Type %in% c('Lower','Upper'))] <- paste0(100*diff(interval), '%')
  plot_data_summary <- plot_data_summary[,colnames(plot_data)]
  
  # Filter out unneeded samples
  plot_data <- subset(plot_data, s %in% sample_inds)
  
  # Combine summaries with samples
  plot_data <- rbind(plot_data, plot_data_summary)
  plot_data$Type <- factor(plot_data$Type, levels = c('Samples', 'Mean', paste0(100*diff(interval), '%')))
  
  return(plot_data)
}





#' Pairs plot
#' 
#' Plot pairs of coefficients and/or inputs, potentially coloured by a 3rd variable.
#'
#' @param data
#' @param x Name of variable to plot on the x axis. Defaults to `NULL`, which selects the 1st column of `data`.
#' @param y Name of variable to plot on the y axis. Defaults to `NULL`, which selects the 2nd column of `data`.
#' @param col Name of variable to colour points by. Defaults to `NULL`, i.e. colours all points the same.
#' @param obs Observation to plot. Can be a data frame or matrix with 1 row with column names corresponding to `x`, `y`. If these names aren't found (because not present, or because a numeric vector was provided instead), the first 2 entries are used.
#' @param obsvar Observation variance for plotting uncertainty. Can be a data frame or matrix with 1 row with column names corresponding to `x`, `y`. If these names aren't found (because not present, or because a numeric vector was provided instead), the first 2 entries are used.
#' @param interval If `obs` and `obsvar` are provided, plots observational error at chosen level. Defaults to 0.95, can be in (0,1).
#' 
#' @returns Pairs plot.
#' 
#' @export
PlotPair <- function(data, x = NULL, y = NULL, col = NULL, obs = NULL, obsvar = NULL, interval = 0.95){
  
  data <- as.data.frame(data)

  if (is.null(x)){
    x <- colnames(data)[1]
  }
  
  if (is.null(y)){
    y <- colnames(data)[2]
  }

  plot_data <- data.frame(x = data[,x],
                          y = data[,y])
  
  if (!(is.null(col))){
    plot_data$col <- data[,col]
  }
  
  else {
    plot_data$col <- NA
  }
  
  if (is.null(obs) & !(is.null(obsvar))){
    stop('If provide obsvar, also need to provide obs')
  }

  if (!(is.null(obs))){
    if (is.numeric(obs)){
      obs <- as.data.frame(t(obs))
    }
    else {
      obs <- as.data.frame(obs)
    }
    
    if (all(c(x,y) %in% colnames(obs))){
      plot_data_obs <- data.frame(x = obs[,x],
                                  y = obs[,y])
    }
    # If required names columns aren't present, assume 1st 2
    else {
      plot_data_obs <- data.frame(x = obs[,1],
                                  y = obs[,2])
    }
  }
  
  # Repeat for obsvar if required
  if (!(is.null(obsvar))){
    if (interval <= 0 | interval >= 1){
      stop('interval must be between 0 and 1')
    }
    interval <- c((1-interval)/2, 1 - (1-interval)/2)
    
    if (is.numeric(obsvar)){
      obsvar <- as.data.frame(t(obsvar))
    }
    else {
      obsvar <- as.data.frame(obsvar)
    }
    
    if (all(c(x,y) %in% colnames(obsvar))){
      plot_data_var <- data.frame(x = obsvar[,x],
                                  y = obsvar[,y])
    }
    else {
      plot_data_var <- data.frame(x = obsvar[,1],
                                  y = obsvar[,2])
    }
  }
  
  plot <- ggplot(plot_data, aes(.data$x, .data$y, col = .data$col)) +
    geom_point(size = 2) +
    labs(x = x, y = y, col = col) +
    theme_bw()
  
  if (is.null(col)){
    plot <- plot + scale_colour_discrete(guide = 'none')
  }
  
  else {
    plot <- plot + viridis::scale_colour_viridis()
  }
  
  if (!(is.null(obs))){
    plot <- plot + geom_point(data = plot_data_obs, col = 'red', size = 4, shape = 17)
  }
  
  if (!(is.null(obsvar))){
    plot <- plot +
      geom_vline(aes(xintercept = as.numeric(plot_data_obs$x) + stats::qnorm(interval[1])*as.numeric(sqrt(plot_data_var$x))), linetype = 'dashed', alpha = 0.5) +
      geom_vline(aes(xintercept = as.numeric(plot_data_obs$x) + stats::qnorm(interval[2])*as.numeric(sqrt(plot_data_var$x))), linetype = 'dashed', alpha = 0.5) +
      geom_hline(aes(yintercept = as.numeric(plot_data_obs$y) + stats::qnorm(interval[1])*as.numeric(sqrt(plot_data_var$y))), linetype = 'dashed', alpha = 0.5) +
      geom_hline(aes(yintercept = as.numeric(plot_data_obs$y) + stats::qnorm(interval[2])*as.numeric(sqrt(plot_data_var$y))), linetype = 'dashed', alpha = 0.5)
  }
  
  return(plot)
}




#' Plotting reconstruction error
#' 
#' Plots the reconstruction error for each basis truncation
#'
#' @param DataBasis Output of [MakeDataBasis()]
#' @param obs 
#' @param qmax 
#' @param ... 
#' 
#' @returns description
#' 
#' @export
PlotReconError <- function(DataBasis, obs, qmax = NULL, ...){
  
  n <- ncol(DataBasis$tBasis)
  
  if (is.null(qmax)){
    qmax <- n
  }
  
  # Calculate R_W for each truncation
  RW <- errors(DataBasis$tBasis[,1:qmax], obs, ...)
  
  # Theoretical bound
  bound <- stats::qchisq(0.995, length(obs))/length(obs)
  
  plot <- ggplot(data.frame(q = 1:qmax, y = RW), aes(x = .data$q, y = .data$y)) +
    geom_line(col = 'red') +
    geom_point(col = 'red', size = 0.75) +
    ylim(0,RW[1]) +
    labs(x = 'Vector', y = 'Reconstruction Error') +
    theme_bw() +
    geom_hline(yintercept = bound, linetype = 'dashed')
  
  return(plot)
}


#' Basis variance explained
#' 
#' Plots the proportion of variance cumulatively explained by each basis vector, either individually or cumulatively.
#'
#' @param DataBasis Output of [MakeDataBasis()]
#' @param type Whether to plot the 'cumulative' variance explained, or the variance explained by each 'individual' vector.
#' @param ... 
#' 
#' @returns Plot.
#' 
#' @export
PlotExplained <- function(DataBasis, type = 'cumulative', ...){
  
  n <- ncol(DataBasis$tBasis)
  vars <- VarExplained(DataBasis$tBasis[,1:k], q = n, ...)
  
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
#' @param predictions Either the output of [HistoryMatch()], in which case it contains both `$Preds` and the corresponding `$Design`, or a list containing components `$Expectation` and `$Variance`, where each provide the emulator expectation/variance for a set of inputs, where the rows contains the expectations/variances for different inputs, and the columns contain the q emulated basis vectors. The output of [Predict()] can be provided here.
#' @param design If `predictions` is the output of [Predict()], or similarly has only components `$Expectation` and `$Variance`, the corresponding set of inputs is required. Defaults to `NULL`, in which case it searches for a design in `predictions`.
#' @param inputs Names of inputs to plot on the x and y axis respectively. Defaults to `NULL`, in which case the first two columns of the design are used.
#' @param output_ind Which column of predictions to use. Defaults to `NULL`, in which case the first output is plotted.
#' @param plots Which plots to produce. Options are `mean`, `var` and `both` (the default, which plots both the mean and variance).
#'
#' @returns Plot of mean and/or variance
#' @export
#'
#' @examples
PlotPredictions <- function(predictions, design = NULL, inputs = NULL, output_ind = NULL, plots = 'both'){
  
  # Check whether predictions is output of HistoryMatch
  if (!(is.null(predictions$Preds))){
    design <- predictions$Design
    predictions <- predictions$Preds
  }
  
  # Otherwise assumes that predictions are output of Predict, and have $Expectation and $Variance
  if (is.null(predictions$Expectation)){
    stop('Expected predictions to have component $Expectation or $Preds$Expectation')
  }
  
  if (is.null(predictions$Variance)){
    stop('Expected predictions to have component $Variance or $Preds$Variance')
  }
  
  if (is.null(inputs)){
    inputs <- colnames(design)[1:2]
  }
  
  else if (!(length(inputs) == 2)){
    stop('inputs should contain exactly 2 named inputs')
  }
  
  if (!(all(inputs %in% colnames(design)))){
    stop('inputs should be contained in design or predictions$Design')
  }
  
  if (is.null(output_ind)){
    output_ind <- 1
  }
  
  if (output_ind > ncol(predictions$Expectation)){
    stop('Chosen output index too large. Please select a valid output')
  }
  
  plot_data <- data.frame(design[,inputs], 
                          Mean = predictions$Expectation[,output_ind], 
                          Variance = predictions$Variance[,output_ind])
  colnames(plot_data)[1:2] <- c('x', 'y')
  
  if (plots %in% c('both', 'mean')){
    plot1 <- ggplot(plot_data, aes(x, y, col = Mean)) +
      geom_point() +
      scale_colour_viridis_c() +
      theme_bw() +
      labs(x = inputs[1], y = inputs[2])
  }
  
  if (plots %in% c('both', 'var')){
    plot2 <- ggplot(plot_data, aes(x, y, col = Variance)) +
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


