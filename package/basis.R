#' Functions for basis construction, manipulation

# Edit so that the input values/name are already included in the basis

#' Formatting data
#'
#' Formats data so that it is in the correct form for use in other functions, and calculates the (weighted) SVD basis of the ensemble
#'
#' @param data a matrix containing individual fields in the columns (i.e. the matrix has dimension \eqn{\ell \times n})
#' @param weightinv the inverse of \eqn{\ell \times \ell} positive definite weight matrix \eqn{\textbf{W}}. If NULL, the identity matrix is used
#' @param centre_data if TRUE, centres the data prior to calculating the basis
#' @param W square positive definite variance matrix
#' @param coeffs Whether to calculate and store projected coefficents, defaults to TRUE.
#' @param output_grid Optional. Provides labels for each input, which are used to determine whether to plot as a single curve, multiple curves, or a 2D field.
#' @param store_eigen if TRUE, stores \eqn{\textbf{Q}}, lambda from eigendecomposition of \eqn{\textbf{W}} (in order to make later calculations more efficient)
#'
#' @returns \item{basis}{The (weighted) SVD basis of the centred ensemble if centre_data = TRUE, of the original data otherwise}
#' \item{centred_field}{The centred data if centre_data = TRUE, the original data otherwise.}
#' \item{ensemble_mean}{The mean across the columns of the data. A zero vector if centre_data = FALSE}
#' \item{coeffs}{Projected coefficients}
#'
#' @export
create_data_basis <- function(data, weightinv = NULL, W = NULL, centre_data = TRUE, coeffs = TRUE, output_grid = NULL, store_eigen = TRUE){
  
  if (!(is.null(output_grid))){
    if (!(nrow(output_grid) == nrow(data))){
      stop('Number of rows in data and output_grid should be the same')
    }
  }

  if (centre_data == TRUE){
    ensemble_mean <- apply(data, 1, mean)
    centred_field <- 0*data
    for (i in 1:ncol(data)){
      centred_field[,i] <- data[,i] - ensemble_mean
    }
  }
  else {
    ensemble_mean <- c(rep(0, nrow(data)))
    centred_field <- data
  }
  if (is.null(W)){
    tSVD <- wsvd(t(centred_field), weightinv = weightinv)
    basis <- tSVD$v
    
    # Remove final vector
    if (centre_data){
      basis <- basis[,-ncol(basis)]
    }
    
    tCoeffs <- NULL
    if (coeffs){
      tCoeffs <- project(centred_field, basis, weightinv = weightinv)
      colnames(tCoeffs) <- paste0('C', 1:ncol(tCoeffs))
    }

    if (store_eigen & !(is.null(tSVD$Q))){
      Q <- tSVD$Q
      Lambda <- tSVD$Lambda
      return(list(basis = basis, centred_field = centred_field, ensemble_mean = ensemble_mean, coeffs = tCoeffs, Q = Q, Lambda = Lambda, output_grid = output_grid))
    }
    else {
      return(list(basis = basis, centred_field = centred_field, ensemble_mean = ensemble_mean, coeffs = tCoeffs, output_grid = output_grid))
    }
  }
  else if (!is.null(W) & is.null(weightinv)){
    if (!(nrow(centred_field) == nrow(W))){
      stop('Number of rows in W and data should be the same')
    }
    eig <- eigen(W)
    Q <- eig$vectors
    Lambda <- 1 / eig$values
    Winv <- Q %*% diag(Lambda) %*% t(Q)
    attr(Winv, 'diagonal') <- FALSE
    attr(Winv, 'identity') <- FALSE
    tSVD <- wsvd(t(centred_field), weightinv = Winv, Q = Q, Lambda = Lambda)
    basis <- tSVD$v
    
    # Remove final vector
    if (centre_data){
      basis <- basis[,-ncol(basis)]
    }
    
    # Calculate projection
    tCoeffs <- NULL
    if (coeffs){
      tCoeffs <- project(centred_field, basis, weightinv = Winv)
      colnames(tCoeffs) <- paste0('C', 1:ncol(tCoeffs))
    }
    
    if (store_eigen){
      return(list(basis = basis, centred_field = centred_field, ensemble_mean = ensemble_mean, coeffs = tCoeffs, Q = Q, Lambda = Lambda, Winv = Winv, output_grid = output_grid))
    }
    else {
      return(list(basis = basis, centred_field = centred_field, ensemble_mean = ensemble_mean, Winv = Winv, coeffs = tCoeffs, output_grid = output_grid))
    }
  }
}


#' Combine input data with basis projections
#' 
#' Processes data into the correct form for emulation of q coefficients
#' 
#' @param design n x p matrix of inputs. Usually should already be scaled, and in the same order as the fields in data_basis
#' @param data_basis Object created by [create_data_basis()], containing basis, centred fields, and other information
#' @param q The number of basis vectors to project onto
#' @param weightinv matrix to use for projection. By default, looks for this in data_basis, can be overwritten in the function arguments if desire a different weighted projection
#' 
#' @returns Inputs and outputs required for emulation
#' 
create_em_data <- function(design, data_basis, q = NULL, weightinv = NULL){
  if (q > ncol(data_basis$basis)){
    stop('q is higher than the number of basis vectors, reduce')
  }

  if (is.null(weightinv)){
    weightinv <- data_basis$Winv
  }
  
  if (is.null(data_basis$coeffs)){
    em_data <- project(data_basis$centred_field, data_basis$basis[,1:q], weightinv = weightinv)
    colnames(em_data) <- paste0('C', 1:ncol(em_data)) 
  }
  
  else {
    em_data <- data_basis$coeffs[,1:q]
  }
  
  # Combine inputs with projections
  em_data <- data.frame(design, em_data)
  return(em_data)
}




#' Weighted singular value decomposition
#'
#' Calculates the SVD basis across the output, given the inverse of W.
#'
#' @param data \eqn{n \times \ell} matrix to calculate basis from (i.e. rows are output fields).
#' @param weightinv \eqn{\ell \times \ell} inverse of \eqn{\textbf{W}}. If `NULL`, calculates standard SVD.
#' @param Q \eqn{\ell \times \ell} matrix from eigen decomposition of \eqn{\textbf{W}^{-1}}, if already have this then speeds up calculation of basis
#' @param Lambda vector from eigen decomposition of \eqn{\textbf{W}^{-1}}, if already have this then speeds up calculation of basis
#'
#' @returns The weighted SVD of the data.
#'
wsvd <- function(data, weightinv = NULL, Q = NULL, Lambda = NULL){
  if (is.null(weightinv)){
    svd_output <- svd(data)
  }
  else {
    stopifnot(ncol(data) == nrow(weightinv))
    if (is.null(Q) & attributes(weightinv)$diagonal == FALSE){
      eig <- eigen(weightinv)
      Q <- eig$vectors
      Lambda <- eig$values
      data_w <- data %*% Q %*% diag(sqrt(Lambda)) %*% t(Q)
      svd_output <- svd(data_w)
      svd_output$v <- t(t(svd_output$v) %*% Q %*% diag(1 / sqrt(Lambda)) %*% t(Q))
      svd_output$Q <- Q
      svd_output$Lambda <- Lambda
    }
    else if (is.null(Q) & attributes(weightinv)$diagonal == TRUE){
      diag_values <- diag(weightinv)
      data_w <- data %*% diag(sqrt(diag_values))
      svd_output <- svd(data_w)
      svd_output$v <- t(t(svd_output$v) %*% diag(1 / sqrt(diag_values)))
    }
    else if (!is.null(Q)){
      data_w <- data %*% Q %*% diag(sqrt(Lambda)) %*% t(Q)
      svd_output <- svd(data_w)
      svd_output$v <- t(t(svd_output$v) %*% Q %*% diag(1 / sqrt(Lambda)) %*% t(Q))
      svd_output$Q <- Q
      svd_output$Lambda <- Lambda
    }
  }
  return(svd_output)
}


#' Matrix inversion via cholesky decomposition
#'
#' Inverts matrix W, assigning attributes for whether W is diagonal, to speed up other calculations.
#'
#' @param W square positive definite variance matrix
#'
#' @returns Inverse of W, with attributes 'identity' and 'diagonal', used by other functions in the package to make calculations more efficient.
#'
#' @examples Winv <- get_inverse(diag(100))
#' attributes(Winv) # diagonal = TRUE, identity = TRUE
#'
#' Winv2 <- get_inverse(runif(100,0.1,1)*diag(100))
#' attributes(Winv2) # diagonal = TRUE, identity = FALSE
#'
#' Winv3 <- get_inverse(seq(0.1,1,length=100) %*% t(seq(0.1,1,length=100)) + 0.1*diag(100))
#' attributes(Winv3) # diagonal = FALSE, identity = FALSE
#'
#' @export
get_inverse <- function(W){
  diagmat <- all(W[lower.tri(W)] == 0, W[upper.tri(W)] == 0)
  if (diagmat == TRUE){
    InvW <- diag(1 / diag(W))
  }
  else {
    Q <- chol(W)
    y <- backsolve(Q, diag(nrow(W)), transpose = TRUE)
    InvW <- crossprod(y, y)
  }
  attr(InvW, 'diagonal') <- diagmat
  if (all(diag(InvW) == 1) & diagmat == TRUE){
    attr(InvW, 'identity') <- TRUE
  }
  else {
    attr(InvW, 'identity') <- FALSE
  }
  return(InvW)
}



#' Projection onto a basis
#'
#' Calculates the coefficients given by projecting data onto a basis
#'
#' @param data Data matrix to be projected, where each column is a representation on the original field
#' @param basis Basis matrix
#' @param weightinv If NULL, uses standard SVD projection. Otherwise, uses weighted projection.
#'
#' @returns Matrix of basis coefficients
#'
#' @examples # First generate some data
#'
#' l <- 100 # dimension of output
#' n <- 10 # number of runs
#' data_basis <- create_data_basis(data = matrix(runif(l*n), nrow=l, ncol=n), centre_data = TRUE) # data is 100x10
#'
#' # Project the (centred) ensemble onto the first 3 vectors of the SVD basis
#'
#' coefficients <- project(data = data_basis$centred_field, basis = data_basis$basis[,1:3])
#'
#' # Instead of projecting using W = I, define a W with varying diagonal
#'
#' W <- runif(l, 1, 5) * diag(l) # 100x100 diagonal matrix
#' W_inv <- get_inverse(W) # inverse needed for projection
#' coefficients_weighted <- project(data = data_basis$centred_field, basis = data_basis$basis[,1:3], weightinv = W_inv)
#'
#' @export
project <- function(data, basis, weightinv = NULL){
  
  d <- ncol(data)
  if (is.null(d)){
    d <- 1
  }
  if (d == 1){
    data <- as.vector(data)
  }
  
  p <- ncol(basis)
  if (is.null(p)){
    p <- 1
  }
  
  if (is.null(weightinv)){
    weightinv <- 0 # just need to set as something that isn't NULL so can give attribute
    attr(weightinv, 'diagonal') <- attr(weightinv, 'identity') <- TRUE
  }
  
  if (attributes(weightinv)$identity == TRUE){
    V <- t(basis) %*% basis
    Q <- chol(V)
    y <- backsolve(Q, diag(p), transpose = TRUE)
    x <- backsolve(Q, t(basis) %*% data, transpose = TRUE)
    coeffs <- crossprod(y, x)
  }
  
  else if (attributes(weightinv)$diagonal == TRUE) {
    V <- t(basis) %*% (diag(weightinv) * basis)
    Q <- chol(V)
    y <- backsolve(Q, diag(p), transpose = TRUE)
    tmp <- t(basis) %*% (diag(weightinv) * data)
    x <- backsolve(Q, tmp, transpose = TRUE)
    coeffs <- crossprod(y, x)
  }
  
  else {
    V <- t(basis) %*% weightinv %*% basis
    Q <- chol(V)
    y <- backsolve(Q, diag(p), transpose = TRUE)
    x <- backsolve(Q, t(basis) %*% weightinv %*% data, transpose = TRUE)
    coeffs <- crossprod(y, x)
  }
  
  # Assign coefficient labels to columns
  coeffs <- t(coeffs)
  colnames(coeffs)[1:p] <- paste("C",1:p,sep="")
  
  return(coeffs)
}



#### see below - should add mean and variance? ####

#' Field reconstructions from coefficients
#'
#' Given a vector of coefficients for a basis, calculates the field
#'
#' @param coeffs Coefficient vector
#' @param basis Basis matrix
#' 
#' @returns Reconstructed field.
#'
#' @export
recon <- function(coeffs, basis){
  
  if (is.null(ncol(basis))){
    q <- 1
  }
  else {
    q <- ncol(basis)
  }
  
  # Check whether provided with a single point or multiple
  if (is.null(ncol(coeffs))){
    # There's 2 possible cases: either q = 1 with n>= 1, or q > 1 and n = 1
    if (q == 1){
      n <- length(coeffs)
    }
    else {
      n <- 1
    }
  }
  else {
    n <- nrow(coeffs)
  }
  
  if (n == 1 & !(length(coeffs) == q)){
    stop('Inconsistency between number of coefficients and number of basis vectors')
  }
  
  else if (n > 1){
    if (!(ncol(coeffs) == q)){
      stop('Inconsistency between number of coefficients and number of basis vectors')
    }
  }
  
  if (q == 1 & n == 1){
    recons <- basis*as.numeric(coeffs)
  }
  else if (q > 1 & n == 1) {
    recons <- basis %*% as.numeric(coeffs)
  }
  else if (n > 1) {
    recons <- basis %*% t(coeffs)
  }
  
  return(recons)
}


# recon <- function(coeff_expectation, coeff_variance, basis, ppe_mean){
#   q <- length(coeff_expectation)
#   n <- ncol(basis$v)
#   
#   field_exp <- ppe_mean + basis$v[,1:q] %*% coeff_expectation
#   field_var <- basis$v[,1:q] %*% diag(coeff_variance) %*% t(basis$v[,1:q])
#   
#   # Add variance due to removed (unemulated) basis vectors
#   deleted_var <- basis$d[-c(1:q,n)]^2 / (n-1) # gives the variance on each vector
#   deleted_bas <- basis$v[,-c(1:q,n)]
#   deleted_var <- deleted_bas %*% diag(deleted_var) %*% t(deleted_bas)
#   field_var <- field_var + deleted_var
#   
#   return(list(expectation = field_exp,
#               variance = field_var))
# }




#### Change naming, do we need to centre automatically? ####

#' Project and reconstruct a given field
#'
#' Gives the reconstruction of a field using a basis, by projecting and back-projecting on this basis.
#'
#' @param field Vector over original field
#' @param basis Basis matrix
#' @param ... Options to pass to [project()]
#'
#' @returns Reconstruction of the original field.
#'
#' @examples
#'
#' @export
recon_field <- function(field, basis, ...){
  coeffs <- project(field, basis, ...)
  recons <- recon(coeffs, basis)
  return(recons)
}





#' Matrix projection
#'
#' Projects a variance matrix onto a given basis
#'
#' @param mat A square matrix to be projected onto the basis
#' @param basis The basis to project with
#' @param weightinv The inverse of positive definite matrix W. If NULL, uses the standard projection, otherwise projects in the norm given by W.
#'
#' @returns The projection of the original matrix on the basis.
#'
#' @export
project_var <- function(mat, basis, weightinv = NULL){
  if (is.null(weightinv)){
    proj <- t(basis) %*% mat %*% basis
  }
  else {
    V <- t(basis) %*% weightinv %*% basis
    Q <- chol(V)
    y <- backsolve(Q, diag(ncol(basis)), transpose = TRUE)
    x <- backsolve(Q, t(basis) %*% weightinv, transpose = TRUE)
    comp <- crossprod(y, x)
    proj <- comp %*% mat %*% t(comp)
  }
  return(proj)
}




#' Reconstruction error
#'
#' Calculates the reconstruction error, R_W(basis, obs), of the observations given a basis and W.
#'
#' @param obs The observations
#' @param basis Basis to project and reconstruct the observations with
#' @param weightinv Inverse of weight matrix W. If NULL (default), calculates the mean squared error
#' @param scale If TRUE, scales by the dimension (so analogous to mean squared error)
#'
#' @returns The reconstruction error
#'
#' @export
recon_error <- function(obs, basis, weightinv = NULL, scale = FALSE){
  if (is.null(weightinv)){
    weightinv <- 0
    attr(weightinv, 'diagonal') <- attr(weightinv, 'identity') <- TRUE
  }
  field <- recon_field(obs, basis, weightinv)
  A <- c(obs) - field
  
  if (scale == TRUE){
    s <- length(c(obs))
  }
  else {
    s <- 1
  }
  if (attributes(weightinv)$diagonal == FALSE){
    wmse <- (t(A) %*% weightinv %*% A)/ s
  }
  else {
    if (attributes(weightinv)$identity == TRUE){
      wmse <- crossprod(A)/ s
    }
    else {
      wmse <- crossprod(A/(1/diag(weightinv)), A)/ s
    }
  }
  return(as.numeric(wmse))
}


# Do we need a flag for centred?

#' Reconstruction errors
#' 
#' Calculates reconstruction error of observations for each truncation of a basis
#' 
#' @param obs (Centred) observation vector
#' @param basis The basis to project onto
#' @param weightinv the inverse of \eqn{\ell \times \ell} positive definite weight matrix \eqn{\textbf{W}}. If NULL, the identity matrix is used
#' 
#' @returns Vector of reconstruction errors for the observations
#' 
#' @export
errors <- function(basis, obs, weightinv=NULL){
  p <- ncol(basis)
  ell <- nrow(basis)
  err <- numeric(p)
  if (is.null(weightinv)){
    weightinv <- diag(ell)
    attr(weightinv, 'diagonal') <- attr(weightinv, 'identity') <- TRUE
  }
  for (i in 1:p){
    err[i] <- recon_error(obs, basis[,1:i], weightinv, scale = TRUE)
  }
  return(err)
}





#' Calculating the proportion of data explained by a basis
#'
#' Calculates the proportion of the data that is explained by projection onto a basis.
#'
#' @param data_basis Object containing the basis `$basis`.
#' @param q The first $q$ basis vectors to use
#' @param data The data to be explained, if it's not `data_basis$centred_field`.
#' @param ... Arguments to pass to `[var_single()]`
#'
#' @returns The proportion of variability in the data explained by each basis vector individually and cumulatively
#'
#' @export
var_explained <- function(data_basis, q = 10, data = NULL, ...){
  
  # If don't provide different set of fields, assumes calculating variance explained across centred_field
  if (is.null(data)){
    data <- data_basis$centred_field
  }
  
  if (q > ncol(data_basis$basis)){
    q <- ncol(data_basis$basis)
  }
  
  vars <- rep(NA, q)
  for (i in 1:q){
    vars[i] <- var_single(data_basis$basis[,i], data, ...)
  }
  
  vars <- data.frame(q = 1:q,
                     Var = vars,
                     Total = cumsum(vars))
  
  return(vars)
}




#' Calculating the proportion of data explained by a basis
#'
#' Calculates the proportion of the data that is explained by projection onto a basis.
#'
#' @param basis The basis
#' @param data The data to be explained
#' @param weightinv Inverse of W (identity if NULL)
#' @param total_sum The total sum of squares of the data with respect to W
#' @param psi t(original_basis) %*% weightinv %*% original_basis, where the new basis is a linear combination of some original basis
#' @param basis_lincom Vector of linear combinations (if new basis is a linear combination of some original basis)
#'
#' @returns The proportion of variability in the data that is explained by the basis
#'
#' @export
var_single <- function(basis, data, weightinv = NULL, total_sum = NULL, psi = NULL, basis_lincom = NULL){
  coeffs <- project(data, basis, weightinv)
  recon <- basis %*% t(coeffs)
  if (is.null(weightinv)){
    explained <- crossprod(c(recon))/crossprod(c(data))
  }
  else {
    if (is.null(psi)){
      if (attributes(weightinv)$diagonal == TRUE){
        explained_num <- sum(t(recon)^2 %*% diag(weightinv))
      }
      else {
        explained_num <- sum(diag(t(recon) %*% weightinv %*% recon))
      }
    }
    else {
      stopifnot(!is.null(basis_lincom))
      explained_num <- t(coeffs) %*% t(basis_lincom) %*% psi %*%
        basis_lincom %*% coeffs
      explained_num <- sum(diag(explained_num))
    }
    #explained_num <- 0
    #for (i in 1:dim(data)[2]){
    #  explained_num <- explained_num + t(recon[,i]) %*% weightinv %*% recon[,i]
    #}
    #explained_den <- 0
    #for (i in 1:dim(data)[2]){
    #  explained_den <- explained_den + t(data[,i]) %*% weightinv %*% data[,i]
    #}
    if (is.null(total_sum)){
      if (attributes(weightinv)$diagonal == TRUE){
        explained_den <- sum(t(data)^2 %*% diag(weightinv))
      }
      else {
        explained_den <- sum(diag(t(data) %*% weightinv %*% data))
      }
    }
    else {
      explained_den <- total_sum
    }
    explained <- explained_num / explained_den
  }
  return(explained)
}




#' Number of basis vectors required to explain proportion of data
#'
#' Finds the truncated basis that explains a set proportion of the variability in the data.
#'
#' @param data_basis Object created by [create_data_basis()], containing basis, centred fields, and other information
#' @param vtot The total proportion of variability in the data to be explained by the truncated basis
#' @param weightinv The inverse of W
#'
#' @returns The number of basis vectors required to explain vtot of the data.
#'
#' @export
explain_prop <- function(data_basis, vtot = 0.95, weightinv = NULL){
  v <- 0
  q <- 0
  while (v < vtot & q < ncol(data_basis$basis)){
    v <- var_single(data_basis$basis[,1:(q+1)], data_basis$centred_field, weightinv)
    q <- q + 1
  }
  return(q)
}






