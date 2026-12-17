#' @importFrom CompQuadForm davies
#' @importFrom glmnet cv.glmnet
# Jan 29, 2014
# v22: change from "Davies" to "davies" and "Liu" to "liu"
# Jan 27, 2014
# v21 is modified from v20
# but v21 only keeps the functions required for logistic regression
# since most of the functions are shared between linear and logistic
# removes old functions, burden tests

#library(penalized)

#--------------------------------------------------------------------------------------------------------------
# START: Functions specific to logistic
#
#--------------------------------------------------------------------------------------------------------------
GxEscore.logistic.GCV <- function(Y, Xtilde, Z, V, ridge.penalty.factor=rep(1, ncol(Z)), lasso.select=F, lasso.criterion="lambda.min", lasso.ols=F, ols=F, type="davies",
        lower=NULL, upper=NULL, nintervals=NULL, exact = FALSE, plotGCV=F, plotfile=NA, scale.Z=T, weights.Z=NULL, weights.V=NULL){

        # Y (n x 1 matrix):  binary outcome variable
        # Xtilde (n x qtilde matrix): are the variables adjusted for (not penalized)
        # Z (n x p matrix):  genetic covariates that are adjusted for (penalized)
        # V (n x p matrix): GxE terms that we are testing
        # ridge.penalty.factor: Separate ridge penalty factors can be applied to each coefficient. NaN means excluding the variables
        # lasso.criterion: How to select best lasso coefficients. "lambda.1se" or "lambda.min"
        # lasso.ols: refit OLS after using lasso select variables.
        # n = no. of samples
	      # lower cannot be zero
        # to use a fixed lambda, set nintervals=1
        # NB: if nintervals=1, upper is used and lower is ignored

	    # v20: add three new arguments scale.Z=T, weights.Z=NULL, weights.V=NULL
	    # v20: if nintervals=1, upper is used and lower is ignored
        # v19: gives Liu p-value if Davies doesn't converge
        # modified in v16 to introduce davies method
        # v16 added 3 new arguments  lower, upper and type, otherwise unchanged
        # v16 added some initial checks
        # old version (< v16) is similar to GxEscore.logistic(),
        # except the ridge parameter is selected by GCV
        # v16 also removed p-df LRT
        # v16 has davies method, so isn't similar to  GxEscore.logistic()

        if(nrow(Xtilde)!= nrow(Y)) stop("dimensions of Xtilde and Y don't match")
        if(nrow(Z)!= nrow(Y)) stop("dimensions of Z and Y don't match")
        if(nrow(V)!= nrow(Y)) stop("dimensions of V and Y don't match")
        if(type!="davies"&&type!="liu") stop("type has to be either davies or liu")
        #if(lower<=0|upper<=0|lower>upper) stop("lower/upper has to be >0, lower<=upper")
        if(scale.Z==T & is.null(weights.Z)==F) print("Warning: since scale.Z=T, weights.Z are ignored! To use weights as weights.Z, set scale.Z=F")
        if(length(ridge.penalty.factor)!= ncol(Z)) stop("dimensions of penalty factors and Z don't match")
        n <- drop(nrow(Y))

#---------------------------------------------------------------------------
# fit ridge regression model under the null
# Note that all variables should always be centered as otherwise scaling by scale() will be incorrect
#---------------------------------------------------------------------------
        if(is.null(weights.Z)==F & scale.Z==F){
                Z <- t(t(Z) * (weights.Z))
        }
        Z <- scale(Z, center=T, scale=scale.Z)
        W <- cbind(rep(1,n), scale(Xtilde), Z)         # all the variables in the null model
        
        if (ols | lasso.ols){
          upper = 0
          nintervals = 1
        }
        
        
        if(nintervals>1){
          if (lasso.select){
            lasso.fit = cv.glmnet(x = cbind(Xtilde, Z), y = Y, family = c("binomial"),
                                  alpha = 1, penalty.factor = c(rep(0, ncol(Xtilde)), rep(1, ncol(Z))))
            beta_lasso = c(coef(lasso.fit, s = lasso.criterion)[-1])[(ncol(Xtilde) + 1):(ncol(Xtilde) + ncol(Z))]
            ridge.penalty.factor = rep(1, ncol(Z))
            ridge.penalty.factor[which(beta_lasso != 0)] = 1e-20
          }
          
        		lambdahat <- chooseridge.logistic(Y, Xtilde, Z, ridge.penalty.factor, lambdastart=lower, lambdaend=upper,
                	                        intervals=nintervals, plot=plotGCV, file=plotfile, center.Z=F, scale.Z=F, weights.Z=NULL)
        		ridgemodel <- ridge.logistic(Y, Xtilde, Z, ridge.penalty.factor, lambda = lambdahat, center.Z=F, scale.Z=F, weights.Z=NULL)
        		Yhat <- ridgemodel$Yhat
        		
        }else{
          if (lasso.select){
            lasso.fit = cv.glmnet(x = cbind(Xtilde, Z), y = Y, family = c("binomial"),
                                  alpha = 1, penalty.factor = c(rep(0, ncol(Xtilde)), rep(1, ncol(Z))))
            beta_lasso = c(coef(lasso.fit, s = lasso.criterion)[-1])[(ncol(Xtilde) + 1):(ncol(Xtilde) + ncol(Z))]
            ridge.penalty.factor = rep(1, ncol(Z))
            ridge.penalty.factor[which(beta_lasso != 0)] = 1e-20
          }
          lambdahat <- upper
          
          ridgemodel <- ridge.logistic(Y, Xtilde, Z, ridge.penalty.factor, lambda = lambdahat, center.Z=T, scale.Z=scale.Z, weights.Z=weights.Z)
          Yhat <- ridgemodel$Yhat
          
	      }

        lambda <- ridgemodel$lambda
        varhat_vec <- as.vector(Yhat * (1 - Yhat))
        sqrtvarhat_vec <- sqrt(varhat_vec)
        #varhat <- diag(varhat_vec)
        #sigmahat <- solve(varhat)


#---------------------------------------------------------------------------
# Score statistic
#---------------------------------------------------------------------------
        if(is.null(weights.V)==F){
                V <- t(t(V) * (weights.V))
        }
        qtilde <- ncol(Xtilde) + 1
        temp <- lambda * diag(c(rep(0, qtilde), ridge.penalty.factor))
        s2 <- sum((Y - Yhat)^2 / varhat_vec)
        
        M1 <- sqrtvarhat_vec * W
        invM1 <- solve(t(M1) %*% M1 + temp, t(M1))
        
        D0 <- diag(n)
        P0 <- D0 - M1 %*% invM1
        P0_square <- P0 %*% P0
        
        # Variance-weighted kernel matrix
        V_weighted <- sqrtvarhat_vec * V
        K <- V_weighted %*% t(V_weighted)
        
        PKP <- P0 %*% K %*% P0
        
        # Observed test statistic
        Q1 <- t(Y - Yhat) %*% V
        q <- as.numeric(Q1 %*% t(Q1) / s2)
        A <- PKP - q * P0_square
        
        
#---------------------------------------------------------------------------
# p-value from non-central chi-square approximation
#---------------------------------------------------------------------------
        if(type=="liu"){
          pvalue <- Liu.pval(0, A, Yhat)
          Is_converge <- 1

        }else{


#---------------------------------------------------------------------------
# p-value from davies
#---------------------------------------------------------------------------

        daviesout <- Get_PValue_GESAT(A, Yhat, exact = exact)
        pvalue <- daviesout$p.value
        Is_converge <- daviesout$is_converge

        # new in v19: do nchisq/Liu if Davies doesn't converge
        if(Is_converge<=0){
          pvalue <- Liu.pval(0, A, Yhat)
        }

        }

        return(list(pvalue=pvalue, Is_converge=Is_converge, lambda=drop(ridgemodel$lambda)))

}



ridge.logistic <- function(Y, Xtilde, Z, ridge.penalty.factor, lambda=0, center.Z=T, scale.Z=T, weights.Z=NULL){
  
  n <- nrow(Y)
  # Remove markers with NaN penalty factors
  if(any(is.nan(ridge.penalty.factor))){
    Z <- Z[, !is.nan(ridge.penalty.factor), drop=FALSE]
    ridge.penalty.factor <- ridge.penalty.factor[!is.nan(ridge.penalty.factor)]
  }
  
  if(is.null(weights.Z) == F & scale.Z == F){
    Z <- t(t(Z) * weights.Z)
  }
  W <- cbind(Xtilde, scale(Z, center=center.Z, scale=scale.Z))
  penalty.factor <- c(rep(0, ncol(Xtilde)), ridge.penalty.factor)
  penalty.scale <- mean(penalty.factor)
  lambda_glmnet <- lambda / n * penalty.scale
  
  fit <- glmnet(W, Y, family="binomial", alpha=0,
    lambda=lambda_glmnet, penalty.factor=penalty.factor, standardize=F,
    intercept=T, thresh=1e-12)
  
  # Estimated coefficients (including intercept)
  thetahat <- as.matrix(coef(fit))
  
  Yhat <- predict(fit, newx=W, type="response")
  
  return(list(lambda=lambda, thetahat=thetahat, Yhat=Yhat))
}



chooseridge.logistic <- function(Y, Xtilde, Z, ridge.penalty.factor,
                                 lambdastart = NULL, lambdaend = NULL,
                                 intervals = 5, plot = FALSE, file = NA, center.Z = TRUE, scale.Z = TRUE, weights.Z=NULL) {
  n <- nrow(Y)
  
  if (!is.null(weights.Z) && !scale.Z) {
    Z <- t(t(Z) * weights.Z)
  }
  
  W <- cbind(Xtilde, scale(Z, center = center.Z, scale = scale.Z))
  penalty.factor <- c(rep(0, ncol(Xtilde)), ridge.penalty.factor)
  
  # Account for internal normalization of penalty.factor in glmnet
  penalty.scale <- sum(penalty.factor) / ncol(W)
  
  if (!is.null(lambdastart) && !is.null(lambdaend)) {
    lambda <- exp(seq(log(lambdastart), log(lambdaend), length.out = intervals))
    lambda_glmnet <- lambda / n * penalty.scale
    fit_glmnet <- cv.glmnet(W, Y, family = "binomial", alpha = 0, lambda = lambda_glmnet, 
                            penalty.factor = penalty.factor, intercept = TRUE, standardize = FALSE, type.measure = "deviance")
  } else {
    fit_glmnet <- cv.glmnet(W, Y, family = "binomial", alpha = 0,
      penalty.factor = penalty.factor, standardize = FALSE, intercept = TRUE, type.measure = "deviance")
  }
  lambdafinal <- fit_glmnet$lambda.min * n / penalty.scale
  return(lambdafinal)
}

#--------------------------------------------------------------------------------------------------------------
# END: Functions specific to logistic
#-------------------------------------------------------------------------------------------------------------






