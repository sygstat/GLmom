# Use the stationary estimating equations when neither parameter depends
# on covariates. Keep failures local to their penalty setting.
.stationary_group <- function(y, specs) {
  fits <- lapply(specs, function(s) tryCatch({
    if (inherits(s,"gevma_spec"))
      return(gev_ma(value~1,data.frame(value=y),shape=s$shape,trim=s$trim,
                    aic=s$aic,init.rob=FALSE))
    m <- do.call(glme.gev, c(list(xdat=y, method="profile"), s))
    .fitted_ok(m)
    m
  }, error=identity))
  failed <- vapply(fits, inherits, TRUE, what="error")
  detail <- vapply(fits, function(m) if (inherits(m,"error"))
    conditionMessage(m) else "", "")
  fits[failed] <- list(NULL)
  list(fits=fits, status=data.frame(method=names(specs), ok=!failed,
       detail=detail, stringsAsFactors=FALSE, row.names=NULL))
}

# The only step that estimates parameters. No assessment data are
# supplied to the solver. Slope estimates are shared across penalties.
.validation_fit <- function(model,training) {
  if (model$stationary)
    return(.stationary_group(training[[as.character(model$formula[[2L]])]],model$specs))
  .fit_regression(model$formula,training,model$log.scale,model$specs,model$init.rob,
                  model$k.max,model$ntry,model$ftol,match.call(),model$slopes)
}

# Evaluate the provider once per successful training fit. A failed
# provider is retained as a prediction failure for the whole block.
.validation_block <- function(model,data,split,key,periods) {
  train <- droplevels(data[split$train,,drop=FALSE])
  test <- split$test
  fit <- tryCatch(.validation_fit(model,train),error=identity)
  paths <- NULL
  if (!inherits(fit,"error") && !is.null(model$future))
    paths <- tryCatch(.future_paths(model$future,train,test),error=identity)
  # Separate prediction inputs from the responses used in scoring.
  newdata <- if (!model$stationary && is.null(paths))
    data[test,names(data)!=as.character(model$formula[[2L]]),drop=FALSE]
  x <- list(key=key,test=test,y=model$y[test],stationary=model$stationary,
            newdata=newdata,paths=paths)
  if (!model$stationary && !inherits(fit,"error") && any(fit$status$ok))
    x$design <- fit$fits[[which(fit$status$ok)[1L]]]
  rows <- seq_along(test)
  hull <- .validation_hull(x,rows)
  one <- function(method) {
    m <- if (inherits(fit,"error")) fit else fit$fits[[method]]
    if (is.null(m)) m <- simpleError(fit$status$detail[fit$status$method==method])
    .validation_rows_for_fit(x,m,method,rows,periods,hull)
  }
  do.call(rbind,lapply(names(model$specs),one))
}

.validation_predictors <- function(x,rows) {
  if (inherits(x$paths,"error")) stop(x$paths)
  if (is.null(x$paths)) x$newdata[rows,,drop=FALSE] else .future_frame(x$paths,rows)
}

.validation_hull <- function(x,rows) {
  if (is.null(x$design)) return(rep(NA,length(rows)))
  tryCatch({
    h <- gev_extrapolation(x$design,.validation_predictors(x,rows))$in.hull
    if (is.null(x$paths)) h else apply(matrix(h,nrow=length(rows)),1L,all)
  },error=identity)
}

.validation_prediction <- function(x,m,rows,tr) {
  if (inherits(m,"gevma")) {
    dat <- if (!x$stationary) .validation_predictors(x,rows)
    return(.ma_prediction(m,dat,x$y[rows],x$paths$weights,tr))
  }
  if (x$stationary) {
    support <- as.list(gev_support(m,xdat=x$y[rows]))
    support$estimate <- rep(stats::predict(m,tr),each=length(rows))
  } else {
    dat <- .validation_predictors(x,rows)
    if (!is.null(x$paths))
      return(.future_prediction(m,dat,x$y[rows],x$paths$weights,tr))
    support <- as.list(gev_support(m,xdat=x$y[rows],newdata=dat))
    support$estimate <- as.vector(stats::predict(m,tr,newdata=dat))
  }
  support
}

# Keep method, period, observation order even if a single prediction
# needs individual evaluation. Failures never cause another fit.
.validation_rows_for_fit <- function(x,m,method,rows,tr,hull) {
  out <- data.frame(split=x$key,method=method,index=rep(x$test[rows],length(tr)),
      return.period=rep(tr,each=length(rows)),observed=rep(x$y[rows],length(tr)),
      estimate=NA_real_,loss=NA_real_,in.hull=NA,inside=NA,
      lower=NA_real_,upper=NA_real_,ok=FALSE,detail="",stringsAsFactors=FALSE)
  if (inherits(m,"error") || inherits(x$paths,"error")) {
    out$detail <- conditionMessage(if (inherits(m,"error")) m else x$paths)
    return(out)
  }
  attempt <- tryCatch({
    if (inherits(hull,"error")) stop(hull)
    a <- .validation_prediction(x,m,rows,tr)
    if (length(a$estimate)!=nrow(out) || any(!is.finite(a$estimate)))
      stop("Nonfinite prediction.")
    loss <- .quantile_loss(out$observed,a$estimate,out$return.period)
    if (any(!is.finite(loss))) stop("Nonfinite loss.")
    out$estimate <- a$estimate
    out$loss <- loss
    out$in.hull <- rep(hull,length(tr))
    for (k in c("inside","lower","upper")) out[[k]] <- rep(a[[k]],length(tr))
    out$ok <- TRUE
    out
  },error=identity)
  if (!inherits(attempt,"error")) return(attempt)
  if (length(rows)>1L) {
    parts <- lapply(rows,function(i)
      .validation_rows_for_fit(x,m,method,i,tr,.validation_hull(x,i)))
    return(do.call(rbind,lapply(seq_along(tr),function(j)
      do.call(rbind,lapply(parts,function(z) z[j,,drop=FALSE])))))
  }
  if (length(tr)>1L && !inherits(hull,"error"))
    return(do.call(rbind,lapply(tr,function(t)
      .validation_rows_for_fit(x,m,method,rows,t,hull))))
  out$detail <- conditionMessage(attempt)
  out
}

# A routing decision uses only a declared forecast-time flag. A bad
# prediction or a surprising observation never triggers substitution.
.available_block <- function(model,data,split,key,periods,source,base) {
  usable <- model$available
  test <- split$test[usable[split$test]]
  if (!length(test)) return(base)
  train <- split$train[usable[split$train]]
  take <- usable[base$index]
  if (length(train)<6L) {
    base[take,c("estimate","loss","lower","upper")] <- NA_real_
    base[take,c("inside","in.hull")] <- NA
    base$ok[take] <- FALSE
    base$detail[take] <- "Fewer than six eligible training responses."
  } else {
    s <- list(train=train,test=test)
    z <- .validation_block(model,data,s,key,periods)
    # Both tables use the same method and period order.
    base[take,names(z)] <- z
  }
  base$source[take] <- source
  base$train.n[take] <- length(train)
  base
}
