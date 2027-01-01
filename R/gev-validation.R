.stationary_terms <- function(formula,log.scale,data) {
  if (!inherits(log.scale,"formula") || length(log.scale)!=2L)
    stop("Use a one-sided formula for log scale.")
  intercept <- function(f) {
    tt <- stats::terms(f,data=data)
    attr(tt,"intercept")==1L && !length(attr(tt,"offset")) &&
      !length(attr(tt,"term.labels")) && !length(all.vars(stats::delete.response(tt)))
  }
  intercept(formula) && intercept(log.scale)
}

# Compute the upper-quantile weight directly, even when 1 - 1/T rounds to one.
.quantile_loss <- function(y,q,period) {
  e <- y-q
  ifelse(e<0,-e/period,e*(1-1/period))
}

# Resolve the model specification once. The design matrix, slope estimates
# and all transformations that depend on data belong to the training set.
.validation_model <- function(formula,data,log.scale,pen,init.rob,k.max,ntry,ftol,future,
                              slopes=NULL,average=NULL) {
  if (!is.data.frame(data) || anyDuplicated(names(data)) || !inherits(formula,"formula") ||
      length(formula)!=3L || !is.symbol(formula[[2L]]))
    stop("Supply a location formula with a response column and a data frame.")
  y <- data[[as.character(formula[[2L]])]]
  if (!is.numeric(y) || !is.null(dim(y)) || length(y)!=nrow(data) || any(!is.finite(y)))
    stop("The response must be a finite numeric column.")
  .gev11_controls(ntry,ftol)
  stationary <- .stationary_terms(formula,log.scale,data)
  if (stationary && !is.null(slopes)) stop("Use slopes only with a regression.")
  if (!is.null(future) && (stationary || !is.function(future)))
    stop("Use a future function only with a regression.")
  list(formula=formula,log.scale=log.scale,y=y,stationary=stationary,
       specs=.reg_specs(pen,average,ns=!stationary),slopes=slopes,
       future=future,init.rob=init.rob,
       k.max=k.max,ntry=ntry,ftol=ftol)
}

# An inner score needs neither a new validation plan nor a copy of the
# original data. Indices refer to the same observations at every level.
.validate_plan <- function(model,data,splits,periods,plan=NULL,reuse=NULL,
                           source=NULL,fallback=NULL) {
  if (!is.null(fallback))
    rows <- split(seq_len(nrow(fallback)),fallback$split)
  run <- function(i) {
    id <- names(splits)[i]
    compute <- function() {
      s <- splits[[i]]
      if (!is.null(fallback))
        return(.available_block(model,data,s,id,periods,source,
                                fallback[rows[[id]],,drop=FALSE]))
      z <- .validation_block(model,data,s,id,periods)
      if (!is.null(source)) {
        z$source <- source
        z$train.n <- length(s$train)
      }
      z
    }
    if (is.null(reuse)) compute() else reuse(i,id,compute)
  }
  out <- do.call(rbind,lapply(seq_along(splits),run))
  rownames(out) <- NULL
  if (any(!out$ok))
    warning("Incomplete validation rows. Inspect ok and detail before summarizing.",
            call.=FALSE)
  if (!is.null(plan)) {
    attr(out,"validation.plan") <- plan
    attr(out,"estimation") <- if (model$stationary) "stationary" else "regression"
    attr(out,"prediction") <- if (!is.null(fallback)) "routed" else
      if (is.null(model$future)) "conditional" else "mixture"
  }
  out
}

#' Compare conditional GEV quantiles on observations withheld from fitting
#' @export
gev_validate <- function(formula,data,splits,return.period,log.scale=~1,
                         pen=c("no","ms"),init.rob=TRUE,k.max=2000L,
                         ntry=5L,ftol=1e-6,future=NULL,slopes=NULL,average=NULL) {
  if (missing(log.scale)) log.scale <- stats::as.formula("~1",env=baseenv())
  model <- .validation_model(formula,data,log.scale,pen,init.rob,k.max,ntry,ftol,future,
                             slopes,average)
  splits <- .reg_splits(splits,nrow(data))
  periods <- .validation_periods(return.period)
  plan <- .validation_reference(splits,periods,model$y,rownames(data))
  .validate_plan(model,data,splits,periods,plan)
}
