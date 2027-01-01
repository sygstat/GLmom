# A candidate is one regression specification and one estimation method.
# Keep settings together so that they use the same slopes on every split.
.selection_models <- function(models,n) {
  if (!is.list(models) || !length(models) || is.null(names(models)) ||
      anyNA(names(models)) || any(!nzchar(names(models))) || anyDuplicated(names(models)))
    stop("Supply a named list of model specifications with distinct names.")
  specs <- lapply(models,function(z) {
    if (inherits(z,"formula")) z <- list(formula=z)
    if (!is.list(z) || anyDuplicated(names(z)) ||
        !all(names(z) %in% c("formula","log.scale","future","available","fallback","slopes")) ||
        !inherits(z[["formula"]],"formula") || length(z$formula)!=3L ||
        !is.symbol(z$formula[[2L]]))
      stop("Invalid model specification. See gev_selection.")
    if (!is.null(z$future) && !is.function(z$future))
      stop("Each future provider must be a function.")
    if (is.null(z$log.scale)) z$log.scale <- stats::as.formula("~1",env=baseenv())
    z
  })
  for (z in specs) {
    if (is.null(z$available) && is.null(z$fallback)) next
    mask <- z$available
    id <- z$fallback
    if (!is.logical(mask) || !is.null(dim(mask)) || length(mask)!=n || anyNA(mask) ||
        !is.character(id) || length(id)!=1L || is.na(id) || !id %in% names(specs) ||
        !is.null(specs[[id]]$available) || !is.null(specs[[id]]$fallback))
      stop("Supply an availability flag per row and a separate unconditional fallback model.")
  }
  y <- vapply(specs,function(z)as.character(z$formula[[2L]]),"")
  if (length(unique(y))!=1L) stop("All models must use the same response column.")
  specs
}

# Execute each model on the same original indices. Only completed
# assessment rows can be reused, never fitted objects or mutable designs.
.selection_runner <- function(models,data,plans,outer,periods,reuse) {
  if (reuse) {
    schedule <- .reuse_plan(plans,outer)
    stores <- lapply(models,function(x)new.env(hash=TRUE,parent=emptyenv()))
  }
  routed <- vapply(models,function(m)!is.null(m$fallback),TRUE)
  function(i,reference=NULL) {
    splits <- if (is.null(reference)) plans[[i]] else outer
    results <- stats::setNames(vector("list",length(models)),names(models))
    # Fit each fallback only once, even if several candidates need it.
    # Restore the user's candidate order before applying any tie rule.
    for (name in names(models)[order(routed)]) {
      cache <- if (reuse) .reuse_block(stores[[name]],schedule[[i]])
      m <- models[[name]]
      base <- if (routed[[name]]) results[[m$fallback]]
      results[[name]] <- .validate_plan(m,data,splits,periods,reference,cache,
                                       if (any(routed)) name,base)
    }
    results
  }
}

#' Evaluate model and penalty selection on separate assessment rows
#' @export
gev_selection <- function(models,data,splits,inner,return.period,pen=c("no","ms"),
                          init.rob=TRUE,k.max=2000L,ntry=5L,ftol=1e-6,reuse=FALSE,
                          period.weights=NULL,average=NULL) {
  if (!is.logical(reuse) || length(reuse)!=1L || !is.null(dim(reuse)) || is.na(reuse))
    stop("reuse must be TRUE or FALSE.")
  if (reuse && !identical(init.rob,FALSE))
    stop("Repeated predictions can be reused only with init.rob = FALSE.")
  if (!is.data.frame(data) || !is.function(inner))
    stop("Supply a data frame and a function defining inner splits.")
  specs <- lapply(.selection_models(models,nrow(data)),function(z) {
    m <- .validation_model(z$formula,data,z$log.scale,pen,init.rob,k.max,ntry,ftol,
                           z$future,z$slopes,average)
    m$available <- z$available
    m$fallback <- z$fallback
    m
  })
  methods <- names(specs[[1L]]$specs)
  if (length(specs)*length(methods)<2L) stop("Supply at least two candidates.")
  periods <- .validation_periods(return.period)
  weights <- .selection_weights(period.weights,periods)
  splits <- .reg_splits(splits,nrow(data))
  plans <- .inner_plans(splits,inner,nrow(data))
  run <- .selection_runner(specs,data,plans,splits,periods,reuse)

  # Freeze all decisions before the outer assessment. Losses from the
  # outer results never enter the selection criterion.
  assess <- function(i)
    .selection_scores(run(i),names(splits)[i],splits[[i]]$train,methods,periods)
  scores <- lapply(seq_along(splits),assess)
  choices <- do.call(rbind,lapply(scores,.selection_choose,periods=periods,weights=weights))
  scores <- do.call(rbind,scores)
  rownames(scores) <- rownames(choices) <- NULL
  reference <- .validation_reference(splits,periods,specs[[1L]]$y,rownames(data))
  fixed <- run(length(splits)+1L,reference)
  selected <- .selected_rows(fixed,choices,methods,reference)
  out <- list(selected=selected,choices=choices,scores=scores,fixed=fixed,inner=plans)
  if (!is.null(weights)) out$period.weights <- weights
  out
}
