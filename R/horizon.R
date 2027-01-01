# Construct the information available at one origin. Only a declared
# time column can be read from the assessment rows at prediction time.
.horizon_future <- function(future,train,test,clock,response) {
  if (is.null(future)) return(list(paths=list(known=clock),weights=c(known=1)))
  a <- .future_paths(future,train,test)
  a$paths <- lapply(a$paths,function(path) {
    if (response %in% names(path)) stop("A future path contains the response.")
    for (id in names(clock)) {
      if (id %in% names(path) && (!is.numeric(path[[id]]) ||
          !is.null(dim(path[[id]])) || !isTRUE(all(path[[id]]==clock[[id]]))))
        stop("Future times disagree with the assessment times.")
      path[[id]] <- clock[[id]]
    }
    path
  })
  a
}

.horizon_path <- function(fit,train,y,time,clock,paths) {
  if (inherits(fit,"gevreg")) {
    if (length(fit$fits)!=1L) stop("Select a single fit from the regression group.")
    fit <- fit$fits[[1L]]
  }
  n <- nrow(clock)
  single <- function(z) gev_scenarios(list(known=z),c(known=1))
  if (!is.function(fit)) {
    if (!inherits(fit,c("glme","magev","lme11","glme11","lmegev","gevma")))
      stop("A model must return one fitted model or a prediction function.")
    same <- function(x,y) identical(as.numeric(x),as.numeric(y))
    if (!same(fit$data,train[[y]])) stop("Fitted responses differ from the training data.")
    if (inherits(fit,c("lme11","glme11"))) {
      if (is.null(time) || !same(fit$time,train[[time]]))
        stop("Supply a time column matching the GEV11 training times.")
      return(single(list(object=fit,time=clock[[time]])))
    }
    if (!inherits(fit,c("lmegev","gevma")) ||
        (inherits(fit,"gevma") && fit$constant) ||
        (inherits(fit,"lmegev") && length(fit$location)==1L && length(fit$log.scale)==1L))
      return(single(list(object=fit,blocks=n)))
  }
  if (inherits(paths,"error")) stop(paths)
  branch <- function(name) {
    d <- paths$paths[[name]]
    if (!is.function(fit)) return(list(object=fit,newdata=d))
    z <- tryCatch(fit(d),error=function(e)
      stop("Scenario '",name,"': ",conditionMessage(e),call.=FALSE))
    if (inherits(z,"gevensemble")) return(z)
    if (!is.data.frame(z) || nrow(z)!=n)
      stop("Scenario '",name,"' must return one parameter row per block.")
    z
  }
  a <- stats::setNames(lapply(names(paths$paths),branch),names(paths$paths))
  if (any(vapply(a,inherits,TRUE,what="gevensemble")))
    return(.ensemble_paths(a,paths$weights,n))
  gev_scenarios(a,paths$weights)
}

.horizon_loss <- function(x,y,target,alpha) {
  if (target=="brier") return((x-y)^2)
  if (x>=y) (x-y)*alpha else (y-x)*(1-alpha)
}

# A failed branch invalidates the forecast. Keep failures per target so
# that a failed inversion cannot silently remove a probability forecast.
.horizon_evaluate <- function(path,level,risk,k,response,history) {
  event <- is.null(risk)
  if (event && inherits(level,"error")) stop(level)
  if (inherits(path,"error")) stop(path)
  if (inherits(path,"ensemblepaths")) return(.ensemble_score(path,level,risk,k,response))
  if (inherits(history,"error")) stop(history)
  z <- if (event) gev_risk(path,level,k) else gev_design(path,risk,k)
  # A single uniform rank for all blocks makes the exceedance
  # events nested within each path. Mix only after ordering each path.
  shared <- if (event) sum(path$weights*vapply(path$paths,function(a) {
    p <- .block_probs(a,level)$p
    if (a$constant) p else sort(p,decreasing=TRUE)[k]
  },0)) else NA_real_
  lo <- z$lower
  hi <- z$upper
  pred <- if (is.null(history)) z$independent else
    .checker_value(path,history,if(event)level else risk,k,!event,c(lo,hi))
  if (!all(is.finite(c(lo,hi,pred)))) stop("Non-finite forecast.")
  # Inverting nearly coincident roots can reverse their order by a few ulps.
  tol <- 1e-10*max(1,abs(c(lo,hi,pred)))
  if (lo>pred+tol || hi<pred-tol) stop("Forecast outside its bounds.")
  lo <- min(lo,pred)
  hi <- max(hi,pred)
  loss <- function(x) .horizon_loss(x,response,if(event)"brier" else "quantile",risk)
  scores <- c(loss(pred),loss(min(hi,max(lo,response))),max(loss(lo),loss(hi)))
  if (any(!is.finite(scores))) stop("Non-finite loss.")
  c(pred,lo,hi,scores,shared)
}

.horizon_origin <- function(models,data,s,tag,response,time,future,level,risk,k,history) {
  train <- data[s$train,,drop=FALSE]
  clock <- data[s$test,if(is.null(time)) character() else time,drop=FALSE]
  rownames(clock) <- NULL
  paths <- tryCatch(.horizon_future(future,train,s$test,clock,response),error=identity)
  h <- if (!is.null(history)) tryCatch({
    r <- history(train)
    if (is.null(r)) stop("The history function returned NULL.")
    .checker_history(r,length(s$test))
  },error=identity)
  brier <- !is.null(level)
  if (brier && !is.function(level)) level <- unname(level)
  if (is.function(level)) level <- tryCatch({
    u <- level(train)
    if (!.scalar_number(u)) stop("Invalid training threshold.")
    unname(u)
  },error=identity)
  bad <- inherits(level,"error")
  obs <- sort(data[[response]][s$test],decreasing=TRUE)[k]
  goals <- c(if (brier) "brier",if (!is.null(risk)) "quantile")
  rows <- data.frame(split=tag,blocks=length(s$test),
    target=rep(goals,each=length(k)),at.least=rep(k,length(goals)),
    level=c(if (brier) rep(if(bad) NA_real_ else level,length(k)),
            if (!is.null(risk)) rep(NA_real_,length(k))),
    risk=c(if (brier) rep(NA_real_,length(k)),if (!is.null(risk)) rep(risk,length(k))),
    observed=c(if(brier) if(bad) rep(NA_real_,length(k)) else as.numeric(obs>level),
               if(!is.null(risk)) obs),stringsAsFactors=FALSE)
  run <- function(id) {
    path <- tryCatch(.horizon_path(models[[id]](train),train,response,time,clock,paths),
                     error=identity)
    out <- rows
    out$model <- id
    out$detail <- ""
    a <- matrix(NA_real_,nrow(out),7L,dimnames=list(NULL,
      c("estimate","lower","upper","loss","loss.lower","loss.upper","shared")))
    for (i in seq_len(nrow(out))) {
      z <- tryCatch(.horizon_evaluate(path,level,if(out$target[i]=="quantile")risk,
                           out$at.least[i],out$observed[i],h),error=identity)
      if (inherits(z,"error")) out$detail[i] <- conditionMessage(z) else a[i,] <- z
    }
    out$ok <- is.finite(a[,1L])
    cbind(out,a)
  }
  do.call(rbind,lapply(names(models),run))
}

.horizon_choice <- function(tab,ids,tag) {
  scores <- do.call(rbind,lapply(ids,function(id) {
    a <- tab[tab$model==id,,drop=FALSE]
    avg <- function(x) if (all(a$ok)) mean(x) else NA_real_
    data.frame(split=tag,model=id,scheduled=nrow(a),failed=sum(!a$ok),
      mean.loss=avg(a$loss),lower=avg(a$loss.lower),upper=avg(a$loss.upper),
      stringsAsFactors=FALSE)
  }))
  j <- if (all(scores$failed==0L)) which.min(scores$mean.loss) else NA_integer_
  tied <- separated <- NA
  if (!is.na(j)) {
    tied <- sum(scores$mean.loss==scores$mean.loss[j])>1L
    separated <- scores$upper[j]<min(scores$lower[-j])
  }
  list(scores=scores,decision=data.frame(split=tag,model=ids[j],
    mean.loss=scores$mean.loss[j],tie=tied,separated=separated,stringsAsFactors=FALSE))
}

.horizon_selected <- function(rows,choice) {
  if (!is.na(choice)) return(rows[rows$model==choice,,drop=FALSE])
  a <- rows[rows$model==rows$model[1L],,drop=FALSE]
  a$model <- NA_character_
  a$ok <- FALSE
  a$detail <- "Selection unavailable due to incomplete inner validation."
  a[c("estimate","lower","upper","loss","loss.lower","loss.upper","shared")] <- NA_real_
  a
}

#' Evaluate exceedance counts and order statistics over forecast horizons
#' @export
gev_horizon <- function(models,data,splits,response,level=NULL,risk=NULL,
                        at.least=1L,time=NULL,future=NULL,inner=NULL,criterion=NULL,
                        stress=NULL,history=NULL) {
  ids <- names(models)
  if (!is.list(models) || !length(models) || is.null(ids) || anyNA(ids) ||
      any(!nzchar(ids)) || anyDuplicated(ids) || !all(vapply(models,is.function,TRUE)))
    stop("Supply a named list of fitting functions with distinct names.")
  column <- function(x) is.character(x) && length(x)==1L && !is.na(x) &&
    nzchar(x) && x %in% names(data) && is.numeric(data[[x]]) &&
    is.null(dim(data[[x]])) && all(is.finite(data[[x]]))
  if (!is.data.frame(data) || anyDuplicated(names(data)) || !column(response))
    stop("Supply a data frame and the name of a finite numeric response.")
  if (!is.null(time) && (!column(time) || time==response ||
      is.unsorted(data[[time]],strictly=TRUE)))
    stop("Supply a different, strictly increasing numeric time column.")
  if (!is.null(future) && !is.function(future)) stop("future must be a function.")
  if (!is.null(history) && !is.function(history)) stop("history must be a training function.")
  if (is.null(level) && is.null(risk)) stop("Supply a level, a risk, or both.")
  if (!is.null(level) && !is.function(level) &&
      !.scalar_number(level))
    stop("level must be a finite scalar or a training function.")
  if (!is.null(risk) && (!.scalar_number(risk) || risk<=0 || risk>=1))
    stop("Supply one risk strictly between zero and one.")
  if (!is.null(stress) && (is.null(level) || !is.numeric(stress) ||
      !length(stress) || !is.null(dim(stress)) || anyDuplicated(stress) ||
      any(!is.finite(stress) | stress<0 | stress>1)))
    stop("Stress weights require a level and distinct values from zero to one.")
  splits <- .reg_splits(splits,nrow(data))
  n <- length(splits[[1L]]$test)
  check <- function(g) for (s in g) {
    if (length(s$test)!=n || is.unsorted(c(s$train,s$test),strictly=TRUE))
      stop("Use increasing train then test indices and a common horizon length.")
  }
  check(splits)
  k <- at.least
  if (!is.numeric(k) || !is.null(dim(k)) || !length(k) || anyDuplicated(k) ||
      any(!is.finite(k) | k<1 | k>n | k!=floor(k)))
    stop("Use distinct integer counts from one to the horizon length.")
  run <- function(g,u,alpha) {
    rows <- lapply(names(g),function(tag)
      .horizon_origin(models,data,g[[tag]],tag,response,time,future,u,alpha,as.integer(k),history))
    do.call(rbind,rows)
  }
  stack <- function(x) {
    z <- do.call(rbind,unname(x))
    rownames(z) <- NULL
    z
  }
  inside <- plans <- NULL
  if (!is.null(inner)) {
    if (!is.function(inner) || length(ids)<2L)
      stop("Selection needs an inner split function and at least two candidates.")
    targets <- c(if(!is.null(level)) "brier",if(!is.null(risk)) "quantile")
    if (is.null(criterion) && length(targets)==1L) criterion <- targets
    if (!is.character(criterion) || length(criterion)!=1L || !(criterion %in% targets))
      stop("Select one requested criterion, 'brier' or 'quantile'.")
    if (!is.null(stress) && criterion!="brier")
      stop("Stress comparisons require Brier selection.")
    plans <- .inner_plans(splits,inner,nrow(data))
    for (g in plans) check(g)
    inside <- lapply(plans,function(g)
      run(g,if (criterion=="brier") level,if (criterion=="quantile") risk))
  } else if (!is.null(criterion)) stop("criterion requires an inner split function.")
  fixed <- run(splits,level,risk)
  # Score inner records independently of the outer outcomes, including
  # when reselecting under a different within-path dependence assumption.
  assess <- function(rows,history) {
    scores <- choices <- selected <- NULL
    if (!is.null(history)) {
      info <- lapply(names(splits),function(id) .horizon_choice(history[[id]],ids,id))
      scores <- stack(lapply(info,"[[","scores"))
      choices <- stack(lapply(info,"[[","decision"))
      selected <- stack(lapply(seq_len(nrow(choices)),function(i)
        .horizon_selected(rows[rows$split==choices$split[i],,drop=FALSE],choices$model[i])))
    }
    list(fixed=rows,choices=choices,selected=selected,scores=scores)
  }
  base <- assess(fixed,inside)
  if (any(!fixed$ok) || any(base$scores$failed>0L))
    warning("Some forecasts failed. Inspect fixed and inner results.",call.=FALSE)
  sensitivity <- NULL
  if (!is.null(stress)) {
    repeat_at <- function(w) {
      at <- function(a) {
        b <- a[a$target=="brier",,drop=FALSE]
        # Keep complete empirical forecasts fixed at every stress weight.
        use <- !is.na(b$shared)
        b$estimate[use] <- (1-w)*b$estimate[use]+w*b$shared[use]
        b$loss <- (b$estimate-b$observed)^2
        b
      }
      assess(at(fixed),if (!is.null(inside)) lapply(inside,at))
    }
    tabs <- lapply(stress,repeat_at)
    combine <- function(id) {
      if (!is.null(base[[id]])) stack(lapply(seq_along(tabs),function(i)
        data.frame(weight=unname(stress[i]),tabs[[i]][[id]])))
    }
    sensitivity <- stats::setNames(lapply(names(base),combine),names(base))
  }
  c(base,list(inner=inside,criterion=criterion,splits=splits,plans=plans,
              stress=sensitivity))
}
