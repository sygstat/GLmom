# Compare instants on a single time scale. Converting each time through
# as.character() would lose fractions of seconds and mix time zones.
.time_kind <- function(x) {
  if (inherits(x,"POSIXct")) return("POSIXct")
  if (inherits(x,"Date")) return("Date")
  if (!is.object(x) && is.numeric(x)) return("numeric")
  stop("Use numeric times, Date, or POSIXct throughout.")
}

.time_check <- function(x,ref,n,allow.na=FALSE) {
  if (!identical(.time_kind(x),.time_kind(ref)) || !is.null(dim(x)) ||
      length(x)!=n || any(is.infinite(x)) || any(is.nan(x)) || (!allow.na && anyNA(x)))
    stop("Supply complete, aligned times of the same type.")
  as.numeric(x)
}

.forecast_times <- function(target,origin) {
  t <- .time_check(target,target,length(target))
  o <- .time_check(origin,target,length(target))
  if (!length(t) || is.unsorted(t,strictly=TRUE) || any(o>t))
    stop("Use distinct increasing targets and a decision time at or before each target.")
  list(target=t,origin=o)
}

#' Recover a single archived predictor record for each forecast origin
#' @export
gev_vintage <- function(target,origin,archive,valid,issued) {
  when <- .forecast_times(target,origin)
  if (!is.data.frame(archive) || !ncol(archive) || anyDuplicated(names(archive)) ||
      anyNA(names(archive)) || any(!nzchar(names(archive))))
    stop("Supply an archive data frame with distinct predictor names.")
  time <- .time_check(valid,target,nrow(archive))
  issue <- .time_check(issued,target,nrow(archive))
  n <- length(target)
  idx <- match(time,when$target)
  eligible <- which(!is.na(idx) & issue<=when$origin[idx])
  row <- rep(NA_integer_,n)
  if (length(eligible)) {
    # Select a complete record. A second record at the winning time is
    # ambiguous even when the archive happens to be sorted.
    j <- eligible[order(idx[eligible],-issue[eligible],method="radix")]
    first <- which(!duplicated(idx[j]))
    k <- first[first<length(j)]
    if (any(idx[j[k]]==idx[j[k+1L]] & issue[j[k]]==issue[j[k+1L]]))
      stop("More than one record at the latest eligible issue time.")
    row[idx[j[first]]] <- j[first]
  }
  total <- tabulate(idx,nbins=n)
  available <- tabulate(idx[eligible],nbins=n)
  # Never fill an unavailable forecast from the response or a later issue.
  data <- archive[row,,drop=FALSE]
  rownames(data) <- NULL
  audit <- data.frame(target=target,origin=origin,record=row,issued=issued[row],
      records=total,eligible=available,status=ifelse(!is.na(row),"selected",
                           ifelse(total>0L,"late","missing")),
      row.names=NULL,stringsAsFactors=FALSE)
  list(data=data,audit=audit)
}

# The inner callback keeps only the group map and the dates of completed
# samples. Do not retain response values, fitted models or caller data.
.forward_inner <- function(groups,times,available,k) {
  force(groups)
  force(times)
  force(available)
  force(k)
  last <- vapply(groups,max,1L)
  # All scores in an inner assessment must be known at selection time.
  function(ids) {
    eligible <- logical(length(available))
    eligible[ids] <- TRUE
    candidates <- which(eligible[last])
    completed <- candidates[vapply(groups[candidates],function(i)all(eligible[i]),TRUE)]
    if (length(completed)<k) stop("Too few complete inner assessment blocks.")
    take <- completed[length(completed)-rev(seq_len(k))+1L]
    lapply(groups[take],function(test) .forward_split(test,times,available,ids))
  }
}

.forward_split <- function(test,times,available,ids) {
  limit <- min(times$origin[test])
  train <- ids[ids<test[1L] & !is.na(available[ids]) & available[ids]<=limit]
  if (length(train)<6L)
    stop("Fewer than six training responses available before a block.")
  list(train=train,test=test)
}

#' Plan forward validation with delayed response availability
#' @export
gev_forward <- function(target,origin,available,assess,block=seq_along(target),inner=0L) {
  times <- .forecast_times(target,origin)
  n <- length(target)
  release <- .time_check(available,target,n,allow.na=TRUE)
  if (any(release<times$target,na.rm=TRUE))
    stop("A response cannot be released before its target.")
  valid <- function(x) (is.numeric(x) || is.character(x) || is.factor(x)) &&
    is.null(dim(x)) && length(x)>0L && !anyNA(x) && all(nzchar(as.character(x)))
  if (!valid(block) || length(block)!=n || !valid(assess) || anyDuplicated(assess))
    stop("Supply a block label per target and distinct assessment labels.")
  block <- as.character(block)
  assess <- as.character(assess)
  if (anyDuplicated(rle(block)$values) || !all(assess %in% block))
    stop("Blocks must be contiguous and include all assessment labels.")
  if (!is.numeric(inner) || length(inner)!=1L || !is.null(dim(inner)) ||
      !is.finite(inner) || inner<0L || inner>n || inner!=floor(inner))
    stop("inner must be a nonnegative integer no larger than the sample size.")
  groups <- split(seq_len(n),factor(block,levels=unique(block)))
  splits <- lapply(groups[assess],.forward_split,times=times,available=release,ids=seq_len(n))
  build <- if (inner>0L) .forward_inner(groups,times,release,as.integer(inner))
  cutoff <- vapply(splits,function(s)s$test[which.min(times$origin[s$test])],1L)
  latest <- vapply(splits,function(s)s$train[which.max(release[s$train])],1L)
  audit <- data.frame(split=assess,cutoff=origin[cutoff],last.release=available[latest],
           train.n=vapply(splits,function(s)length(s$train),1L),
           held.back=vapply(splits,function(s)s$test[1L]-1L-length(s$train),1L),
           test.n=vapply(splits,function(s)length(s$test),1L),
           row.names=NULL,stringsAsFactors=FALSE)
  list(splits=splits,inner=build,audit=audit)
}
