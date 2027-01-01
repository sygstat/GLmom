# Return complete, ordered assessment records for a selected method.
# The reference layout is reconstructed before dropping any failed rows.
.validation_rows <- function(x,method,plan) {
  need <- c("method","split","index","return.period","observed","loss",
            "estimate","ok","detail","inside","in.hull")
  if (!is.data.frame(x) || !all(need %in% names(x)) ||
      !is.character(method) || length(method)!=1L || is.na(method) ||
      !method %in% x$method)
    stop("Use an existing method name and the full gev_validate result.")
  z <- x[x$method==method,need,drop=FALSE]
  a <- plan$splits
  tr <- plan$period
  n <- vapply(a,function(s) length(s$test),1L)
  idx <- unlist(lapply(a,function(s)s$test),use.names=FALSE)
  ref <- data.frame(split=rep(rep(names(a),n),length(tr)),
              index=rep(idx,length(tr)),return.period=rep(tr,each=length(idx)),
              stringsAsFactors=FALSE)
  ord <- function(x) order(x$return.period,x$index,x$split,method="radix")
  ref <- ref[ord(ref),,drop=FALSE]
  z <- z[ord(z),,drop=FALSE]
  if (nrow(z)!=nrow(ref) || !isTRUE(all(z$split==ref$split &
      z$index==ref$index & z$return.period==ref$return.period)) ||
      !isTRUE(all(z$observed==plan$observed[ref$index])) ||
      !is.logical(z$ok) || anyNA(z$ok) ||
      any(z$ok & (!is.finite(z$loss) | !is.finite(z$estimate) | is.na(z$inside))))
    stop("Missing, duplicated, or inconsistent assessment rows.")
  score <- .quantile_loss(z$observed,z$estimate,z$return.period)
  if (any(z$ok & (!is.finite(score) | z$loss<0 | abs(z$loss-score)>1e-12*(1+score))))
    stop("Loss inconsistent with the observations and predictions.")
  z
}

#' Compare two validation results on their common assessment rows
#' @export
compare_validation <- function(x,from,to,y=x) {
  plan <- attr(x,"validation.plan",exact=TRUE)
  if (is.null(plan) || !identical(plan,attr(y,"validation.plan",exact=TRUE)))
    stop("Use gev_validate results with the same rows, responses, splits and periods.")
  a <- .validation_rows(x,from,plan)
  b <- .validation_rows(y,to,plan)
  paired <- a$ok & b$ok
  pairs <- data.frame(split=a$split,index=a$index,return.period=a$return.period,
        observed=a$observed,ok.from=a$ok,ok.to=b$ok,paired=paired,
        estimate.from=a$estimate,estimate.to=b$estimate,
        exceed.from=a$observed>a$estimate,exceed.to=b$observed>b$estimate,
        loss.from=a$loss,loss.to=b$loss,inside.from=a$inside,inside.to=b$inside,
        hull.from=a$in.hull,hull.to=b$in.hull,detail.from=a$detail,detail.to=b$detail,
        stringsAsFactors=FALSE)
  each <- function(t) {
    v <- pairs[pairs$return.period==t,,drop=FALSE]
    # Each original index has unit weight even in overlapping windows.
    k <- v$paired
    idx <- unique(v$index)
    counts <- tabulate(match(v$index[k],idx),nbins=length(idx))
    avg <- function(loss) {
      out <- rep(NA_real_,length(idx))
      if (any(k)) out[counts>0L] <- as.vector(rowsum(loss[k],v$index[k],
                       reorder=FALSE))/counts[counts>0L]
      out
    }
    left <- avg(v$loss.from)
    right <- avg(v$loss.to)
    change <- right-left
    use <- counts>0L
    n <- sum(use)
    value <- if (n) mean(change[use]) else NA_real_
    omitted <- rep(NA_real_,length(idx))
    if (n>1L) omitted[use] <- (sum(change[use])-change[use])/(n-1L)
    reversal <- sign(value)*sign(omitted)<0
    info <- data.frame(return.period=t,index=idx,paired=counts,
          loss.from=left,loss.to=right,difference=change,without=omitted,
          reversal=reversal)
    summary <- data.frame(return.period=t,scheduled=nrow(v),paired=sum(k),
         failed.from=sum(!v$ok.from),failed.to=sum(!v$ok.to),observations=n,
         outside.from=sum(!v$inside.from[k]),outside.to=sum(!v$inside.to[k]),
         mean.from=if(n) mean(left[use]) else NA_real_,
         mean.to=if(n) mean(right[use]) else NA_real_,difference=value,
         reversals=if(n>1L) sum(reversal[use]) else NA_integer_)
    # A support violation and an exceedance of a fitted quantile
    # answer different questions. Counts use rows, means use indices.
    diagnostic <- function(side,method) {
      getcol <- function(s) v[[paste0(s,".",side)]]
      mean.obs <- function(z) if(n) mean(avg(z)[use]) else NA_real_
      over <- getcol("exceed")
      loss <- getcol("loss")
      data.frame(return.period=t,side=side,method=method,paired=sum(k),
          observations=n,exceedances=sum(over[k]),rate=mean.obs(1*over),
          target=1/t,mean.estimate=mean.obs(getcol("estimate")),
          loss.above=mean.obs(ifelse(over,loss,0)),
          loss.below=mean.obs(ifelse(over,0,loss)),
          stringsAsFactors=FALSE)
    }
    diag <- rbind(diagnostic("from",from),diagnostic("to",to))
    list(summary=summary,influence=info,diagnostics=diag)
  }
  tables <- lapply(plan$period,each)
  bind <- function(key) do.call(rbind,lapply(tables,"[[",key))
  if (!all(paired)) warning("Some predictions are unpaired. Inspect the failure counts.",
                            call.=FALSE)
  list(from=from,to=to,summary=bind("summary"),influence=bind("influence"),
       pairs=pairs,diagnostics=bind("diagnostics"))
}
