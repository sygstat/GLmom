.selection_weights <- function(w,periods) {
  if (is.null(w)) return(NULL)
  if (!is.numeric(w) || !is.null(dim(w)) || length(w)!=length(periods) ||
      any(!is.finite(w)) || any(w<=0))
    stop("Supply one positive finite weight for each return period.")
  if (!is.null(names(w))) {
    if (anyDuplicated(names(w)) || !setequal(names(w),as.character(periods)))
      stop("Named weights must match the return periods.")
    w <- w[as.character(periods)]
  }
  w <- w/max(w)
  w <- w/sum(w)
  if (any(w==0)) stop("The period weights cannot be normalized at working precision.")
  stats::setNames(as.numeric(w),as.character(periods))
}

.selection_scores <- function(fits,key,train,methods,periods) {
  one <- function(model) {
    tab <- fits[[model]]
    do.call(rbind,lapply(methods,function(method) {
      do.call(rbind,lapply(periods,function(tr) {
        z <- tab[tab$method==method & tab$return.period==tr,,drop=FALSE]
        # An observation with several forecasts has unit weight. Preserve
        # the outer sample order even when it is not chronological.
        id <- match(z$index,train)
        value <- if (all(z$ok)) {
          if (anyDuplicated(id)) mean(vapply(split(z$loss,id),mean,0))
          else mean(z$loss[order(id)])
        } else NA_real_
        data.frame(split=key,return.period=tr,model=model,method=method,
           scheduled=nrow(z),observations=length(unique(id)),
           failed=sum(!z$ok),mean.loss=value,
           detail=paste(unique(z$detail[!z$ok]),collapse=" / "),stringsAsFactors=FALSE)
      }))
    }))
  }
  do.call(rbind,lapply(names(fits),one))
}

# Scores are in candidate-major order. A joint decision is made once
# for every requested period, including the failure and tie rules.
.selection_choose <- function(scores,periods,weights) {
  k <- length(periods)
  byperiod <- matrix(scores$mean.loss,nrow=k)
  joint <- if (!is.null(weights)) drop(crossprod(weights,byperiod))
  decide <- function(i) {
    z <- scores[seq.int(i,nrow(scores),by=k),,drop=FALSE]
    loss <- if (is.null(joint)) z$mean.loss else joint
    valid <- all(is.finite(loss))
    rank <- order(loss,seq_along(loss))
    j <- if (valid) rank[1L] else NA_integer_
    a <- data.frame(split=z$split[1L],return.period=periods[i],model=z$model[j],
        method=z$method[j],mean.loss=z$mean.loss[j],gap=loss[rank[2L]]-loss[j],
        ties=if (valid) sum(loss==loss[j]) else NA_integer_,stringsAsFactors=FALSE)
    if (!is.null(joint)) a$joint.loss <- unname(loss[j])
    a
  }
  do.call(rbind,lapply(seq_along(periods),decide))
}

# Fixed results use split, method, period, test-row order. Index each
# candidate once rather than scanning a complete table for each choice.
.selected_rows <- function(fixed,choices,methods,plan) {
  a <- fixed[[1L]]
  out <- a[a$method==methods[1L],,drop=FALSE]
  n <- vapply(plan$splits,function(s)length(s$test),1L)
  counts <- rep(n,each=length(plan$period))
  decision <- rep(seq_len(nrow(choices)),counts)
  failed <- is.na(choices$model[decision])
  if (any(failed)) {
    out[failed,c("estimate","loss","lower","upper")] <- NA_real_
    out[failed,c("inside","in.hull")] <- NA
    if ("source" %in% names(out)) {
      out$source[failed] <- NA_character_
      out$train.n[failed] <- NA_integer_
    }
    out$ok[failed] <- FALSE
    out$detail[failed] <- "Selection unavailable due to incomplete inner validation."
  }
  for (name in names(fixed)) {
    tab <- fixed[[name]]
    for (method in methods) {
      take <- !failed & choices$model[decision]==name & choices$method[decision]==method
      if (any(take)) {
        rows <- which(tab$method==method)[take]
        out[take,] <- tab[rows,,drop=FALSE]
      }
    }
  }
  out$method <- "selected"
  rownames(out) <- NULL
  attr(out,"estimation") <- "selected"
  attr(out,"prediction") <- "selected"
  attr(out,"validation.plan") <- plan
  if (!all(out$ok)) warning("Some selected results are incomplete. Inspect scores and selected.",
                            call.=FALSE)
  out
}
