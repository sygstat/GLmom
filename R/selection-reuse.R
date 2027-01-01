# Each schedule belongs to a single call. Dimensions and endpoints
# only locate potential duplicates. Check every index in its original
# order before assigning two requests to a common result.
.reuse_plan <- function(inner,outer) {
  plans <- c(unname(inner),list(outer))
  tasks <- do.call(c,unname(lapply(plans,unname)))
  groups <- integer(length(tasks))
  bucket <- new.env(hash=TRUE,parent=emptyenv())
  hint <- function(x) c(length(x),x[1L],x[length(x)])
  for (i in seq_along(tasks)) {
    x <- tasks[[i]]
    key <- paste(c(hint(x$train),hint(x$test)),collapse=",")
    candidates <- bucket[[key]]
    found <- FALSE
    for (j in candidates) {
      y <- tasks[[j]]
      if (all(x$train==y$train) && all(x$test==y$test)) {
        groups[i] <- j
        found <- TRUE
        break
      }
    }
    if (!found) {
      bucket[[key]] <- c(candidates,i)
      groups[i] <- i
    }
  }
  # Positive IDs are requests with later consumers. A negative ID
  # releases the entry on its last use. Zero bypasses storage entirely.
  later <- duplicated(groups,fromLast=TRUE)
  earlier <- duplicated(groups)
  groups[!later] <- ifelse(earlier[!later],-groups[!later],0L)
  split(groups,rep(seq_along(plans),lengths(plans)))
}

.reuse_block <- function(memory,groups) {
  if (!any(groups!=0L)) return(NULL)
  function(i,key,compute) {
    id <- groups[i]
    if (!id) return(compute())
    token <- as.character(abs(id))
    value <- memory[[token]]
    if (is.null(value)) {
      seed <- get0(".Random.seed",envir=globalenv(),inherits=FALSE)
      value <- compute()
      if (!identical(seed,get0(".Random.seed",envir=globalenv(),inherits=FALSE)))
        stop("Random draws detected in a repeated split. Use reuse = FALSE.")
      memory[[token]] <- value
    } else {
      if (id<0L) rm(list=token,envir=memory)
      value$split <- key
    }
    value
  }
}
