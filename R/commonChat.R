############################################################################################
## package 'secr'
## commonChat.R
## 2026-11-29
############################################################################################

## Re-evaluate a set of fitted models with one c-hat so that their log-likelihoods, and hence AIC,
## are on a common scale (see AICcompatible). Models are not refitted: each is evaluated at its own
## estimates with the supplied c-hat (method = "none"), which for 'marking' models agreed with a
## full refit to 1e-5 log-likelihood units in the Banff example.

commonChat <- function (object, chat = NULL, ref = NULL, verbose = TRUE, ...) {

    if (inherits(object, "secr")) object <- secrlist(object)
    if (!inherits(object, "secrlist"))
        stop ("object should be a secrlist or a list of fitted secr models")
    if (any(sapply(object, function(x) !inherits(x, "secr"))))
        stop ("components of 'object' must be 'secr' objects")
    if (length(object) < 2)
        stop ("commonChat needs at least two models")
    isCL <- sapply(object, function(x) isTRUE(x$CL))
    if (any(isCL) && !all(isCL))
        stop ("commonChat does not combine CL = TRUE and CL = FALSE fits")

    ## c-hat to share: user's value, or that of the reference model
    if (is.null(chat)) {
        if (is.null(ref)) {
            ## the most general model = the most parameters (first if tied)
            npar <- sapply(object, function(x) length(x$fit$par))
            ref <- which.max(npar)
        }
        else if (is.character(ref)) {
            ref <- match(ref, names(object))
            if (is.na(ref)) stop ("ref does not match a model name")
        }
        chat <- object[[ref]]$details[["chat"]]
        if (is.null(chat)) stop ("reference model has no c-hat in details")
        if (verbose)
            message ("c-hat from model ", if (is.null(names(object))) ref else names(object)[ref],
                     ": ", paste(signif(unlist(chat), 4), collapse = " "))
    }
    chat <- unlist(chat)

    ## a fit's c-hat is held fixed: switch off any computation of c-hat in secr.fit
    newdetails <- list(chat = chat, chatmethod = "simulate", nsim = 0)

    nm <- if (is.null(names(object))) seq_along(object) else names(object)
    out <- lapply(seq_along(object), function(i) {
        if (verbose) message ("Evaluating model ", nm[i], " (", i, " of ", length(object), ")")
        secr.refit(object[[i]], details = newdetails, method = "none", verify = FALSE,
                   biasLimit = NA, trace = FALSE, ...)
    })
    out <- secrlist(out)
    names(out) <- names(object)

    ## models that differ in likelihood components remain incompatible
    ok <- AICcompatible(out)
    if (!all(ok)) {
        warning ("models still not compatible for AIC after setting a common c-hat: ",
                 paste(names(ok)[!ok], collapse = ", "), call. = FALSE)
    }
    attr(out, "chat") <- chat
    out
}
############################################################################################
