###############################################################################
## package 'secr'
## AIC.R
## 2018-01-10
###############################################################################

oneline.secr <- function (secr, k, chat = NULL) {
    
    if (ms(secr$capthist)) {
        n <- sum(sapply (secr$capthist, nrow))
        ncapt <- sum(sapply (secr$capthist, function (x) sum(abs(x>0))))
    }
    else  {
        n  <- nrow(secr$capthist)     # number caught
        ncapt <- sum( abs( secr$capthist)>0)
    }
    
    ## 2015-03-31, 2017-02-10, 2023-05-21
    if (is.null(chat)) chat <- 1.0
    Npar <- secr_nparameters(secr)   ## see utility.R
    nLL <- secr$fit$value
    AICval <- 2*nLL/chat + k *Npar
    AICcval <- ifelse ((n - Npar - 1)>0,
                       2*(nLL/chat + Npar) + 2 * Npar * (Npar+1) / (n - Npar - 1),
                       NA)
    
    c (
        model  = secr_model.string(secr$model, secr$details$userDfn),
        detectfn = secr_detectionfunctionname(secr$detectfn),
        npar   = Npar,
        logLik = -secr$fit$value,
        AIC    = round(AICval, 3),
        AICc   = round(AICcval, 3),
        fitted = secr$fitted
    )
}
############################################################################################

logLik.secr <- function(object, ...) {
    npar <- length(object$fit$par)
    structure (-object$fit$value, df = npar, class = 'logLik')
}

############################################################################################

AIC.secr <- function (object, ..., sort = TRUE, k = 2, dmax = 10, 
                      criterion = c('AIC','AICc'), chat = NULL) {
    allargs <- list(...)
    objectname <- as.character(match.call(expand.dots=FALSE)$object)
    ## 2025-08-04
    if (objectname[1] == '[[') objectname <- paste0(objectname[2], '[[',
                                                    objectname[3],']]')
    modelnames <- (c ( objectname,
                       as.character(match.call(expand.dots=FALSE)$...) ))
    allargs <- secrlist(object, allargs)
    names(allargs) <- modelnames
    AIC(allargs, sort=sort, k=k, dmax=dmax, criterion=criterion, chat=chat)
}
############################################################################################
############################################################################################

AIC.secrlist <- function (object, ..., sort = TRUE, k = 2, dmax = 10, 
                          criterion = c('AIC','AICc'), chat = NULL) {
    
    if (k != 2)
        warning ("k != 2 and AIC.secr output may be mis-labelled", call. = FALSE)
    
    if (length(list(...)) > 0)
        warning ("... argument ignored in 'AIC.secrlist'", call. = FALSE)
    
    if (length(object) > 1) {
        ## check added 2013-10-14
        hcovs <- sapply(object, function(x) if (is.null(x$hcov)) '' else x$hcov)
        if (length(unique(hcovs)) > 1)
            stop ("AIC invalid when models use different hcov")
    }
    
    criterion <- match.arg(criterion)
    quasi <- !is.null(chat)
    modelnames <- names(object)
    allargs <- object
    if (any(sapply(allargs,class) != 'secr'))
        stop ("components of 'object' must be 'secr' objects")
    if (!all(AICcompatible(allargs))) {
        warning ("models not compatible for AIC", call. = FALSE)
    }
    
    output <- data.frame(t(sapply(allargs, oneline.secr, k = k, chat = chat)), 
                         stringsAsFactors = FALSE)
    for (i in 3:6)
        output[,i] <- as.numeric(output[,i])
    
    output$delta <- output[,criterion] - min(output[,criterion])
    OK <- abs(output$delta) < abs(dmax)
    sumdelta <- sum(exp(-output$delta[OK]/2))
    output$wt <- ifelse ( OK, round(exp(-output$delta/2) / sumdelta,4), 0)
    row.names(output) <- modelnames
    if (sort) output <- output [order(output[,criterion]),]
    names(output)[7] <- paste('d',criterion,sep='')
    names(output)[8] <- paste(criterion,'wt',sep='')
    if (nrow(output)==1) { output[,8] <- NULL; output[,7] <- NULL}
    if (quasi) names(output) <- gsub('AIC','QAIC', names(output))
    
    output
}
############################################################################################
############################################################################################


AICcompatible.secrlist <- function(object, ...) {
    allargs <- list(...)
    if (length(allargs)>0) {
        allargs <- secrlist(object, allargs)
    }
    else {
        allargs <- object
    }
    stopifnot(inherits(allargs, "secrlist"))
    if (length(allargs)==1) {
        dataOK <- groupsOK <- CLOK <- hcovOK <- binomNOK <- chatOK <- likOK <- TRUE
    }
    else {
        identicalNF <- function(a,b) {
            # NULL as FALSE for logical
            if (is.logical(a) && !a) a <- NULL
            if (is.logical(b) && !b) b <- NULL
            identical(a,b)
        }
        dataOK <- sapply(allargs[-1], function(x) identical(x$capthist, allargs[[1]]$capthist))
        groupsOK <- sapply(allargs[-1], function(x) identical(x$groups, allargs[[1]]$groups))
        CLOK <- sapply(allargs[-1], function(x) identical(x$CL, allargs[[1]]$CL))
        hcovOK <- sapply(allargs[-1], function(x) identical(x$hcov, allargs[[1]]$hcov))
        binomNOK <- sapply(allargs[-1], function(x) identical(x$details$binomN, allargs[[1]]$details$binomN))
        ## c-hat scales the log-likelihood (or its components) of a fit; if it differs among
        ## models the scaled log-likelihoods are not on a common scale (see secr_chatOK)
        chatOK <- sapply(allargs[-1], function(x) secr_chatOK(x, allargs[[1]]))
        ## telemetry 'marking' fits contain a likelihood component (the pattern of unmarked cues
        ## across detectors) when CL = FALSE (since 2026-12-01 also when D ~ 1); fits from
        ## secr 5.6.1 and earlier differ (D ~ 1 lacked it)
        likOK <- sapply(allargs[-1], function(x) secr_markinglik(x) == secr_markinglik(allargs[[1]]))
    }
    c(data = all(dataOK),  CL = all(CLOK), groups = all(groupsOK), hcov = all(hcovOK),
      binomN = all(binomNOK), chat = all(chatOK), likelihood = all(likOK))
}
############################################################################################

## Do two fits have the same c-hat (all components, all sessions)? NULL and 1 are equivalent.
secr_chatOK <- function (a, b, tol = 1e-6) {
    ## [[ ]] with exact matching: details$chat would partially match details$chatonly
    ca <- unlist(a$details[["chat"]])
    cb <- unlist(b$details[["chat"]])
    if (is.null(ca)) ca <- 1
    if (is.null(cb)) cb <- 1
    if (length(ca) != length(cb)) {
        ## e.g. c(1,1) against 1: equivalent if all values are 1
        return (all(ca == 1) && all(cb == 1))
    }
    isTRUE(all.equal(as.numeric(ca), as.numeric(cb), tolerance = tol))
}

## Does a telemetry 'marking' fit include the component for the pattern of unmarked cues across
## detectors? (generalsecrloglik: every full likelihood, i.e. not CL; before 2026-12-01 only when
## density had covariates, including session)
## FALSE for other fits, so that the check has no effect on them.
secr_markinglik <- function (object) {
    cap <- object$capthist
    tt <- try(telemetrytype(traps(if (ms(cap)) cap[[1]] else cap)), silent = TRUE)
    if (inherits(tt, "try-error") || !identical(tt, "marking")) return (FALSE)
    isTRUE(!object$CL)
}
############################################################################################

AICcompatible.secr <- function(object, ...) {
    allargs <- list(...)
    if (length(allargs)>0) {
        allargs <- secrlist(object, allargs)
    }
    else {
        allargs <- secrlist(object)
    }
    stopifnot(inherits(allargs, "secrlist"))
    AICcompatible(allargs)
}
############################################################################################
