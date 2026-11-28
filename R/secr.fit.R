
## 2019-12-03 secr.design.MS uses CL argument
## 2020-08-30 check3D restored for secrlinear arvicola example
## 2021-04-02 allcapped bug fixed  (cannot combine capped, uncapped)
## 2021-04-25 4.4.0
## 2021-06-22 global change fixedpar to fixed for consistency
## 2023-12-16 relativeD
## 2023-12-22 no separate verify for multi-session masks (allows sharefactorLevels warning)
## 2024-07-03 fastproximity losses warning
## 2024-12-22 relativeD merged with CL
## 2025-08-24 default for model not in args
## 2026-06-30 telemetryscale defunct
###############################################################################

secr.fit <- function (capthist,  model = list(), mask = NULL,
                      buffer = NULL, CL = FALSE, detectfn = NULL, binomN = NULL, start = NULL,
                      link = list(), fixed = list(), timecov = NULL, sessioncov = NULL, hcov = NULL,
                      groups = NULL, dframe = NULL, details = list(), method = 'Newton-Raphson',
                      verify = TRUE, biasLimit = 0.01, trace = NULL, ncores = NULL, ...)
    
{
    # Fit spatially explicit capture recapture model
    #
    # Arguments:
    #
    #  capthist   -  capture history object (includes traps object as an attribute)
    #  model      -  formulae for real parameters in terms of effects and covariates
    #  mask       -  habitat mask object
    #  buffer     -  default buffer width should mask not be provided
    #  CL         -  logical switch : conditional likelihood (T) or full likelihood (F)
    #  detectfn   -  code for detection function 0 = halfnormal, 1 = hazard, 2 = exponential etc.
    #  start      -  start values for maximization (numeric vector link scale);
    #                if NULL then 'autoini' function is used
    #  link       -  list of parameter-specific link function names 'log', 'logit', 'identity',
    #                'sin', 'neglog'
    #  fixed      -  list of fixed values for named parameters
    #  timecov    -  data for time covariates if these are used in 'model'
    #  sessioncov -  dataframe of session-level covariates
    #  groups     -  vector of names to group fields in attr(capthist,'covariates') dataframe
    #  dframe     -  optional data frame of design data for detection model (tricky & untested)
    #  details    -  list with several additional settings, mostly of special interest
    #  method     -  optimization method (indirectly chooses
    #  verify     -  logical switch for pre-check of capthist and mask with verify()
    #  trace      -  logical; if TRUE output each likelihood as it is calculated
    #  ...        -  other arguments passed to nlm() or optim()
    
    #################################################
    ## Remember start time
    ptm       <- proc.time()
    starttime <- format(Sys.time(), "%H:%M:%S %d %b %Y")
    desc      <- packageDescription("secr")  ## for version number

    if (is.character(capthist)) {
        capthistname <- capthist; rm(capthist)
        capthist <- get(capthistname, pos=-1)
    }
    if (is.character(mask)) {
        maskname <- mask; rm(mask)
        mask <- get(maskname, pos=-1)
    }
    if (is.character(dframe)) {
        dframename <- dframe; rm(dframe)
        dframe <- get(dframename, pos=-1)
    }
    if (is.character(details)) {
        detailsname <- details; rm(details)
        details <- get(detailsname, pos=-1)
    }
    if (!inherits(capthist, 'capthist'))
        stop ("requires 'capthist' object")

    ###################################################################    
    # optionally replace detector type - moved 2022-04-15
    if (!is.null(details$newdetector)) {
        warning("replacement detector type specified by user")
        if (secr::ms(capthist)) {
            for (i in 1:length(capthist)) {
                if (inherits(details$newdetector, 'list'))
                    detector(traps(capthist[[i]])) <- details$newdetector[[i]]
                else
                    detector(traps(capthist[[i]])) <- details$newdetector
            }
        }
        else {
            detector(traps(capthist)) <- details$newdetector       
        }
    }
    ###################################################################    
    
    # restored 2020-08-30 for secrlinear arvicola example
    capthist <- secr_check3D(capthist) 
    detectortype <- unlist(detector(traps(capthist)))
    anycount <- any(detectortype %in% .localstuff$countdetectors)
    anypoly  <- any(detectortype %in% c('polygon',  'polygonX'))
    anytrans <- any(detectortype %in% c('transect', 'transectX'))
    alltelem <- all(detectortype %in% 'telemetry')
    anytelem <- any(detectortype %in% 'telemetry')
    anysingle <- any(detectortype %in% 'single')
    anycapped <- any(detectortype %in% 'capped')
    allcapped <- all(detectortype %in% 'capped') 
    allpresence <- all(detectortype %in% 'presence')
    anysignal <- any(detectortype %in% 'signal')
    allsignal <- all(detectortype %in% 'signal')
    allsignalnoise <- all(detectortype %in% 'signalnoise')
    anysighting <- any(sighting(traps(capthist)))  # do not confuse 'anysightings' later
    anyindex <- any(detectortype %in% 'index')
    
    ##############################################
    # check valid analysis in secr
    if (anycapped) {
        if (CL) stop("CL not allowed with capped detectors")
        if (!is.null(groups)) stop("groups not implemented for capped detectors")
        if (!allcapped) stop("cannot combine capped and uncapped detector type")
    }
    details$anycapped <- anycapped
    
    #################################################
    ## Default detection function
    
    if (is.null(detectfn)) {
        if (allsignal) {
            detectfn <- 10
            warning ("detectfn not specified; using signal strength (10)")
        }
        else if (allsignalnoise) {
            detectfn <- 12
            warning ("detectfn not specified; using signal-noise (12)")
        }
        else if (anytelem) {
            detectfn <- 14
            warning ("detectfn not specified; using hazard half-normal (14)")
        }
        else if (anypoly | anytrans) {
            detectfn <- 14
        }
        else {
            detectfn <- 0
        }
    }
    else {
        if (anytelem)
            detectfn <- secr_valid.detectfn(detectfn, c(14,16))
        else if (allpresence)
            detectfn <- secr_valid.detectfn(detectfn, 0:8)
        else  if (anypoly | anytrans)
            detectfn <- secr_valid.detectfn(detectfn, 14:19)  ## 2017-04-04, 2021-03-30, 2025-06-25
        else
            detectfn <- secr_valid.detectfn(detectfn)
    }
    #################################################
    if (anysingle) warning ("multi-catch likelihood used for single-catch traps", call. = FALSE)
    if (anycapped) warning ("capped likelihood is an approximation", call. = FALSE)
    
    #################################################
    ## Use input 'details' to override various defaults
    
    defaultdetails <- list(
        distribution = 'poisson',
        hessian = 'auto',
        trace = TRUE,
        LLonly = FALSE,
        centred = FALSE,
        binomN = 0,                      ## Poisson
        cutval = 0,
        minprob = 1e-200,                ## before 2015-05-24 minprob = 1e-50
        tx = 'identity',
        param = 0,
        unmash = FALSE,
        # telemetryscale = 1,            ## dropped 5.5.0 2026-06-30
        ignoreusage = FALSE,
        debug = 0,
        intwidth2 = 0.8,
        usecov = NULL,
        userdist = NULL,
        autoini = 1,
        knownmarks = TRUE,
        nsim = 0,
        chatonly = FALSE,
        chatmethod = "simulate",                 # 2026-10-04 or "analytic"
        chat = NULL,
        savecall = TRUE,
        newdetector = NULL,
        contrasts = NULL,
        grain = 1,
        maxdistance = NULL,
        stackSize = "auto",   ## ignored on Windows
        fastproximity = TRUE,
        Dfn = NULL,              ## optional density reparameterization for trend etc.
        Dlambda = FALSE,
        relativeD = FALSE,
        externalqx = NULL,
        saveprogress = FALSE,
        progressfilename = "progress.RDS",
        safeLL = FALSE,                          # 2026-06-13
        uselog = FALSE,
        telemetryint = "mask",                   # 2026-10-04 or "GH"
        telemetryproduct = FALSE,                # 2026-11-04 hidden; see secr_generalsecrloglikfn
        bysession = FALSE                        # 2026-11-26 experimental; sessions in parallel
    )
    ## with telemetry the product of many fixes can underflow (likelihood fails);
    ## the log-sum forms avoid this at negligible cost 2026-10-06
    if (anytelem) {
        defaultdetails$safeLL <- TRUE
        defaultdetails$uselog <- TRUE
    }
    ## telemetry type 'marking': Gauss-Hermite integration over the activity centres of collared
    ## animals (not available with userdist) and analytic c-hat (unless c-hat is supplied) 2026-11-29
    if (anytelem && any(sapply(if (secr::ms(capthist)) capthist else list(capthist),
                               function(x) identical(telemetrytype(traps(x)), "marking")))) {
        if (is.null(details[["userdist"]])) defaultdetails$telemetryint <- "GH"
        if (is.null(details[["chat"]])) defaultdetails$chatmethod <- "analytic"
    }
    if (!is.null(attr(capthist,'cutval'))) {
        defaultdetails$cutval <- attr(capthist,'cutval')
    }
    else if (secr::ms(capthist)) {
        if (!is.null(attr(capthist[[1]],'cutval')))   ## 2012-09-04
            defaultdetails$cutval <- attr(capthist[[1]],'cutval')
    }
    if (is.logical(details$hessian))
        details$hessian <- ifelse(details$hessian, 'auto', 'none')
    if (!is.null(details$telemetryscale)) {
        warning("telemetryscale redundant in secr >= 5.5.0; try safeLL and uselog")
        details$telemetryscale <- NULL
    }
    details <- replace (defaultdetails, names(details), details)
    if (!is.null(trace)) details$trace <- trace
    
    if (!is.null(binomN)) {
        if (tolower(binomN) == 'usage')
            binomN <- 1   ## code for 'binomial size from usage' 2012-12-22
        if (tolower(binomN) == 'poissonhazard')
            binomN <- -1  ## interpret g() as true detection function 2013-01-07
        details$binomN <- binomN   ## 2011 01 28
    }
    
    details$ncores <- setNumThreads(ncores, stackSize = details$stackSize)
    if (details$LLonly)  {
        details$trace <- FALSE
    }
    
    if (details$param == 1) {
        warning ("Gardner & Royle parameterisation discontinued in secr 3.0, using param = 0")
        details$param <- 0
    }
    
    if (details$savecall) {
        cl   <- match.call(expand.dots=TRUE)
        cl[[1]] <- quote(secr.fit)
    }
    else cl <- NULL
    
    # moved up from after LLonly 2022-03-06
    if (is.null(details$chat))
        details$chat <- matrix(1, nrow = length(session(capthist)), ncol = 3)
    else
        details$chat <- rep(details$chat,3)[1:3]  ## duplicate scalar
  
    
    #################################################
    # 2025-06-17 experimental 
    # passing temporal and spatial scale of behavioural response
    if (!is.null(details$window)) {  
        .localstuff$window <- details$window  
    }
    if (!is.null(details$neighbourhood)) { 
        .localstuff$neighbourhood <- details$neighbourhood  
    }
    
    #################################################
    ## MS - indicator TRUE if multi-session (logical)

    ## sessionlevels - names of sessions (character)
    MS <- secr::ms(capthist)
    sessionlevels <- session(capthist)
    if (is.null(sessionlevels)) sessionlevels <- '1'
    if (alltelem) CL <- TRUE

    #################################################
    ## Optional data check
    if (verify) {
        secr_memo ('Checking data', details$trace)
        test <- verify(capthist, report = 1)
        if (test$errors)
            stop ("'verify' found errors in 'capthist' argument")
        if (!is.null(mask)) {
            notOK <- verify(mask, report = 1)$errors
            if (notOK)
                stop ("'verify' found errors in 'mask' argument")
        }
    }
    
    #################################################
    ## Ensure valid mask
    ## assume traps(capthist) will extract a list of trap layouts
    ## if multi-session (MS == TRUE)
    
    usebuffer <- is.null(mask)    ## flag for later check
    if (usebuffer) {
        if (is.null(buffer)) {
            buffer <- 100
            if (!allpresence)
                warning ("using default buffer width 100 m", call. = FALSE)
        }
        makemaskCH <- function (CH, ...) {
            tr <- traps(CH)
            # specific to a session, don't use global anytelem
            if (any(detector(tr)=='telemetry')) {
                centroids <- t(sapply(telemetryxy(CH), apply, 2, mean))
                tmpxy <- rbind(centroids, data.frame(tr))
                make.mask(tmpxy, ...)
            }
            else make.mask(tr, ...)
        }
        # default is to buffer around both traps and centroids if telemetry
        if (MS) mask <- lapply (capthist, makemaskCH, buffer = buffer, type = "trapbuffer")
        else    mask <- makemaskCH(capthist, buffer = buffer, type = "trapbuffer")
    }
    else {
        if (MS & !ms(mask)) {
            ## inefficiently replicate mask for each session!
            mask <- lapply(sessionlevels, function(x) mask)
        }
    }
    if (MS) {
        # fix class of multi-session mask 2025-03-17
        if (!inherits(mask, c('linearmask','mask'))) {
            if (inherits(mask[[1]], 'linearmask'))
                newclass <- c('linearmask', 'mask', 'list')
            else
                newclass <- c('mask', 'list')
            class (mask) <- newclass
            names(mask) <- sessionlevels
        }
    }
    #################################################
    
    nc <- ifelse (MS, sum(sapply(capthist, nrow)), nrow(capthist))
    
    if (nc < 1) {
        warning (nc, " detection histories")
    }
    if (is.null(details$userdist) & inherits(mask, 'linearmask')) {
        warning ("using Euclidean distances with linear mask")
    }
    
    #################################################
    ## mark-resight
    ## the checks here do not take account of details$markresight 2016-12-05
    if (MS) {
        sighting <- sighting(traps(capthist[[1]]))
        telemetrymarking <- telemetrytype(traps(capthist[[1]])) == "marking"
        Tu <- Tu(capthist[[1]])
        Tm <- Tm(capthist[[1]])
    }
    else {
        sighting <- sighting(traps(capthist))
        telemetrymarking <- telemetrytype(traps(capthist)) == "marking"
        Tu <- Tu(capthist)
        Tm <- Tm(capthist)
    }
    if (telemetrymarking) {
        ## expected sightings are computed as hazard (Poisson counts); binary detection of
        ## unmarked animals is not modelled and gives biased estimates
        dets <- unlist(lapply(if (MS) capthist else list(capthist),
                              function(x) detector(traps(x))))
        ## 2026-11-22 sessions with no collared animals are allowed, but not if none has any
        if (sum(vapply(if (MS) capthist else list(capthist), nrow, 1L)) == 0)
            stop ("telemetrytype 'marking' requires collared animals in at least one session")
        if (any(!dets %in% c("count", "telemetry")))
            stop ("telemetrytype 'marking' requires count detectors; ",
                  "proximity and other binary detector types are not supported")
    }
    if (('pID' %in% names(fixed)) && !is.null(Tm)){
        if ((fixed$pID == 1) && (sum(Tm)>0) && any(unlist(markocc(traps(capthist)))==0))
            warning ("mark-resight nonID sightings ignored when fixed$pID = 1")
    }
    if (sighting && CL && !is.null(Tu) &&  !telemetrymarking) {
        warning ("mark-resight unmarked (but not nonID) sightings ignored when CL = TRUE")
    }
    if (!(details$telemetryint %in% c("mask", "GH")))
        stop ("details$telemetryint should be 'mask' or 'GH'")
    if (details$telemetryint == "GH" && !telemetrymarking)
        stop ("details$telemetryint = 'GH' is currently available only for ",
              "telemetrytype 'marking'")
    if (!(details$chatmethod %in% c("simulate", "analytic")))
        stop ("details$chatmethod should be 'simulate' or 'analytic'")
    if (details$chatmethod == "analytic") {
        sightingonly <- all(sapply(if (MS) capthist else list(capthist), function(x) {
            mo <- markocc(traps(x))
            !is.null(mo) && all(mo == 0)
        }))
        if (!telemetrymarking && !sightingonly)
            stop ("details$chatmethod = 'analytic' is currently available only for ",
                  "telemetrytype 'marking' and sighting-only data (all markocc 0)")
        details$nsim <- 1     # signals that c-hat is wanted (the number of simulations is not used)
    }

    #################################################
    ## optional centring of traps and mask 2010 04 27
    if (details$centred) {
        centre <- function (xy, dxy) {
            xy[,] <- sweep(xy, MARGIN = 2, FUN='-', STATS = dxy)
            xy
        }
        if (MS) {
            nsess <- length(traps(capthist))
            offsetxy <- lapply(traps(capthist), function(xy) apply(xy, 2, mean))
            for (i in 1:nsess) {
                temptraps <- centre(traps(capthist[[i]]), offsetxy[[i]])
                traps(capthist[[i]]) <- temptraps
                mask[[i]] <- centre(mask[[i]], offsetxy[[i]])
                attr(mask[[i]], 'meanSD')[1,1:2] <- attr(mask[[i]], 'meanSD')[1,1:2] -
                    offsetxy[[i]]
                attr(mask[[i]], 'boundingbox') <- centre(attr(mask[[i]], 'boundingbox'),
                                                         offsetxy[[i]])
            }
        }
        else {
            offsetxy <- apply(traps(capthist), 2, mean)
            traps(capthist) <- shift(traps(capthist), -offsetxy)
            mask <- shift.traps(mask, -offsetxy)
            attr(mask, 'meanSD')[1,1:2] <- attr(mask, 'meanSD')[1,1:2] - offsetxy
            attr(mask, 'boundingbox') <- centre(attr(mask, 'boundingbox'), offsetxy)
        }
    }
    
    #################################################
    ## standardize user model and parameterisation
    #################################################
   
    if ('formula' %in% class(model)) model <- list(model)
    model <- secr_stdform (model)  ## named, no LHS
    if (details$relativeD)  CL <- TRUE
    if (all(detectortype %in% c('telemetry'))) {
        model$g0 <- NULL
        model$lambda0 <- NULL
    }
    details$param <- secr_new.param(details, model, CL)
    ## intercept and fix certain models with bad defaults
    model <- secr_updatemodel(model, detectfn, 9, c('g0', 'sigma'), c('b0', 'b1'))
    model <- secr_updatemodel(model, detectfn, 10:13, c('g0', 'sigma'), c('beta0','beta1'))
    model <- secr_updatemodel(model, detectfn, 14:20, 'g0', 'lambda0')
    
    allvars <- unlist(lapply(model, all.vars))
    learnedresponse <- any(.localstuff$learnedresponses %in% allvars) ## || !is.null(dframe)
    timevarying <- any(c('t', 'T', 'tcov', names(timecov)) %in% allvars) ## || !is.null(dframe)
    
    ## 2022-01-05, 2026-08-06
    tvc <- timevaryingcov(traps(capthist))
    if (inherits(tvc, 'list')) tvc <- tvc[[1]]
    timevarying <- timevarying || any(names(tvc) %in% allvars)
    
    ## 2023-03-07 detect multi-session list of time covariate dataframes
    if (inherits(timecov, 'list')) {
        timevarying <- timevarying || any(names(timecov[[1]]) %in% allvars)
    }

    #################################################
    # Spatially varying sigma check (sigmaxy)
    #################################################
    
    if (any(c('sigmaxy','lambda0xy','a0xy','sigmakxy') %in% names(model))) {
        if ('lambda0xy' %in% names(model)) {
            OKdetectfn <- c(14,16)
            OKnames <- .localstuff$DFN[OKdetectfn+1]
            if (!(detectfn %in% OKdetectfn)) {
                stop ("lambda0xy only works with detectfn ", 
                      paste(OKdetectfn, collapse=', '))
            }
            if ('sigmaxy' %in% names(model))
                details$userdist <- secr_siglamxydistfn   # sigmaxy, lambda0xy
            else
                details$userdist <- secr_lambda0xydistfn  # lambda0xy only
        }
        else if ('sigmakxy' %in% names(model)) {
            OKdetectfn <- c(0,1,2,14,15,16,19)
            OKnames <- .localstuff$DFN[OKdetectfn+1]
            if (!(detectfn %in% OKdetectfn)) {
                stop ("sigmakxy only works with detectfn ", 
                      paste(OKdetectfn, collapse=', '))
            }
            if (all(c('D', 'sigmakxy') %in% names(model))) {
                if ('a0xy' %in% names(model))
                    details$userdist <- secr_Dsigmakxya0xydistfn   # D, sigmakxy, a0xy
                else
                    details$userdist <- secr_Dsigmakxydistfn   # D, sigmakxy
            }
            else
                stop("sigmakxy requires D and sigmakxy")
        }
        else if ('a0xy' %in% names(model)) {
            OKdetectfn <- c(14,16)
            OKnames <- .localstuff$DFN[OKdetectfn+1]
            if (!(detectfn %in% OKdetectfn)) {
                stop ("a0xy only works with detectfn ", 
                      paste(OKdetectfn, collapse=', '))
            }
            if ('sigmaxy' %in% names(model)) {
                details$userdist <- secr_siga0xydistfn   # sigmaxy, a0xy
            }
            else
                stop("a0xy requires sigmaxy or sigmakxy")
        }
        else {
            OKdetectfn <- c(0,1,2,14,15,16,19)
            OKnames <- .localstuff$DFN[OKdetectfn+1]
            if (!(detectfn %in% OKdetectfn)) {
                stop ("sigmaxy only works with detectfn ", 
                      paste(OKdetectfn, collapse=', '))
            }
            # hardwire distance function    
            details$userdist <- secr_sigmaxydistfn        # sigmaxy only
        }
    }
    
    ##############################################
    ## 2019-09-01 fast proximity option
    details$fastproximity <- !is.null(details$fastproximity) &&
        details$fastproximity  && 
        all(detectortype %in% c('proximity', 'count')) && 
        !learnedresponse && !timevarying && !anysighting &&
        is.null(groups)
    if (details$fastproximity) {
      if (any(unlist(detector(traps(capthist))) == 'count') && 
          (is.null(details$binomN) || any(details$binomN == 0)))
        count.distrib <- 'poisson'
      else
        count.distrib <- 'binomial'
      ## ensure single occasion 
      ## do it here so that design etc. use reduced capthist
      ## 2022-01-04 added verify = FALSE, dropunused = FALSE
      ## 2022-01-23 enforce all-ones usage if ignoreusage
      ## 2024-07-03 warning if losses ignored
      if (any(unlist(capthist)<0)) {
          warning("fastproximity ignores losses; consider using details = list(fastproximity = FALSE)")
      }
      if (details$ignoreusage) {
        capthist <- secr_uniformusage(capthist)
      }
      capthist <- reduce(capthist, by = 'all', outputdetector = 'count', 
        verify = FALSE, dropunused = FALSE)
      
      if (count.distrib == 'binomial') {
        if (!is.null(details$binomN) && (details$binomN[1]>1)) {
          ## use explicit binomN
          if (secr::ms(capthist)) {
            for (r in 1:length(capthist)) {
              usage(traps(capthist[[r]])) <- usage(traps(capthist[[r]])) * details$binomN[1]
            }
          }
          else {
            usage(traps(capthist)) <- usage(traps(capthist)) * details$binomN[1] 
          }
        }
        details$ignoreusage <- FALSE  ## 2022-01-22
        details$binomN <- 1   ## binomial size from usage
      }
      loglikefn <- secr_fastsecrloglikfn
    }
    else {
      loglikefn <- secr_generalsecrloglikfn
    }
    
    #################################################
    ## which real parameters are fixed?
    #################################################
    
    ## c fixed by default in sigmak parameterisation
    if (details$param %in% 4:6) {
      if (! ("c" %in% names(model))) {
        ## default to fixed c = 0
        if (!("c" %in% names(fixed)))
          fixed$c <- 0
      }
      if (! ("d" %in% names(model))) {
        ## default to fixed d = 0
        if (!("d" %in% names(fixed)))
          fixed$d <- 0
      }
    }
    
    if (alltelem & !("lambda0" %in% names(fixed))) {
        ## default to fixed lambda0 = 1
        fixed$lambda0 <- 1.0
    }
    # if (sighting && (is.null(Tm) || sum(Tm)==0)){
    #     # 2026-09-07
    #     fixed$pID <- 1
    #     warning ("no mark-resight nonID sightings, so fixed$pID = 1")
    # }

    fnames <- names(fixed)
    #################################################
    ## build default model and update with user input
    #################################################
    defaultmodel <- list(D=~1, g0=~1, lambda0=~1,  esa=~1, a0=~1,
                         sigma=~1, sigmak=~1, z=~1, w=~1, c=~1, d=~1,
                         noneuc=~1, sigmaxy=NULL, lambda0xy=NULL, a0xy=NULL,
                         sigmakxy=NULL, beta0=~1, beta1=~1,
                         sdS=~1, b0=~1, b1=~1, pID=~1, pmix=~1)
    # no density model for CL unless 
    # i.  specified by user or 
    # ii. 'Dlambda' parameterisation
    if (CL) {
        if (!is.null(details$Dlambda) && !details$Dlambda) defaultmodel$D <- NULL
    }
    defaultmodel <- replace (defaultmodel, names(model), model)
    details$relativeD <- CL && !is.null(defaultmodel$D)
    
    #################################################
    # finite mixtures 
    #################################################
    
    nmix <- secr_get.nmix(model, capthist, hcov)
    if (nmix > 3)
        stop ("number of latent classes exceeds 3")
    if ((nmix>1) & !is.null(hcov) & !is.null(groups))
        stop ("hcov mixture model incompatible with groups")
    if ((nmix == 1) & ('pmix' %in% c(fnames,names(model))))
        stop ("pmix specified for invariant detection model")

    ## Fixed pmix. For two classes the value is the proportion in the second latent class,
    ## the quantity estimated when pmix is free (the first class has 1 - pmix). It is
    ## implemented as a fixed beta on the usual 'pmix ~ h2' model (see fixedbeta below)
    ## so that every consumer of the real parameters sees class-specific proportions.
    ## Otherwise a fixed value would apply to every class, which is valid only for equal classes.
    fixedpmix <- NULL
    if (nmix > 1 && 'pmix' %in% fnames) {
        ## 2026-10-31 more than two classes: a single value (equal classes), or the proportions
        ## in classes 2..nmix (nmix-1 values), or in all nmix classes (summing to 1)
        if (!is.numeric(fixed$pmix) || any(!is.finite(fixed$pmix)) || any(fixed$pmix <= 0) || any(fixed$pmix >= 1))
            stop ("fixed pmix must be a value between 0 and 1")
        if (nmix == 2) {
            if (length(fixed$pmix) != 1)
                stop ("fixed pmix must be a single value between 0 and 1")
            fixedpmix <- c(1 - fixed$pmix, fixed$pmix)
            fixed <- fixed[names(fixed) != 'pmix']
            fnames <- names(fixed)
        }
        else if (length(fixed$pmix) == 1) {
            if (abs(fixed$pmix - 1/nmix) > 1e-8)
                stop ("with ", nmix, " latent classes a single fixed pmix is applied to every class, ",
                      "so must equal ", round(1/nmix, 4),
                      "; otherwise give the proportions in classes 2 to ", nmix)
        }
        else {
            if (!(length(fixed$pmix) %in% c(nmix-1, nmix)))
                stop ("with ", nmix, " latent classes fixed pmix must have 1, ", nmix-1, " or ", nmix, " values")
            fixedpmix <- if (length(fixed$pmix) == nmix) fixed$pmix else c(1 - sum(fixed$pmix), fixed$pmix)
            if (any(fixedpmix <= 0) || abs(sum(fixedpmix) - 1) > 1e-8)
                stop ("fixed pmix must give positive proportions that sum to 1")
            fixed <- fixed[names(fixed) != 'pmix']
            fnames <- names(fixed)
        }
    }

    if ((nmix>1) & !('pmix' %in% fnames)) {
        if (is.null(model$pmix)) model$pmix <- ~1
        pmixvars <- all.vars(model$pmix)
        if (!any (pmixvars %in% c('h2','h3'))) ## add mixing h2 or h3
        {
            defaultmodel$pmix <- if (nmix == 2)
                update(model$pmix, ~. + h2)
            else
                update(model$pmix, ~. + h3)
        }
        else {
            defaultmodel$pmix <- model$pmix   ## use as-is
            badvar <- !(pmixvars %in% c('session','Session', names(sessioncov),'h2','h3'))
            if (any(badvar))
                stop ("formula for pmix may not include ", pmixvars[badvar])
        }
    }
    details$nmix <- nmix
    
    #################################################
    ## parameter names
    #################################################
    if (MS) 
        marking <- any(sapply(traps(capthist), telemetrytype)=="marking") 
    else 
        marking <- telemetrytype(traps(capthist))=="marking"
    Tmpresent <- !is.null(Tm) && sum(unlist(Tm)) > 0
    pnames <- secr_valid.pnames (details, CL, detectfn, alltelem, sighting, marking, nmix,
                                 Tmpresent)
    
    #################################################
    ## test for irrelevant parameters in user's model
    #################################################
    
    OK <- names(model) %in% pnames
    if (any(!OK))
        stop ("parameters in model not consistent with detectfn etc. : ",
              paste(names(model)[!OK], collapse = ', '))
    OK <- fnames %in% pnames
    if (any(!OK))
        stop ("attempt to fix parameters not in model : ",
              paste(fnames[!OK], collapse = ', '))
    
    #################################################
    ## finalise model
    #################################################
    pnames <- pnames[!(pnames %in% fnames)]   ## drop fixed real parameters
    model <- defaultmodel[pnames]             ## select real parameters
    secr_valid.model(model, CL, detectfn, hcov, details$userdist, names(sessioncov))
    vars <-  unlist(lapply(model, all.vars))
  
    #################################################
    ## Specialisations
    #################################################
    ## 2025-08-05 continue suppressing CL x g even tho' it works for detection;
    ##            status with CL x D~g unresolved
    if (CL & !is.null(groups)) {
        groups <- NULL
        warning ("groups not valid with CL; groups ignored")
    }
    if (CL & secr_var.in.model('g', model))
        stop ("'g' is not a valid effect when 'CL = TRUE'")
    if ((length(model) == 0) & !is.null(fixed))
        stop ("all parameters fixed")     ## assume want only LL
    
    ## mark-resight
    if ('pID' %in% names(model)) {
        pIDvars <- all.vars(model[['pID']])
        if (!all(pIDvars %in% c('session','Session',
                                names(sessioncov),
                                names(covariates(traps)))
        ))
            warning ("predictors in model for pID may be invalid")
    }
    #################################################
    # Link functions (model-specific)
    #################################################
    
    defaultlink <- list(D='log', g0='logit', lambda0='log', esa='log',
                        a0='log', sigma='log', sigmak='log', z='log',
                        w='log', c='identity', d='log', 
                        noneuc='log', sigmaxy='log', lambda0xy='log', a0xy='log',
                        sigmakxy='log', beta0='identity', beta1='neglog', sdS='log',
                        b0='log', b1='neglog',  pID='logit',
                        pmix='logit', cut='identity')
    
    # if (anycount) defaultlink$g0 <- 'log'
    link <- replace (defaultlink, names(link), link)
    link[!(names(link) %in% c(fnames,pnames))] <- NULL
    
    if (!is.null(model$sigmaxy) && (link$sigma != 'log' || link$sigmaxy != 'log')) {
        warning ("for a sigmaxy model both sigma and sigmaxy should use 'log' link")
    }
    
    ##############################################
    # Prepare detection design matrices and lookup
    ##############################################
    secr_memo ('Preparing detection design matrices', details$trace)
    design <- secr.design.MS (capthist, model, timecov, sessioncov, groups, hcov,
                              dframe, ignoreusage = details$ignoreusage, naive = FALSE,
                              CL = CL, contrasts = details$contrasts)
    design0 <- secr.design.MS (capthist, model, timecov, sessioncov, groups, hcov,
                               dframe, ignoreusage = details$ignoreusage, naive = TRUE,
                               CL = CL, contrasts = details$contrasts)
    
    ############################################
    # Prepare density design matrix
    ############################################
  
    D.modelled <- (!CL || details$relativeD) && is.null(fixed$D)
    smoothsetup <- list(D = NULL, noneuc = NULL, sigmaxy = NULL, 
                        lambda0xy = NULL, a0xy = NULL, sigmakxy=NULL)
    grouplevels  <- secr_group.levels(capthist,groups)
    if (!D.modelled) {
        designD <- matrix(nrow = 0, ncol = 0)
        attr(designD, 'dimD') <- NA
        nDensityParameters <- integer(0)
    }
    else {
        if (!is.null(details$userDfn)) {
            ## may provide a function used by secr_getD in functions.R
            ## userDfn(beta[parindx$D], mask, ngrp, nsession), optionally with
            ## arguments sessioncov and session (see secr_calluserDfn)
            designD <- details$userDfn
            if (!is.function(designD))
                stop ("details$userDfn should be a function")
            ## once only: do all sessions share the same mask?
            attr(designD, 'samemask') <- secr_samemask(mask)
            attr(designD, 'sessioncov') <- sessioncov
            ## this form of call returns only coefficient names
            Dnames <- designD('parameters', mask)
        }
        else {
            secr_memo ('Preparing density design matrix', details$trace)
            sessionDvars <- all.vars(model$D) %in% c('session','Session', 'g', names(sessioncov))
            if (!all (sessionDvars) && details$param %in% c(4,5)) {
                if (is.null(details$userdist))
                    stop ("only session and group models allowed for density when details$param = ",
                        details$param)
            }
            temp <- D.designdata( mask, model$D, grouplevels, session(capthist), sessioncov)
            if (any(secr_smooths(model$D))) {
                smoothsetup$D <- secr_gamsetup(model$D, temp)
            }
            ## otherwise, smoothsetup$D remains NULL
            envD <- attr(model$D, '.Environment')
            if (!is.null(envD)) {
              assign('Dfn', identity, envir = envD)
            }
            designD <- secr_general.model.matrix(model$D, data = temp, gamsmth = smoothsetup$D, 
                                            contrasts = details$contrasts)
            attr(designD, 'dimD') <- attr(temp, 'dimD')
            if (MS && !is.null(details[['Dlambda']]) && details[['Dlambda']]) {
                if (all(sessionDvars))
                    attr(designD, 'Dfn') <- Dfn2
                else {
                    stop ("Dlambda does not allow spatial covariates of density in this version")
                }
            }
            else {
                # may be NULL
                attr(designD, 'Dfn') <- details[['Dfn']]
            }
            if(!is.null(attr(designD, 'Dfn'))) {
                nDbeta <- attr(designD, 'Dfn')(designD)
                Dnames <- paste0('D', 1:nDbeta)
            }
            else {
                Dnames <- colnames(designD)
            }
        }
        nDensityParameters <- length(Dnames)
    }

    ###########################################################
    # Prepare additional design matrices for spatial parameters
    ###########################################################
    
    getNE <- function (NEname) {
        # needs  model, mask, grouplevels, sessionlevels, sessioncov, smoothsetup, details
        secr_memo (paste0('Preparing ', NEname, ' design matrix'), details$trace)
        modelNE <- model[[NEname]]
        temp <- D.designdata( mask, modelNE, grouplevels, sessionlevels, sessioncov)
        if (any(secr_smooths(modelNE))) smoothsetup[[NEname]] <<- secr_gamsetup(modelNE, temp)
        out <- secr_general.model.matrix(modelNE, 
                                         data = temp, 
                                         gamsmth = smoothsetup[[NEname]], 
                                         contrasts = details$contrasts)
        attr(out, 'dimD') <- attr(temp, 'dimD')
        out
    }
    NE.modelled <- secr_NEmodelled(details, fixed, .localstuff$spatialparameters)
    # designNE is now a list of old-style 'designNE'
    designNE <- sapply(.localstuff$spatialparameters[NE.modelled], 
                       getNE, simplify = FALSE, USE.NAMES = TRUE)
    
    ############################################
    # Parameter mapping (general)
    ############################################
    if (!is.null(design$designMatrices)) {
        np <- sapply(design$designMatrices, ncol)
    }
    else {
        np <- c(detectpar = 0)
    }
    np <- c(D = nDensityParameters, np)    
    for (NEname in names(designNE)) {
        if (!is.null(designNE[[NEname]])) {
            extra <- colnames(designNE[[NEname]])
            nextra <- length(extra)
            names(nextra) <- NEname
            np <- c(np, nextra) 
        } 
    }
    NP <- sum(np)
    parindx <- split(1:NP, rep(1:length(np), np))
    names(parindx) <- names(np)[np>0]
    if (!D.modelled) parindx$D <- NULL
    data <- secr_prepareSessionData(capthist, mask, details$maskusage, design, 
                    design0, detectfn, groups, fixed, hcov, details)

    ############################################
    # code for start vector shifted to separate function from 4.5.4
    ############################################
    start <- makeStart (start, parindx, capthist, mask, detectfn, link, 
        details, fixed, CL, anypoly, anytrans, alltelem, sighting) 
    # add is.na 2026-08-27
    if (is.null(start) || any(is.na(start))) return(list(call = cl, fit = NULL))
  
    ############################################
    # Single evaluation option
    ############################################
    .localstuff$iter <- 0
    ## 2026-11-26 one cluster for the whole fit; sessions are evaluated by the workers
    if (secr_bysession_on(details$bysession)) {
        secr_bysession_start(data, details$ncores, details$bysession)
        on.exit(secr_bysession_stop(), add = TRUE)
    }
    if (details$LLonly) {
        if (is.null(start) || any(is.na(start)))   ## is.list(start))
            stop ("must provide full vector of beta parameter values in 'start'")
        prep <- proc.time()
        ## analytic c-hat (details$nsim = 1 is the signal that c-hat is wanted) is evaluated at
        ## 'start' and used to scale the likelihood, as in the first pass of a fit; without this
        ## the call below would return the c-hat in place of the log-likelihood 2026-11-29
        if (identical(details$chatmethod, "analytic") && details$nsim > 0) {
            chat <- loglikefn (
                beta       = start,
                parindx    = parindx,
                link       = link,
                fixed      = fixed,
                designD    = designD,
                designNE   = designNE,
                design     = design,
                design0    = design0,
                detectfn   = detectfn,
                learnedresponse = learnedresponse,
                sessionlevels = sessionlevels,
                CL         = CL,
                data       = data,
                details    = details
            )
            details$chat <- apply(chat, 2, mean)
            details$nsim <- 0
        }
        LL <- - loglikefn (
            beta       = start,
            parindx    = parindx,
            link       = link,
            fixed      = fixed,
            designD    = designD,
            designNE   = designNE,
            design     = design,
            design0    = design0,
            detectfn   = detectfn,
            learnedresponse = learnedresponse,
            sessionlevels = sessionlevels,
            CL         = CL,
            data       = data,
            details    = details
        )
        out <- c(logLik=LL)
        attr(out, "npar") <- length(unlist(parindx)) # includes fixedbeta
        attr(out, "preptime") <- (prep-ptm)[3]
        attr(out, "LLtime") <- (proc.time() - prep)[3]
        return(out)
    }
    ############################################
    
    ############################################
    ## estimate overdispersion by simulation
    ############################################
    
    ## if (nsim > 0) and details$chatonly then exit, returning only chat
    if (details$nsim > 0) {
        TuTm <- function(x) !(is.null(Tu(x)) & is.null(Tm(x)))
        anysightings <- if (MS)
            any (sapply(capthist, TuTm))
        else TuTm(capthist)
        if (anysightings) {
            secr_memo('Simulating sightings to estimate overdispersion...', details$trace)
            ## start is of full length here; reduce it if details$fixedbeta was supplied
            ## (loglikefn expands the free betas using details$fixedbeta)
            beta0 <- start
            if (!is.null(details$fixedbeta) && length(details$fixedbeta) == length(start))
                beta0 <- start[is.na(details$fixedbeta)]
            chat <- loglikefn (
                beta       = beta0,
                parindx    = parindx,
                link       = link,
                fixed      = fixed,
                designD    = designD,
                designNE   = designNE,
                design     = design,
                design0    = design0,
                CL         = CL,
                detectfn   = detectfn,
                learnedresponse = learnedresponse,
                sessionlevels = sessionlevels,
                data = data,
                details = details
            )
            if (details$chatonly)
                return(chat)   ## and no more!
            else {
                details$chat <- apply(chat,2,mean)  ## collapse multisession matrix
                details$nsim <- 0
                ## and proceed to call loglikefn again
            }
        }
    }
  
    ############################################
    ## ad hoc fix for experimental parameters
    ############################################
    if (is.null(details$miscparm))
        nmiscparm <- 0
    else {
        nmiscparm <- length(details$miscparm)
        if (length(start) < max(unlist(parindx)) + nmiscparm )
            start <- c(start, details$miscparm)
    }
    if (allsignalnoise)
        nmiscparm <- 2
    
    NP <- NP + nmiscparm
    stopifnot (length(start) == NP)

    ############################################
    # Fixed beta parameters
    ############################################
    # take care of sigmaxy and relativeD
    details$fixedbeta <- secr_setfixedbeta(details$fixedbeta, parindx, link, CL, nmiscparm)
    if (!is.null(fixedpmix)) {
        ## betas for pmix ~ h2 (h3) are log(p[j]/p[1]), j = 2..nmix; for two classes the logit
        ## of the proportion in the second class
        details$fixedbeta[parindx$pmix[seq_len(length(fixedpmix)-1)]] <- log(fixedpmix[-1] / fixedpmix[1])
    }
    if (!is.null(details$fixedbeta )) {
        if (!(length(details$fixedbeta )== NP))
            stop ("invalid fixed beta - require NP-vector")
        if (sum(is.na(details$fixedbeta ))==0)
            stop ("cannot fix all beta parameters")
        ## drop unwanted betas; remember later to adjust parameter count
        start <- start[is.na(details$fixedbeta )]
        NP <- length(start)
    }
   
    ############################################
    # Variable names (general)
    ############################################
    realnames <- names(model)
    betanames <- unlist(sapply(design$designMatrices, colnames))
    names(betanames) <- NULL
    ## coefficients for D precede all others
    if (D.modelled && !is.null(Dnames)) {
        # NULL condition when no density beta (relativeD with D~1)
        betanames <- c(paste('D', Dnames, sep='.'), betanames)
    }
    ## coefficients for noneuc, sigmaxy, lambda0xy, a0xy, sigmakxy follow all others 
    ## (except model-specific in para below)
    if (any(NE.modelled)) {
        cols <- lapply(designNE, colnames)
        exnames <- paste(rep(names(designNE), sapply(cols, length)), unlist(cols), sep='.')
        betanames <- c(betanames, exnames)
    }
    betanames <- sub('..(Intercept))','',betanames)

    ############################################
    # Variable names (model-specific)
    ############################################
    
    if (detectfn %in% c(12,13)) {
        betanames <- c(betanames, 'muN', 'sdN')
        realnames <- c(realnames, 'muN', 'sdN')
    }
    else if (nmiscparm>0) {
        miscnames <- names(details$miscparm)
        if (is.null(miscnames))
            miscnames <- paste('miscparm', 1:nmiscparm, sep='')
        betanames <- c(betanames, miscnames)
    }
    ## retain betanames only for non-fixed beta (i.e. NA fixedbeta)
    if (!is.null(details$fixedbeta))
        betanames <- betanames[is.na(details$fixedbeta)]
    betaw <- max(max(nchar(betanames)),8)   # for 'trace' formatting
    names(start) <- betanames

    ############################################
    # Save progress
    ############################################
    
    if (!is.null(details$saveprogress) && details$saveprogress > 0) {
        if (is.null(details$progressfilename) || !is.character(details$progressfilename)) {
            stop("saveprogress requires that you name the progress RDS file (details$progressfilename)")
        }
        if (!grepl('rds', tolower(tools::file_ext(details$progressfilename))))
            stop ("progress file should have extension .RDS")
        secr_memo(paste0("Saving progress to ", details$progressfilename, 
                    " after each ", as.integer(details$saveprogress), " evaluation(s)"), TRUE)
        .localstuff$savedinputs <- list(
            capthist     = capthist,
            mask         = mask,
            detectfn     = detectfn,
            CL           = CL,
            timecov      = timecov,
            sessioncov   = sessioncov,
            hcov         = hcov,
            groups       = groups,
            start        = start,
            link         = link,
            fixed        = fixed,
            model        = model,
            details      = details,
            method       = method
            # ,         
            # version      = desc$Version,
            # starttime    = starttime
        )
    }
    ############################################
    # Maximize likelihood
    ############################################
    
    lcmethod <- tolower(method)
    if (lcmethod != 'none') {
        secr_memo('Maximizing likelihood...', details$trace)
        if (details$trace)
            cat('Eval     Loglik', formatC(betanames, format='f', width=betaw), '\n')
    }
    ## arguments always passed to loglikefn
    secrargs <- list(
        parindx    = parindx,
        link       = link,
        fixed      = fixed,
        designD    = designD,
        designNE   = designNE,
        design     = design,
        design0    = design0,
        CL         = CL,
        detectfn   = detectfn,
        learnedresponse = learnedresponse,
        sessionlevels = session(capthist),
        data       = data,
        details    = details,
        betaw      = betaw    # for trace format
    )   
    ############################################
    ## calls for specific maximisation methods
    ## 2013-04-21
    if (NP == 1) {
        lcmethod <- "optimise"
        signs <- c(-1,1) * sign(start)
        args <- list (f         = loglikefn,
                      interval  = start * (1 + details$intwidth2 * signs))
        args <- c(args, secrargs)
        args <- replace (args, names(list(...)), list(...))
        this.fit <- try(do.call (optimise, args))
        if (inherits(this.fit, 'try-error'))
            warning ("univariate search for minimum failed")
        this.fit$par <- this.fit$minimum
        this.fit$value <- this.fit$objective
        if (details$hessian != "none")
            details$hessian <- "fdHess"
    }
    else
        if (lcmethod %in% c('newton-raphson')) {
            args <- list (p         = start,
                          f         = loglikefn,
                          hessian   = tolower(details$hessian)=='auto',
                          stepmax   = 10)
            args <- c(args, secrargs)
            args <- replace (args, names(list(...)), list(...))
            
            this.fit <- do.call (nlm, args)

            this.fit$par <- this.fit$estimate     # copy for uniformity
            this.fit$value <- this.fit$minimum    # copy for uniformity
            if (this.fit$code > 2)
                warning ("possible maximization error: nlm returned code ",
                         this.fit$code, ". See ?nlm")
        }
    #-----------------------------------------------------------------
    else if (method %in% c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B",
                           "SANN", "Brent")) {
        args <- list(par     = start,
                     fn      = loglikefn,
                     hessian = tolower(details$hessian)=='auto',
                     method  = method)
        args <- c(args, secrargs)
        args <- replace (args, names(list(...)), list(...))
        this.fit <- do.call (optim, args)
        if (this.fit$convergence != 0)
            warning ("probable maximization error: optim returned convergence ",
                     this.fit$convergence, ". See ?optim")
    }
    #-----------------------------------------------------------------
    # Hessian-only 2013-02-23
    else if (lcmethod %in% 'none') {
        secr_memo ('Computing Hessian with fdHess in nlme', details$trace)
        loglikfn <- function (beta) {
            do.call(loglikefn, c(list(beta=beta), secrargs))
        }
        grad.Hess <- nlme::fdHess(start, fun = loglikfn, .relStep = 0.001, minAbsPar=0.1)
        this.fit <- list (value = loglikfn(start), par = start,
                          gradient = grad.Hess$gradient,
                          hessian = grad.Hess$Hessian)
        biasLimit <- NA   ## no bias assessment
    }
    else stop ("maximization method", method, "not recognised")
    ############################################################################
    
    this.fit$method <- method         ## remember which method we used...
    covar <- NULL
    N <- NULL
    if (this.fit$value > 1e9) {     ## failed
        # this.fit$beta[] <- NA
        this.fit$par[] <- NA
    }
    else {
        
        ############################################
        ## Variance-covariance matrix
        ############################################
        
        if (tolower(details$hessian)=='fdhess') {
            secr_memo ('Computing Hessian with fdHess in nlme', details$trace)
            loglikfn <- function (beta) {
                do.call(loglikefn, c(list(beta=beta), secrargs))
            }
            grad.Hess <- nlme::fdHess(this.fit$par, fun = loglikfn,
                                      .relStep = 0.001, minAbsPar = 0.1)
            this.fit$hessian <- grad.Hess$Hessian
        }
        if (!is.null(this.fit$hessian)) {
            covar <- try(MASS::ginv(this.fit$hessian))
            if (inherits(covar, "try-error")) {
                warning ("could not invert Hessian to compute ",
                         "variance-covariance matrix")
                covar <- matrix(nrow = NP, ncol = NP)
            }
            else if (any(diag(covar)<0)) {
                warning ("at least one variance calculation failed ")
            }
            dimnames(covar) <- list(betanames, betanames)
        }
    }
    
    ############################################
    ## form output list
    ############################################

    ## if density modelled then smoothsetup already contains D,noneuc
    ## otherwise an empty list; now add detection parameters from
    ## secr.design.MS
    smoothsetup <- c(smoothsetup, design$smoothsetup)
    
    ## 2019-08-21
    ## experimentally do not save environment of model formulae
    
    model <- lapply(model, function(x) {environment(x) <- NULL; x})

    output <- list (call = cl,
                    capthist = capthist,
                    mask = mask,
                    detectfn = detectfn,
                    CL = CL,
                    timecov = timecov,
                    sessioncov = sessioncov,
                    hcov = hcov,
                    groups = groups,
                    dframe = dframe,
                    designD = designD,        # new 2019-10-12
                    designNE = designNE,      # new 2019-10-12
                    design = design,
                    design0 = design0,
                    start = start,
                    link = link,
                    fixed = fixed,
                    parindx = parindx,
                    model = model,
                    details = details,
                    method = method,          # new 2024-11-25
                    vars = vars,
                    betanames = betanames,
                    realnames = realnames,
                    fit = this.fit,
                    beta.vcv = covar,
                    smoothsetup = smoothsetup,
                    learnedresponse = learnedresponse,
                    version = desc$Version,
                    starttime = starttime,
                    proctime = (proc.time() - ptm)[3]
    )

    class(output) <- 'secr'
    
    if (usebuffer & !is.na(biasLimit)) {
        test <- try(bufferBiasCheck(output, buffer, biasLimit), silent = TRUE)
        if (inherits(test, 'try-error'))
            warning("test for mask truncation bias could not be performed")
    }
    
    ## 2026-11-16 analytic c-hat is evaluated once, at the starting values, and held fixed
    ## while the likelihood is maximised. Second pass: refit from the estimates so that
    ## c-hat is evaluated at the maximum (secr.refit sets start to the fitted beta and
    ## recomputes c-hat). The flag .localstuff$chatsecondpass prevents recursion; simulated
    ## c-hat is not updated (Monte Carlo error; expense).
    secr_bysession_stop()     # the second pass (nested secr.fit) starts its own cluster
    if (identical(details$chatmethod, "analytic") &&
        !isTRUE(.localstuff$chatsecondpass) &&
        lcmethod != 'none' &&
        !any(is.na(this.fit$par))) {
        secr_memo('Re-evaluating analytic c-hat at the estimates...', details$trace)
        .localstuff$chatsecondpass <- TRUE
        out2 <- tryCatch(
            secr.refit(output, verify = FALSE, biasLimit = NA, trace = details$trace),
            error = function(e) e,
            finally = .localstuff$chatsecondpass <- FALSE)
        if (inherits(out2, 'error') || any(is.na(out2$fit$par))) {
            warning ("second pass for analytic c-hat failed; ",
                     "c-hat was evaluated at the starting values")
        }
        else {
            out2$call <- output$call
            out2$start <- output$start
            out2$starttime <- output$starttime
            out2$proctime <- (proc.time() - ptm)[3]
            output <- out2
        }
    }

    secr_memo(paste('Completed in ', round(output$proctime,2), ' seconds at ',
               format(Sys.time(), "%H:%M:%S %d %b %Y"),
               sep=''), details$trace)

    output
}
################################################################################
