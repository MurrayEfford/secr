## package 'secr'
## secrloglik2.R
## likelihood evaluation functions
## 2019-10-12 moved helper fn to separate file
## 2019-12-04 integralprw1 modified to allow for individual covariate
## 2020-04-24 learnedresponse bug with multicatch traps fixed
## 2020-10-11 knownclass bug when not all classes present in session fixed
## 2021-08-07 ncores passed to C++ for parallelFor
## 2026-06-05 internal function secr_allhistsimple renamed to allhistsimple
## 2026-06-07 gethr renamed gethrcpp
## 2026-06-07 simplehistoriescpp returns logprwi rather than prwi
## 2026-06-08 new maskcond maxdistance implementation
## 2026-06-13 safeLL switch
## 2026-07-02 improved telemetry; telemstatus
## 2026-08-20 added Ta option cf Whittington et al. 2025
###############################################################################

# dettype
# 
# single      = -1,
# multi       = 0,
# proximity   = 1,
# count       = 2,
# polygonX    = 3,
# transectX   = 4,
# signal      = 5,
# polygon     = 6,
# transect    = 7,
# capped      = 8,
# unmarked    = 10,
# presence    = 11,
# signalnoise = 12,
# telemetry   = 13,
# index       = 14

#--------------------------------------------------------------------------------

## Unidentified marked cues Tm for telemetry type 'marking': each cue of a collared animal is
## identified with probability pID, so Tm_k ~ Poisson((1 - pID) * sum_i E_i[cue rate at k]),
## where ElamK (animals x detectors) holds the posterior-mean cue rates E_i. The term involves
## only the collared animals (not density) and so also applies to the conditional likelihood.
## Returns the log-likelihood (NA if impossible), scaled by chat2 (details$chat[2]); 0 if pID = 1.
secr_Tmmarking <- function (ElamK, pID, MRdata, knownclass, chat2) {
    ## pID may differ between classes but not between sighting occasions
    qx <- apply(pID[MRdata$markocc < 1, , drop = FALSE], 2,
                function(q) if (diff(range(q)) > 1e-12) NA else q[1])
    if (anyNA(qx))
        stop ("pID must be constant over sighting occasions for telemetrytype 'marking'")
    cls <- if (length(qx) > 1) knownclass - 1 else rep(1, nrow(ElamK))
    qa  <- qx[cls]                        # pID of each marked animal
    if (!any(qa < 1)) return (0)
    Tmk  <- rowSums(MRdata$Tm)[seq_len(ncol(ElamK))]
    muTm <- colSums((1 - qa) * ElamK)
    if (any(muTm <= 0 & Tmk > 0))
        NA
    else
        sum(dpois(Tmk, muTm, log = TRUE)) / chat2
}

#--------------------------------------------------------------------------------

allhistsimple <- function (cc, haztemp, gkhk, pi.density, PIA, ngroup,
                           CH, binomNcode, MRdata, grp, usge, pmixn, pID, maskcond,
                           telemhr = 0, telemstart = 0,
                           grain, ncores, safeLL = FALSE, uselog = FALSE,
                           R = FALSE, debug = FALSE, marking = FALSE, k1 = NULL,
                           Uind = NULL, telemsum = FALSE) {
  ## marking = TRUE (telemetrytype 'marking') adds attribute 'post' to the result:
  ## nc x (k1+1) matrix of posterior-mean cue rates of each marked animal
  ## (simplehistoriesmarkedcpp); k1 is the number of detectors excluding the
  ## notional telemetry detector
  nc <- nrow(CH)
  if (nc<1) return(0)   # log(1)
  k <- nrow(usge)
  m <- nrow(pi.density)
  nmix <- nrow(pmixn)
  sump <- numeric(nc)
  if (debug) browser()
  if (marking && !is.null(R) && R)
      stop ("telemetry 'marking' not available with details$R")
  postlist <- vector('list', nmix)
  logprwi <- matrix(nrow=nc, ncol=nmix)
  for (x in 1:nmix) {
      hx <- if (any(binomNcode==-2)) matrix(haztemp$h[x,,], nrow = m) else -1 ## lookup sum_k (hazard)
      hi <- if (any(binomNcode==-2)) haztemp$hindex else -1                   ## index to hx
      if (!is.null(R) && R) {
          if (!exists('simplehistoriesR')) 
              stop ("R code simplehistoriesR not available; source prwisimple.R")  
          else {
              if (length(telemstart)>1) {
                  nt <- length(telemhr)/cc/m
                  telemhr <- array(telemhr, dim = c(cc,m,nt))
              } 
              temp <- do.call('simplehistoriesR', 
                              list (
                                  x, m, nc, cc,
                                  !is.null(MRdata$Tu), !is.null(MRdata$Tm),
                                  binomNcode, MRdata$markocc, MRdata$firstocc, pID[,x],
                                  CH, grp,
                                  array(gkhk$gk, dim=c(cc,k,m)),
                                  array(gkhk$hk, dim=c(cc,k,m)),
                                  pi.density,
                                  PIA, usge, hx, hi,
                                  maskcond,
                                  telemstart, 
                                  telemhr))
              logprwi[,x] <- log(temp$prwi)  # 2026-06-07
          }
      } 
      else {
          args <- list(
              as.integer(m),
              as.integer(nc),
              as.integer(cc),
              as.integer(grain),
              as.integer(ncores),
              as.logical(safeLL),
              as.logical(uselog),
              as.integer(binomNcode),
              as.integer(MRdata$markocc),
              as.integer(MRdata$firstocc),
              as.double (pID[,x]),
              as.integer(CH),
              as.integer(grp)-1L,
              as.double (gkhk$gk),     ## precomputed probability
              as.double (gkhk$hk),     ## precomputed hazard
              as.matrix (pi.density),
              as.integer(PIA[1,,,,x]),
              as.matrix (usge),
              as.matrix (hx),
              as.matrix (hi),
              as.integer(maskcond$mask_indices),
              as.integer(maskcond$mask_offsets),
              as.integer(maskcond$mask_id),
              as.double (telemhr),
              as.integer (telemstart))
          if (marking) {
              if (is.null(Uind)) Uind <- matrix(1, nrow = nc, ncol = ncol(usge))
              tmp <- do.call(simplehistoriesmarkedcpp,
                             c(args, list(as.matrix(Uind), as.integer(k1), isTRUE(telemsum))))
              logprwi[,x] <- tmp$lnprw
              postlist[[x]] <- tmp$post
          }
          else {
              logprwi[,x] <- do.call(simplehistoriescpp, args)
          }
      }
  }
  out <- secr_logsum(logprwi, pmixn)
  if (marking) {
      if (nmix == 1) {
          post <- postlist[[1]]
      }
      else {
          ## posterior mean cue rates are mixed over latent classes in proportion to
          ## pmixn * prw (class is known for the marked animals, so one weight is 1)
          lw <- logprwi + log(t(pmixn))
          w  <- exp(lw - apply(lw, 1, max))
          w  <- w / rowSums(w)
          post <- Reduce(`+`, lapply(1:nmix, function(x) w[,x] * postlist[[x]]))
      }
      attr(out, 'post') <- post
  }
  out
}

#--------------------------------------------------------------------------------

expectedmu <- function (cc, haztemp, gkhk, pi.density, Nm, PIA, ngroup,
                          CH, binomNcode, MRdata, grp, usge, pmixn, pID, a0) {
    nc <- nrow(CH)
    k <- nrow(usge)
    s <- ncol(usge)
    m <- nrow(pi.density)
    nmix <- nrow(pmixn)
    # include notional detector if any telemetry
    Tumusk <- Tmmusk <- matrix(0, k, s)
    for (x in 1:nmix) {
        hx <- if (any(binomNcode==-2)) matrix(haztemp$h[x,,], nrow = m) else -1 ## lookup sum_k (hazard)
        hi <- if (any(binomNcode==-2)) haztemp$hindex else -1                   ## index to hx
        
        ## 2026-11-22 telemetry 'marking' with no marked animals (nc = 0): PIA has one notional row, so
        ## its stride is 1, and group has no elements; nc is not otherwise used for sightmodel 7
        ncpass <- if (MRdata$sightmodel == 7 && nc == 0) 1L else nc
        grpx <- if (length(grp) == 0) 1L else grp
        temp <- expectedmucpp(
            as.integer(ncpass),
            as.integer(cc),
            as.logical(!is.null(MRdata$Tu)),
            as.logical(!is.null(MRdata$Tm)),
            as.integer(MRdata$sightmodel),
            as.integer(binomNcode),
            as.integer(MRdata$markocc),
            as.integer(MRdata$anytelemetry),
            as.double (pID[,x]),
            as.integer(grpx)-1L,
            as.double (gkhk$gk),     ## precomputed probability 
            as.double (gkhk$hk),     ## precomputed hazard
            as.matrix (pi.density),
            as.matrix (Nm),
            as.integer(PIA[1,,,,x]),
            as.matrix (usge),
            as.matrix (hx),                
            as.matrix (hi),
            as.double (a0))
        Tumusk <- Tumusk + pmixn[x,1] * temp$Tumusk  
        Tmmusk <- Tmmusk + pmixn[x,1] * temp$Tmmusk
    }
    list(Tumusk=Tumusk, Tmmusk=Tmmusk)
}
#--------------------------------------------------------------------------------

allhistsignal <- function (detectfn, grain, ncores, safeLL, binomNcode,
                           CH, signal, grp, gk, realparval, dist2, 
                           pi.density, PIA, ngroup, miscparm, maskcond,
                           pmixn, debug = FALSE) {
  nc <- nrow(CH)
  m <- nrow(pi.density)
  nmix <- nrow(pmixn)
  logprwi <- matrix(nrow=nc, ncol=nmix)
  if (debug) browser()
  for (x in 1:nmix) {
      logprwi[,x] <- signalhistoriescpp(
          as.integer(m),
          as.integer(nc),
          as.integer(detectfn),
          as.integer(grain),
          as.integer(ncores),
          as.logical(safeLL),
          as.integer(binomNcode),
          as.integer(CH),   
          as.matrix(signal),
          as.integer(grp)-1L,
          as.double(gk),
          as.matrix(realparval),
          as.matrix(dist2),
          as.matrix (pi.density),
          as.integer(PIA[1,1:nc,,,x]),   ## pass only PIA for x
          as.double(miscparm),
          as.integer(maskcond$mask_indices),
          as.integer(maskcond$mask_offsets),
          as.integer(maskcond$mask_id)
      )
  }
  secr_logsum(logprwi, pmixn)
}
#--------------------------------------------------------------------------------
allhistpolygon <- function (
        detectfn, realparval, haztemp, hk, H, pi.density, PIA, ngroup,
        CH, xy, binomNcode, grp, usge, mask, pmixn, maskcond,
        grain, ncores, safeLL = FALSE, uselog = FALSE, minprob, debug=FALSE) {
  nc <- nrow(CH)
  m <- nrow(pi.density)
  s <- ncol(usge)
  nmix <- nrow(pmixn)
  logprwi <- matrix(nrow=nc, ncol=nmix)
  if (debug) browser()
  for (x in 1:nmix) {
      hx <- if (any(binomNcode==-2)) matrix(haztemp$h[x,,], nrow = m) else -1 ## lookup sum_k (hazard)
      hi <- if (any(binomNcode==-2)) haztemp$hindex else -1                   ## index to hx
      logprwi[,x] <- secrfunc::polygonhistories2cpp(
        as.integer(nc),
        as.integer(detectfn[1]),
        as.integer(grain),
        as.integer(ncores),
        as.logical(safeLL),
        
        as.logical(uselog),
        as.double(minprob),          
        as.integer(binomNcode),
        as.integer(CH),   
        as.matrix(xy$xy),
        
        as.vector(xy$start),
        as.integer(as.numeric(grp))-1L,
        as.double(hk),
        as.double(H),
        as.matrix(realparval),
        
        matrix(1,nrow=s, ncol=nmix),  ## pID?
        as.matrix(mask),
        as.matrix (pi.density),
        as.integer(PIA[1,,,,x]),
        as.matrix(usge),
        
        as.matrix (hx),                
        as.matrix (hi),      
        as.integer(maskcond$mask_indices),
        as.integer(maskcond$mask_offsets),
        as.integer(maskcond$mask_id),
        
        as.integer (debug)    
      )
  }
  secr_logsum(logprwi, pmixn)
}
#--------------------------------------------------------------------------------

secr_integralprw1 <- function (cc0, haztemp, gkhk, pi.density, PIA0, ngroup,
                          CH0, binomNcode, MRdata, grp, usge, pmixn, pID, grain, 
                          ncores, safeLL = FALSE, uselog = FALSE, debug = FALSE) {
    nc <- dim(PIA0)[2]    ## animals
    nr <- nrow(CH0)       ## unique naive animals (1 or nc)
    m <- nrow(pi.density)
    nmix <- nrow(pmixn)
    if (length(grp)<=1) grp <- rep(1,nc)
    logprwi <- matrix(nrow=nc, ncol=nmix)
    if (debug) browser()
    for (x in 1:nmix) {
        hx <- if (any(binomNcode==-2)) matrix(haztemp$h[x,,], nrow = m) else -1 ## sum_k (hazard)
        hi <- if (any(binomNcode==-2)) haztemp$hindex else -1                   ## index to hx
        # if simplehistoriescpp returns a scalar it replicates automatically to the column length
        logprwi[,x] <- simplehistoriescpp(
            as.integer(m),
            as.integer(nr),
            as.integer(cc0),
            as.integer(grain),
            as.integer(ncores),
            as.logical(safeLL),
            as.logical(uselog),
            as.integer(binomNcode),
            as.integer(MRdata$markocc),
            as.integer(rep(-1,nr)),                 # MRdata$firstocc  # never marked
            as.double (pID[,x]),
            as.integer(CH0),    
            as.integer(grp)-1L,              # group  
            as.double (gkhk$gk),        # precomputed probability 
            as.double (gkhk$hk),        # precomputed hazard
            as.matrix (pi.density),
            as.integer(PIA0[1,1:nr,,,x]),
            as.matrix (usge),
            as.matrix (hx),                
            as.matrix (hi),      
            as.integer(0:(m-1)),       # mask_indices (whole mask)
            as.integer(c(0,m)),        # mask_offsets
            as.integer(rep(0,nr)),     # mask_id
            as.double (0),             # no telemetry
            as.integer(0)              # no telemetry
        )  
    }
    if (nmix==1) {
        return (1-exp(logprwi[,1]))
    }
    else {
        # see secr_logsum
        logprwi <- logprwi + log(t(pmixn))
        vmaxi <- apply(logprwi,1,max)
        logprwi <- sweep(logprwi, MARGIN = 1, STATS = vmaxi, FUN = "-")
        logsum <- numeric(nc)
        for (g in 1:ngroup) {
            ok <- as.integer(grp) == g
            logsum[ok] <- vmaxi + log(apply(exp(logprwi[ok,,drop=FALSE]),1,sum))
        }
        1-exp(logsum)
    }
}
#--------------------------------------------------------------------------------

secr_integralprw1poly <- function (detectfn, realparval0, haztemp, hk, H, 
        pi.density, PIA0, ngroup, CH0, binomNcode, grp, usge, mask, pmixn, 
        grain, ncores, safeLL = FALSE, uselog = FALSE, minprob, debug = FALSE) {
    
  nc <- dim(PIA0)[2]
  nr <- nrow(CH0)       ## unique naive animals (1 or nc)
  m <- nrow(pi.density)
  nmix <- nrow(pmixn)
  if (length(grp)<=1) grp <- rep(1,nr)
  s <- ncol(usge)
  logprwi <- matrix(nrow=nc, ncol=nmix)
  if (debug) browser()
  for (x in 1:nmix) {
      hx <- if (any(binomNcode==-2)) matrix(haztemp$h[x,,], nrow = m) else -1 ## sum_k (hazard)
      hi <- if (any(binomNcode==-2)) haztemp$hindex else -1                   ## index to hx
      # if polygonhistories2cpp returns a scalar it replicates automatically to the column length
      logprwi[,x] <- secrfunc::polygonhistories2cpp(
        as.integer(nr),
        as.integer(detectfn[1]),
        as.integer(grain),
        as.integer(ncores),
        as.logical(safeLL),
        
        as.logical(uselog),
        as.double(minprob),          
        as.integer(binomNcode),
        as.integer(CH0),   
        as.matrix(0L),  # empty for null history
        
        as.vector(0L),  # empty for null history
        as.integer(grp)-1L,
        as.double(hk),
        as.double(H),
        as.matrix(realparval0),
        
        matrix(1,nrow=s, ncol=nmix),  ## pID?
        as.matrix(mask),
        as.matrix (pi.density),
        as.integer(PIA0[1,1:nr,,,x]),
        as.matrix(usge),
        
        as.matrix (hx),                
        as.matrix (hi),
        as.integer(0:(m-1)),       # mask_indices (whole mask)
        as.integer(c(0,m)),        # mask_offsets
        as.integer(rep(0,nr)),     # mask_id
        
        as.integer (debug)   
      )
  }
  if (nmix==1) {
      return (1-exp(logprwi[,1]))
  }
  else {
      # see also secr_logsum()
      logprwi <- logprwi + log(t(pmixn))
      vmaxi <- apply(logprwi,1,max)
      logprwi <- sweep(logprwi, MARGIN = 1, STATS = vmaxi, FUN = "-")
      logsum <- numeric(nc)
      for (g in 1:ngroup) {
          ok <- as.integer(grp) == g
          logsum[ok] <- vmaxi + log(apply(exp(logprwi[ok,,drop=FALSE]),1,sum))
      }
      1-exp(logsum)
  }
}
#--------------------------------------------------------------------------------

#######################################################################################
## Log likelihood for one session (all models of the general likelihood, including telemetry
## and sightings). Called by secr_generalsecrloglikfn, serially or (details$bysession) by
## parallel workers. All inputs are arguments; the session data are in 'data'.
## 2026-11-26 (was nested in secr_generalsecrloglikfn)
#######################################################################################
secr_sessionLL <- function (data, beta, parindx, CL, detectfn, learnedresponse, design, design0,
                            D, D.modelled, NElist, ngroup, realparval, realparval0, details) {
  #---------------------------------------------------

  sessnum <- data$sessnum  # changed from argument 2021-06-22
  nc1 <- max(data$nc,1)
  PIA <- design$PIA[sessnum, 1:nc1, 1:data$s, 1:data$K, ,drop = FALSE]
  PIA0 <- design0$PIA[sessnum, 1:nc1, 1:data$s, 1:data$K, ,drop = FALSE]
  ## unmodelled beta parameters, if needed
  miscparm <- secr_getmiscparm(details$miscparm, detectfn, beta, parindx, details$cutval)
  
  #---------------------------------------------------
  density <- secr_getmaskpar(D.modelled, D, data$m, sessnum, details$unmash, 
                        attr(data$capthist, 'n.mash'))
  if (details$debug>2) browser()

  if (!D.modelled) {
    ## 2025-08-05 ngroup
      # pi.density <- matrix(1/data$m, nrow=data$m, ncol=1)  
      pi.density <- matrix(1/data$m, nrow = data$m, ncol = ngroup)  
      Nm <- matrix(0, data$m, ngroup)
  }
  else {
    Dsum <- apply(density,2,sum)   ## by group
    Nm <- density * secr_getcellsize(data$mask)
  
    ## not for telemetry type marking (sightmodel 7), where marked animals are not part of a known number of animals
    if (data$MRdata$allsighting && data$MRdata$pi.mask[1] != -1 && data$MRdata$sightmodel != 7) {
        pi.density <- matrix(data$MRdata$pi.mask, ncol = 1)  ## by group=column?
        criterion <- Nm < (nrow(data$CH) * pi.density)
        if (any(is.na(criterion)) || any(criterion)) {
            warning("invalid distribution for sighting at Eval ", .localstuff$iter)  # changed from stop() 2019-12-15
        }
    }
    else {
        pi.density <- sweep(density, MARGIN = 2, STATS = Dsum, FUN = '/')
    }
    if (!is.null(details$externalqx)) {
        pi.density <- pi.density * data$externalqx
        pi.density <- pi.density/sum(pi.density)
    }
  }
  #---------------------------------------------------
  ## allow for scaling of detection
  Dtemp <- if (D.modelled) mean(D[,1,sessnum]) else NA
  Xrealparval <- secr_reparameterize (realparval, detectfn, details,
                                 data$mask, data$traps, Dtemp, data$s)   # was s! 2024-01-29
  Xrealparval0 <- secr_reparameterize (realparval0, detectfn, details,
                                  data$mask, data$traps, Dtemp, data$s)
  
  ## check valid parameter values
  if (!all(is.finite(Xrealparval))) {
    cat ('beta vector :', beta, '\n')
    warning ("extreme 'beta' in 'secr_generalsecrloglikfn' ",
             "(try smaller stepmax in nlm Newton-Raphson?)")
    return (1e10)
  }
  ## DOES NOT ALLOW FOR GROUP VARIATION IN DENSITY
  ## more thoughts 2015-05-05
  ## could generalize by
  ## -- making Dtemp a vector of length equal rows in realparval
  ## -- matching either
  ##      first group (as before)
  ##      sum of all groups
  ##      own group [PROBLEM: locating group of each realparval row]
  ## in all cases density is the mean over mask points
  
  ## CHECK use of Dtemp in regionN.R, sim.secr.R
  ## PERHAPS for consistency make a function to construct Dtemp vector
  ## given mask, model, group matching rule (first, sum, own)
  
  #####################################################################
  pmixn <- secr_getpmix (data$knownclass, PIA, Xrealparval)  ## membership prob by animal
  
  pID <- secr_getpID(PIA, Xrealparval, data$MRdata)
  if (!is.null(details$userdist)) {    # changed from is.function() 2024-02-15
      distmat2 <- secr_getuserdist(data$traps, data$mask, details$userdist, sessnum, 
                  NElist, density[,1], miscparm = miscparm, detectfn = detectfn)
  }
  else {
      distmat2 <- data$distmat2
  }
  ## precompute gk, hk for point detectors
  if (all(data$dettype %in% c(0,1,2,5,8,13))) {
      if (!is.null(details$R) && details$R) {
          if (!exists('makegkPointR')) 
              stop ("R code makegkPointR not available; source makegk.R")  
          else {
              gkhk <- do.call('makegkPointR', list(detectfn, Xrealparval, distmat2, miscparm))
          }
      }
      else {
        gkhk <- makegkPointcpp (
          as.integer(detectfn),
          as.integer(details$grain),
          as.integer(details$ncores),
          as.matrix(Xrealparval),
          as.matrix(distmat2),
          as.double(miscparm))
      }
      if (any(data$dettype == 8)) {
          gkhk <- cappedgkhkcpp (
              as.integer(nrow(Xrealparval)), 
              as.integer(nrow(data$traps)),
              as.double(attr(data$mask, "area")), 
              as.double(density[,1]), 
              as.double(gkhk$gk), 
              as.double(gkhk$hk))  
      }
  }
  ## precompute gk, hk for polygon and transect detectors
  else if (all(data$dettype %in% c(3,4,6,7))) {
    dimension <- (data$dettype[1] %in% c(3,6)) + 1   ## 1 = 1D, 2 = 2D
    # 2019-11-25 not safe to use multithreading with 2-D integration 
    # 2019-11-25 therefore using repeated 1-D integration
    convexpolygon <- is.null(details$convexpolygon) || details$convexpolygon
    gkhk <- secrfunc::makegkPolygoncpp (
      as.integer(detectfn), 
      as.integer(dimension), 
      as.logical(convexpolygon), 
      as.integer(details$grain), 
      as.integer(details$ncores),
      as.matrix(Xrealparval), 
      as.integer(data$cumk),
      as.matrix(data$traps), 
      as.matrix(data$mask))
    if (details$debug) {
        cat("sum(hk) ", sum(gkhk$hk), "\n")  
    }
  }
  
  ## telemetry precalculation
  GH <- identical(details$telemetryint, "GH")   # Gauss-Hermite integration over telemetered ACs
  if (any(data$dettype == 13)) {
      telemstart <- data$xy$start
      if (GH) {
          telemhr <- 0   # computed at GH nodes by secr_telemGH
      }
      else {
          maskused <- unique(unlist(data$maskcond$mask_indices))
          # dropped unused argument nc 2026-07-01
          telemhr <- gethrcpp(
              as.integer(detectfn),
              as.double(telemstart),
              as.matrix(data$xy$xy),
              as.matrix(data$mask),
              as.integer(maskused),
              as.matrix(Xrealparval))
      }
  }
  else {
      telemhr <- 0
      telemstart <- 0
  }
  #######################################################################
  ## option to estimate sighting overdispersion by simulation and exit */
  chatanalytic <- identical(details$chatmethod, "analytic") && !is.null(details$nsim) && details$nsim > 0
  ## analytic c-hat (telemetry type marking) is computed below, after the marked animals; 
  ## secr.fit sets details$nsim to 1 as a signal that c-hat is wanted
  if (!chatanalytic && !is.null(details$nsim) && details$nsim > 0) {
      if (CL)
          stop("simulation for overdispersion requires full likelihood (not CL)")
      else if (telemetrytype(data$traps) == "marking" && !isTRUE(details$telemetryproduct))
          stop("simulation for overdispersion is not available for telemetrytype 'marking'; ",
               "use details$chatmethod = 'analytic' or supply details$chat")
      else {
          chat <- getchat (
              nrow(realparval0), nrow(data$CH), data$n.distrib,         ## or nc1?
              data$grp, data$usge, pmixn, pID, secr_getcellsize(data$mask), 
              gkhk, pi.density, Dsum, PIA0, data$binomNcode, 
              data$MRdata, miscparm, details$nsim, details$grain, details$ncores,
              details$debug)
          return (chat)         
      }
  }
  ## analytic c-hat for sighting-only (all pre-marked) models; needs no histories
  if (chatanalytic && telemetrytype(data$traps) != "marking") {
      if (CL) stop("overdispersion requires full likelihood (not CL)")
      if (!(data$MRdata$sightmodel %in% c(5, 6)))
          stop ("analytic c-hat requires sighting-only data (all markocc 0)")
      return (secr_chatsighting (
          hk = gkhk$hk, PIA = PIA0, usge = data$usge, markocc = data$MRdata$markocc,
          binomN = data$binomNcode, Nm = pi.density[,1] * Dsum[1] * secr_getcellsize(data$mask),
          pimask = pi.density[,1], nmark = nrow(data$CH), pmix = as.numeric(pmixn[,1]),
          pID = pID, n.distrib = data$n.distrib, sightmodel = data$MRdata$sightmodel))
  }
  #######################################################################
  if (all(data$dettype %in% c(0,1,2,3,4,6,7,8,13))) {
      ## hazard for exclusive detectors or related
      haztemp <- secr_gethazard (data$m, data$binomNcode, nrow(Xrealparval), gkhk$hk, PIA, data$usge)
  }
  ## model detection histories (prw) conditional on detection (pdot)
  if (data$nc == 0) {
      lnprw <- 0  ## simple if no animals detected
      ## telemetry 'marking' (session with no collared animals): no marked animals, so
      ## 'post' has no rows (one column per non-telemetry detector, plus one) 2026-11-22
      if (telemetrytype(data$traps) == "marking")
          attr(lnprw, "post") <- matrix(0, 0, nrow(data$usge) - data$MRdata$anytelemetry + 1)
  }
  else {
      if (all(data$dettype %in% c(0,1,2,8,13))) {
          ## mask-based arguments, or with GH the same with nodes appended for telemetered animals
          ## telemetry type marking: prior for the activity centres of marked animals is
          ## uniform (collars are not deployed in proportion to density), whatever the density
          ## model, unless the mask has a covariate named "marking" (MRdata$pi.mask); 
          ## D(x) enters through the expected unmarked cues
          pi.marked <- if (telemetrytype(data$traps) == "marking")
              matrix(data$MRdata$pi.mask, nrow = data$m, ncol = ncol(pi.density)) else pi.density
          hh <- list(pi.density = pi.marked, gkhk = gkhk, haztemp = haztemp,
                     maskcond = data$maskcond, telemhr = telemhr)
          if (GH && any(data$dettype == 13)) {
              ghargs <- secr_telemGH (data, PIA, Xrealparval, detectfn, miscparm,
                                      gkhk, pi.marked, details)
              if (!is.null(ghargs)) hh <- ghargs
          }
          lnprw <- allhistsimple (
              nrow(Xrealparval), hh$haztemp, hh$gkhk, hh$pi.density, PIA, ngroup,
              data$CH, data$binomNcode, data$MRdata, data$grp, data$usge, pmixn,
              pID, hh$maskcond,
              hh$telemhr, telemstart,
              details$grain, details$ncores, details$safeLL, details$uselog, details$R,
              debug = details$debug>3,
              marking = telemetrytype(data$traps) == "marking",
              k1 = nrow(data$usge) - data$MRdata$anytelemetry,
              Uind = data$Uind,
              telemsum = isTRUE(hh$telemsum))
      }
      else if (all(data$dettype == 5)) {
          lnprw <- allhistsignal (
              detectfn, details$grain, details$ncores, details$safeLL, 
              data$binomNcode, data$CH, data$signal$signal,
              data$grp, gkhk$gk, Xrealparval, distmat2, pi.density, PIA, ngroup,
              miscparm, data$maskcond, pmixn,
              debug = details$debug>3)
      }
      else if (all(data$dettype %in% c(3,4,6,7))) {
          lnprw <- allhistpolygon (
              detectfn, Xrealparval, haztemp, gkhk$hk, gkhk$H, pi.density, PIA, ngroup, 
              data$CH, data$xy, data$binomNcode, data$grp, data$usge, data$mask,
              pmixn, data$maskcond, details$grain, details$ncores, details$safeLL, 
              details$uselog, details$minprob, debug = details$debug>3)
      }
      else {
          stop ("this detector type, or mixed detector types, not available yet in secr 5.6")
      }
  }    
      ## polygon types
  if (all(data$dettype %in% c(3,4,6,7))) {
      if (learnedresponse) {   ## overwrite gk,hk with model for naive animal
          gkhk <- secrfunc::makegkPolygoncpp (
            as.integer(detectfn), 
            as.integer(details$grain),
            as.integer(details$ncores),
            as.matrix(Xrealparval0),
            as.integer(data$cumk),
            as.matrix(data$traps),
            as.matrix(data$mask))
          if (all(data$dettype %in% c(3,4))) {
              ## hazard for exclusive detectors or related bug fix 2020-04-24
              haztemp <- secr_gethazard (data$m, data$binomNcode, nrow(Xrealparval0), gkhk$hk, PIA0, data$usge)
          }
      }
      pdot <- secr_integralprw1poly (
          detectfn, Xrealparval0, haztemp, gkhk$hk, gkhk$H, 
          pi.density, PIA0, ngroup, data$CH0, data$binomNcode, 
          data$grp, data$usge, data$mask, pmixn, details$grain, 
          details$ncores, details$safeLL, details$uselog, details$minprob, debug = details$debug>3)
      
  }
  ## point types
  else {
      if (learnedresponse) {   ## overwrite gk,hk with model for naive animal
          if (!is.null(details$R) && details$R) {   # inserted 2020-04-24 to use R code here, too
              if (!exists('makegkPointR')) 
                  stop ("R code makegkPointR not available; source makegk.R")  
              else {
                  gkhk <- do.call('makegkPointR', list(detectfn, Xrealparval0, distmat2, miscparm))
              }
          }
          else gkhk <- makegkPointcpp (
              as.integer(detectfn), 
              as.integer(details$grain),
              as.integer(details$ncores),
              as.matrix(Xrealparval0), 
              as.matrix(distmat2), 
              as.double(miscparm))
          ## no capped adjustment as learned response not compatible
          
          if (all(data$dettype %in% c(0,8))) {
              ## hazard for exclusive detectors or related bug fix 2020-04-24
              haztemp <- secr_gethazard (data$m, data$binomNcode, nrow(Xrealparval0), gkhk$hk, PIA0, data$usge)
          }
          
      }
      if (telemetrytype(data$traps) == "marking") {
          ## all animals are marked (collared) and known, so there is no conditioning on
          ## detection; pdot is not used (skipping it saves about a third of the time)
          pdot <- rep(1, max(1, data$nc))
      }
      else {
          pdot <- secr_integralprw1 (
              nrow(Xrealparval0), haztemp, gkhk, pi.density, PIA0,
              ngroup, data$CH0, data$binomNcode, data$MRdata, data$grp,
              data$usge, pmixn, pID, details$grain, details$ncores,
              details$safeLL, details$uselog, debug = details$debug>3)
      }
  }
  
  # 2025-08-05 ngroup now global to this fn
  comp <- matrix(0, nrow = 7, ncol = ngroup)
  for (g in 1:ngroup) {
    ok <- as.integer(data$grp) == g
    oknt <- ok & data$telemstatus>0  ## 2026-07-02 excludes unmodelled detection occasions (independent telemetry)
    #----------------------------------------------------------------------

    comp[1,g] <- if (any(is.na(lnprw[ok])) || any(is.infinite(lnprw[ok]))) NA else sum(lnprw[ok])
    
    #----------------------------------------------------------------------
    ## Adjust for undetected animals unless data includes all-zero histories
    ## (the case for allsighting data when knownmarks = TRUE)
    ## or density relative.
    if (!data$MRdata$sightmodel==5 && !all(data$dettype==13) && !telemetrytype(data$traps)=="marking") {
        comp[2,g] <- if (any(is.na(pdot[oknt])) || any(pdot[oknt]<=0)) NA else -sum(log(pdot[oknt]))
    }
    
    #----------------------------------------------------------------------
    
    ng <- sum(ok)      # number detected in group
    ngnt <- sum(oknt)  # number detected in group, excluding telemetry-only; was 'nonzero'
    N <- sum(Nm[,g])
    if (ng == 0) {
        meanpdot <- pdot
    }
    else {
        meanpdot <- ngnt / sum(1/pdot[oknt])
    }

    .localstuff$Eng[sessnum, g] <- N * meanpdot      

    if (!CL && !data$MRdata$allsighting && !all(data$dettype==13) && !telemetrytype(data$traps) == "marking") {
        
        if (data$n.distrib == 1 && .localstuff$iter == 0 && ngnt>N) {
            warning("distribution = 'binomial' ",
                    "but number detected n (", ngnt, 
                    ") exceeds initial value of N (", round(N,1), ")")
        }
        
        comp[3,g] <- if (is.na(meanpdot) || (meanpdot <= 0)) NA 
        else switch (data$n.distrib+1,
                     dpois(ngnt, N * meanpdot, log = TRUE),
                     secr_lnbinomial (ngnt, N, meanpdot),
                     NA)
    }

    if (!CL && telemetrytype(data$traps) == "marking") {
        # see Sightings below, comp[5,]
    }
    
    #----------------------------------------------------------------------
    # adjustment for mixture probabilities when class known
    ## telemetry 'marking': all marked animals count, including those with no detections
    okm <- if (telemetrytype(data$traps) == "marking") ok else oknt
    known <- sum(data$knownclass[okm]>1)
    if (telemetrytype(data$traps) == "marking" && details$nmix>1 && any(data$knownclass[ok] == 1))
        stop ("telemetrytype 'marking' with mixture classes requires the class (hcov) of every marked animal")
    if (details$nmix>1 && known>0) {
        nb <- details$nmix + 1
        nm <- tabulate(data$knownclass[okm], nbins = nb)
        pmix <- attr(pmixn, 'pmix')
        ## 2022-10-25 bug fix
        firstx <- match ((1:details$nmix)+1, data$knownclass)
        pdpmix <- pdot[firstx] * pmix
        pdpmix <- pdpmix[!is.na(pdpmix)]
        comp[4,1] <- sum(nm[-1] * log(pdpmix / sum(pdpmix)))
    }
 
    #----------------------------------------------------------------------
    # sightings
    sightingocc <- data$MRdata$markocc < 1
    marking <- telemetrytype(data$traps) == "marking"
    product <- marking && isTRUE(details$telemetryproduct)
    ## density coefficients other than the intercept (for CL with relative density the intercept
    ## keeps its place in parindx but is fixed)
    nzD <- max(length(parindx$D) - 1, 0)
    ## telemetry 'marking' with CL: the unmarked sightings Tu inform only density, but the
    ## unidentified marked cues Tm do not involve density, and the shape of Tu across detectors
    ## (relative density) is free of the density level, so these are retained
    if (any(sightingocc) && (!CL || (marking && nzD > 0))) {
        # 2026-07-16 reconciling sighting with telemetry requires a switch 
        # MRdata$anytelemetry to flag supernumerary detector in telemetry CH
        Nm <- density * secr_getcellsize(data$mask)
        if (learnedresponse) {
            stop ("learned response requires that all individuals are identified,",
                  " and cannot be applied to sighting data")
            # 2023-10-09 require gkhk was NOT recalculated for learned response naive animal 
            # and hence still has cc x M x K values in gkhk$hk
        }
        ## telemetry 'marking' with mixture classes: the population (unmarked animals) has the
        ## mixing proportions pmix, whereas pmixn is 0/1 for animals of known class
        pmixE <- pmixn
        if (nrow(pmixn) > 1 && telemetrytype(data$traps) == "marking")
            pmixE[,] <- attr(pmixn, 'pmix')
        tmp <- expectedmu (
            nrow(Xrealparval),
            haztemp,
            gkhk,
            pi.density,
            Nm,
            PIA,
            ngroup,
            data$CH,
            data$binomNcode,
            data$MRdata,
            data$grp,
            data$usge,
            pmixE,
            pID, 
            pdot[1])
        if (details$debug) browser()
        if (telemetrytype(data$traps) == "marking") {
            ## Unmarked cues: total cue rate of the population less the expected
            ## cues of the marked animals, each at its own posterior locations
            ## (given its telemetry and detections). Pooled count, Poisson, scaled
            ## by chat. Replaces the 2026-08-20 'Ta' likelihood, which used the
            ## marked animals' cues twice.
            postE <- attr(lnprw, "post")
            ElamK <- postE[, -ncol(postE), drop = FALSE]    # animals x detectors
            .localstuff$markedpost <- postE      # for secr_shapeSandwich()
            mu <- sum(tmp$Tumusk) - sum(ElamK)
            if (CL) {
                ## conditional likelihood: the pooled count informs only the density level
            }
            else if (product && !is.null(data$MRdata$Ta)) {
                ## hidden option details$telemetryproduct = TRUE (2026-11-04): the former 'Ta'
                ## likelihood, retained only to document the effect of the independence
                ## assumption. Poisson for the count of all sightings in each detector x
                ## occasion (unmarked, unidentified marked and identified marked), expected value
                ## from the whole population with no subtraction of the marked animals, so the
                ## marked animals' identified counts are used twice. Scaled by chat[1].
                Talik <- Tsightinglikcpp (
                    data$MRdata$Ta, data$MRdata$markocc, data$MRdata$anytelemetry,
                    data$binomNcode, data$usge, tmp$Tumusk, details$debug)
                comp[5,1] <- if (Talik$resultcode != 0) NA else Talik$Tlik / details$chat[1]
            }
            else if (!is.finite(mu)) {
                comp[5,1] <- NA
            }
            else {
                ## mu can be negative when D is small relative to the marked animals'
                ## own cue rates (e.g. at starting values); continue smoothly below
                ## a floor (positive, increasing in D) so that the optimiser can recover.
                ## The floor is far below the estimate (mu is about the unmarked count at the MLE).
                Tutotal <- sum(data$MRdata$Tu)
                floor <- 0.01 * max(1, Tutotal)
                if (mu < floor) mu <- floor * exp((mu - floor) / floor)
                comp[5,1] <- dpois(Tutotal, mu, log = TRUE) / details$chat[1]
            }

            ## The pooled count above informs the density level only.
            ## The shape of the unmarked cues across detectors, given their total, is
            ## multinomial with probabilities proportional to the population cue rates by
            ## detector (no subtraction of marked animals; the density level cancels).
            ## It is scaled by details$chat[3] (Pearson dispersion across detectors),
            ## which for 'marking' replaces the unused Tn slot.
            ## 2026-12-01 included in every full likelihood, also when density has no
            ## coefficients other than the intercept (D ~ 1), so that D ~ 1 and D ~ session
            ## (or any density model) have the same likelihood components and are comparable.
            ## (With CL this point is reached only when density has coefficients.)
            if (!CL || nzD > 0) {
                Tuk   <- rowSums(data$MRdata$Tu)[seq_len(ncol(ElamK))]
                mupop <- rowSums(tmp$Tumusk)[seq_len(ncol(ElamK))]
                if (any(!is.finite(mupop)) || any(mupop <= 0 & Tuk > 0)) {
                    comp[7,1] <- NA
                }
                else {
                    pos <- Tuk > 0
                    comp[7,1] <- sum(Tuk[pos] * (log(mupop[pos]) - log(sum(mupop)))) / details$chat[3]
                }
            }

            ## Unidentified marked cues Tm (marked animals' identified counts, in lnprw, carry pID)
            if (!is.null(data$MRdata$Tm) && !product)
                comp[6,1] <- secr_Tmmarking (ElamK, pID, data$MRdata, data$knownclass, details$chat[2])

            ## c-hat wanted (details$chatmethod = "analytic"): return it instead of the likelihood
            if (chatanalytic) {
                ## hidden option telemetryproduct: the pooled total includes the marked animals,
                ## so nothing is subtracted (mu = J1) and there is no marked-animal variance term
                ## (Vs = 0); c-hat is then Var(T) / E(T) for the whole population
                EL2 <- postE[, ncol(postE)]
                if (product) {
                    ElamK[] <- 0
                    EL2[] <- 0
                }
                chat <- secr_chatmarking (
                    hk = gkhk$hk, PIA = PIA, usge = data$usge, markocc = data$MRdata$markocc,
                    density = density[,1], cellsize = secr_getcellsize(data$mask),
                    pmixpop = pmixE[,1], ElamK = ElamK, EL2 = EL2,
                    Tu = data$MRdata$Tu, Tumusk = tmp$Tumusk, nz = nzD,
                    n.distrib = data$n.distrib)
                ## CL: the total count is not used (and density is relative); only the shape element applies
                if (CL) chat[1] <- 1
                return (chat)
            }
        }
        else {
            if (!is.null(data$MRdata$Tu) && !is.null(tmp$Tumusk)) {
                Tulik <- Tsightinglikcpp (
                    data$MRdata$Tu, 
                    data$MRdata$markocc, 
                    data$MRdata$anytelemetry,
                    data$binomNcode,
                    data$usge, 
                    tmp$Tumusk, 
                    details$debug)
                if (Tulik$resultcode != 0) 
                    comp[5,1] <- NA
                else
                    comp[5,1] <- Tulik$Tlik/details$chat[1] 
            }
            if (!is.null(data$MRdata$Tm) && !is.null(tmp$Tmmusk)) {
                Tmlik <- Tsightinglikcpp (
                    data$MRdata$Tm, 
                    data$MRdata$markocc, 
                    data$MRdata$anytelemetry,
                    data$binomNcode,
                    data$usge, 
                    tmp$Tmmusk, 
                    details$debug)
                if (Tmlik$resultcode != 0)
                    comp[6,1] <- NA
                else
                    comp[6,1] <- Tmlik$Tlik/details$chat[2]
            }
        }
    }
    else if (any(sightingocc) && CL && marking) {
        ## conditional likelihood without density coefficients: Tu is ignored, but the unidentified
        ## marked cues involve only the collared animals, and are needed to separate lambda0 from pID
        if (!is.null(data$MRdata$Tm)) {
            postE <- attr(lnprw, "post")
            comp[6,1] <- secr_Tmmarking (postE[, -ncol(postE), drop = FALSE], pID, data$MRdata,
                                         data$knownclass, details$chat[2])
        }
        if (chatanalytic) return (c(1, 1, 1))      # nothing to scale
    }
    #----------------------------------------------------------------------

  }   ## end loop over groups
  if (details$debug>=1) {
      ## display likelihood components summed over groups, and logmultinomial constant
      comp <- apply(comp,1,sum)
      cat(comp[1], comp[2], comp[3], comp[4], comp[5], comp[6], comp[7], data$logmult, '\n')
  }
  sum(comp) + data$logmult

} ## end secr_sessionLL

#######################################################################################
secr_generalsecrloglikfn <- function (
  beta, 
  parindx, 
  link, 
  fixed, 
  designD, 
  designNE, 
  design, 
  design0, 
  CL, 
  detectfn,
  learnedresponse,
  sessionlevels,
  data,
  details,
  dig = 3, betaw = 10, neglik = TRUE)
  
  # Return the negative log likelihood for spatial capture-recapture model
  
  # Transformed parameter values (density, g0, sigma, z etc.) are passed in the vector 'beta'
  # 'detectfn' is integer code for detection function
  #    0 = halfnormal, 1 = hazard, 2 = exponential etc.
  # 'CL' is logical for conditional (CL=T) vs full (CL=F) likelihood
  # details$trace=T sends a one-line report to the screen
  
{
  #--------------------------------------------------------------------------------
  
  ######################################################################################
  ## Main line of secr_generalsecrloglikfn
  ######################################################################################
  if (details$debug>4) browser()
  nsession <- length(sessionlevels)
  #--------------------------------------------------------------------
  # Fixed beta
  pbeta <- beta   # save varying beta, for trace etc.
  beta <- secr_fullbeta(beta, details$fixedbeta)
  #--------------------------------------------------------------------
  # Detection parameters
  detparindx <- parindx[!(names(parindx) %in% .localstuff$spatialparameters)]
  detlink <- link[!(names(link) %in% .localstuff$spatialparameters)]
  realparval  <- secr_makerealparameters (design, beta, detparindx, detlink, fixed)
  realparval0 <- secr_makerealparameters (design0, beta, detparindx, detlink, fixed)
  #--------------------------------------------------------------------
  sessmask <- lapply(data, '[[', 'mask')
  grouplevels <- unique(unlist(lapply(data, function(x) levels(x$grp))))
  ngroup <- length(grouplevels)
  #---------------------------------

  # Density
  D.modelled <- (!CL || details$relativeD) && is.null(fixed$D)
  if (D.modelled) {
      D <- secr_getD (designD, beta, sessmask, parindx, link, fixed,
               grouplevels, sessionlevels, parameter = 'D')
  }
  #--------------------------------------------------------------------

  # Non-Euclidean distance parameters
  # NElist is a list of 3-D arrays (mask,group,session), one for each NE parameter
  NElist <- mapply(secr_getD, designNE, parameter = names(designNE),
               MoreArgs = list(beta, sessmask, parindx, link, fixed,
                         grouplevels, sessionlevels), SIMPLIFY = FALSE)
  #--------------------------------------------------------------------
  # Inputs to secr_sessionLL other than the session data
  if (!D.modelled) D <- NULL
  sessargs <- list(beta = beta, parindx = parindx, CL = CL, detectfn = detectfn,
                   learnedresponse = learnedresponse, design = design, design0 = design0,
                   D = D, D.modelled = D.modelled, NElist = NElist, ngroup = ngroup,
                   realparval = realparval, realparval0 = realparval0, details = details)
  sessionLL <- function (d) do.call(secr_sessionLL, c(list(d), sessargs))
  #--------------------------------------------------------------------
  # Two types of call
  # (i) overdispersion of sightings simulations only
  if (details$nsim > 0) {   
    .localstuff$Eng <- matrix(0, nrow = nsession, ncol = ngroup)   # updated by sessionLL (analytic c-hat)
    chat <- mapply (sessionLL, data, SIMPLIFY = FALSE)
    chatmat <- matrix(unlist(chat), ncol = 3, byrow = TRUE)
    ## for telemetry type 'marking' the third element is the dispersion of the spread across detectors
    marking3 <- any(sapply(data, function(d) telemetrytype(d$traps) == "marking"))
    dimnames(chatmat) <- list(session = 1:nsession, chat = c('Tu', 'Tm', if (marking3) 'shape' else 'Tn'))
    return(chatmat)
  }
  #--------------------------------------------------------------------
  # (ii) typical likelihood evaluation
  else {
      if (!is.null(details$saveprogress) && details$saveprogress>0 &&
          .localstuff$iter == 0) {
          secr_saveprogress(pbeta, NA, details$progressfilename)
      }
      .localstuff$Eng <- matrix(0, nrow = nsession, ncol = ngroup)
      ## sessionLL updates .localstuff$Eng for each session and group
      if (!is.null(.localstuff$bs) && nsession > 1) {
          ## sessions evaluated by parallel workers started in secr.fit (bysession.R)
          loglik <- secr_bysession_LL ("secr_sessionLL", data, sessargs, ngroup)
      }
      else {
          loglik <- sum(sapply (data, sessionLL))
      }
      #---------------------------------------------------------
      ## 2025-08-05, 2025-08-28
      ## relative density across sessions
      if (details$relativeD && nsession>1) {
          # assume no groups for now, only sessions
          # add multinomial probability of session counts
          # first column of Eng has (relative) expected count for group 1
          loglik <- loglik + secr_multinomLL(sapply(data,'[[','nc'), 
                                             .localstuff$Eng[,1])
      }
      #---------------------------------------------------------
      .localstuff$iter <- .localstuff$iter + 1  
      if (details$trace) {
          cat(format(.localstuff$iter, width=4),
              formatC(round(loglik,dig), format='f', digits=dig, width=10),
              formatC(pbeta, format='f', digits=dig+1, width=betaw),
              '\n')
          flush.console()
      }
      if (!is.null(details$saveprogress) && details$saveprogress>0 &&
          .localstuff$iter %% details$saveprogress == 0) {
          secr_saveprogress(pbeta, loglik, details$progressfilename)
      }
      loglik <- ifelse(is.finite(loglik), loglik, -1e10)
      ifelse (neglik, -loglik, loglik)
  }
}  ## end of secr_generalsecrloglikfn
############################################################################################

