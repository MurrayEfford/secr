\name{commonChat}
\alias{commonChat}

\title{Models with a Common c-hat}

\description{

Re-evaluates a set of fitted models with one value of c-hat so that their log-likelihoods, and
AIC, are on a common scale.

}

\usage{

commonChat(object, chat = NULL, ref = NULL, verbose = TRUE, ...)

}

\arguments{

  \item{object}{\code{secrlist} of fitted models, or a list of \code{secr} objects}

  \item{chat}{numeric vector of c-hat values to use for all models (optional)}

  \item{ref}{integer index or character name of the model whose c-hat is used when \code{chat}
  is not given (optional)}

  \item{verbose}{logical; if TRUE the c-hat used and the model being evaluated are reported
  to the console}

  \item{\dots}{other arguments passed to \code{\link{secr.refit}} (e.g., \code{ncores})}

}

\details{

For some models the log-likelihood is scaled by an estimate of c-hat (for example, telemetry type
`marking', where each likelihood component has its own c-hat; see \code{\link{details}}).
If each model is scaled by its own c-hat then the scaled log-likelihoods are not comparable, and
AIC differences are not valid (\code{\link{AICcompatible}}).
The effect can be large, because the log-likelihood components that are scaled are large; a change
in c-hat of 1\% may change the log-likelihood by tens of units.
The usual remedy in quasi-likelihood model selection is to take c-hat from the most general model
and apply it to all models.

\code{commonChat} does this. By default c-hat is taken from the model with the most parameters
(the first, if tied); \code{ref} selects another model and \code{chat} supplies a value directly.
Each model is then evaluated at its own estimated coefficients with the common c-hat
(\code{method = "none"}), and variances are recomputed.
The models are not refitted, so the estimates are those that maximised the log-likelihood with the
original c-hat.
With c-hat differing by about 1\% between models the maximum moves little (in a Banff National Park
example refitting from perturbed starting values gave log-likelihoods within 0.00001 of the
re-evaluation, coefficients within 0.0014 and densities within 0.01 per 1000 km^2) but this should
not be assumed when c-hat differs more.
Refit the models with \code{details = list(chat = ...)} to maximise the likelihood at the common
c-hat.

Models that differ in the likelihood components they contain cannot be made compatible by a change
of c-hat.
For telemetry type `marking', a model without a density covariate (\code{D ~ 1}) has no component
for the pattern of unmarked cues across detectors; it is not comparable with \code{D ~ session}.
A warning is given when the models remain incompatible.

}

\value{

An object of class \code{secrlist} containing the re-evaluated models, with the names of
\code{object} and the c-hat used as attribute \code{"chat"}.

}

\seealso{

\code{\link{AICcompatible}}, \code{\link{AIC.secr}}, \code{\link{secr.refit}},
\code{\link{secrlist}}, \code{\link{markingCH}}, \code{\link{markingCHmask}}

}

\examples{

\donttest{
## Two detection functions, each fitted with its own analytic c-hat to built-in
## simulated data 'markingCH'.
## The 'details' are defaults for telemetrytype 'marking' specified here for clarity
details <- list(telemetryint = "GH", chatmethod = "analytic")
fits <- secrlist(
    HHN = secr.fit(markingCH, mask = markingCHmask, detectfn = "HHN", trace = FALSE,
        details = details),
    HEX = secr.fit(markingCH, mask = markingCHmask, detectfn = "HEX", trace = FALSE,
        details = details))

## c-hat differs, so AIC is not valid
sapply(fits, function(x) unlist(x$details$chat))
AICcompatible(fits)

## re-evaluate both models with the c-hat of the first (equal numbers of parameters)
fits2 <- commonChat(fits)
AICcompatible(fits2)
AIC(fits2)
}

}
