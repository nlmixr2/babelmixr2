# Package-level mutable environment for nlmer fit state (subject data, surrogate model)
.nlmerGlobal <- new.env(parent = emptyenv())

# This will be saved when compiled
rxode2.api <- names(rxode2::.rxode2ptrs())

.iniRxode2Ptr <- function() {
  .ptr <- rxode2::.rxode2ptrs()
  .nptr <- names(.ptr)
  if (length(rxode2.api) > length(.nptr)) {
    stop("babelmixr2 requires a newer version of rxode2 api, cannot run nlmixr2est\ntry `install.packages(\"rxode2\")` to get a newer version of rxode2", call.=FALSE)
  } else {
    .nptr <- .nptr[seq_along(rxode2.api)]
    if (!identical(rxode2.api, .nptr)) {
      .bad <- TRUE
      stop("babelmixr2 needs a different version of rxode2 api, cannot run nlmixr2est\ntry `install.packages(\"rxode2\")` to get a newer version of rxode2, or update both packages", call.=FALSE)
    }
  }
  .Call(`_babelmixr2_iniRxodePtrs`, .ptr,
        PACKAGE = "babelmixr2")
  # the entry points newer than the oldest rxode2 babelmixr2 supports, when
  # this rxode2 has them (src/rxode2Optional.h)
  .Call(`_babelmixr2_iniRxode2Optional`, .ptr, PACKAGE = "babelmixr2")
}

# Which rxode2 entry points newer than the oldest supported rxode2 the
# installed rxode2 provides (src/rxode2Optional.h): a named logical vector
.rxode2Optional <- function() {
  .Call(`_babelmixr2_rxode2Optional`, PACKAGE = "babelmixr2")
}

# The installed rxode2's version, which test-dependency-workarounds.R compares
# with the version each work-around waits for
.rxode2Version <- function() {
  utils::packageVersion("rxode2")
}




.onLoad <- function(libname, pkgname) {

  if (requireNamespace("coda", quietly = TRUE)) {
    rxode2::.s3register("coda::as.mcmc", "nlmixr2.fmeMcmc")
  }

  rxode2::.s3register("nlmixr2est::nlmixr2Est", "fmeMcmc")
  rxode2::.s3register("nlmixr2est::getValidNlmixrCtl", "fmeMcmc")
  rxode2::.s3register("nlmixr2est::nmObjGetControl", "fmeMcmc")
  rxode2::.s3register("nlmixr2est::nmObjHandleControlObject", "fmeMcmcControl")

  rxode2::.s3register("nlmixr2est::nlmixr2Est", "pseudoOptim")
  rxode2::.s3register("nlmixr2est::getValidNlmixrCtl", "pseudoOptim")
  rxode2::.s3register("nlmixr2est::nmObjGetControl", "pseudoOptim")
  rxode2::.s3register("nlmixr2est::nmObjHandleControlObject", "pseudoOptimControl")

  rxode2::.s3register("nlmixr2est::nlmixr2Est", "monolix")
  rxode2::.s3register("nlmixr2est::getValidNlmixrCtl", "monolix")
  rxode2::.s3register("nlmixr2est::nmObjGetFoceiControl", "monolix")
  rxode2::.s3register("nlmixr2est::nmObjHandleControlObject", "monolixControl")
  rxode2::.s3register("nlmixr2est::nlmixr2", "pkncaEst")
  rxode2::.s3register("rxode2::rxUiDeparse", "monolixControl")
  rxode2::.s3register("rxode2::rxUiDeparse", "nonmemControl")
  rxode2::.s3register("rxode2::rxUiDeparse", "pkncaControl")
  rxode2::.s3register("rxode2::rxUiDeparse", "popedControl")

  rxode2::.s3register("nlmixr2est::nlmixr2Est", "saemix")
  rxode2::.s3register("nlmixr2est::getValidNlmixrCtl", "saemix")
  rxode2::.s3register("nlmixr2est::nmObjGetControl", "saemix")
  rxode2::.s3register("nlmixr2est::nmObjHandleControlObject", "saemixControl")
  rxode2::.s3register("rxode2::rxUiDeparse", "saemixControl")

  rxode2::.s3register("nlmixr2est::nlmixr2Est", "nlmer")
  rxode2::.s3register("nlmixr2est::getValidNlmixrCtl", "nlmer")
  rxode2::.s3register("nlmixr2est::nmObjGetControl", "nlmer")
  rxode2::.s3register("nlmixr2est::nmObjHandleControlObject", "nlmerControl")
  rxode2::.s3register("rxode2::rxUiDeparse", "nlmerControl")
  rxode2::.s3register("nlmixr2est::nmObjGetFoceiControl", "nlmer")
  rxode2::.s3register("base::$", "merMod")
  .iniRxode2Ptr()
  .poped$loadInfo <- popedGetLoadedInfo()
}
