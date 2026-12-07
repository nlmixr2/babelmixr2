#' @export
nmObjGetControl.nonmem2rx <- function(x, ...) {
  .env <- x[[1]]
  if (exists("control", .env)) {
    .control <- get("control", .env)
    if (inherits(.control, "foceiControl")) return(.control)
  }
  if (exists("foceiControl0", .env)) {
    .control <- get("foceiControl0", .env)
    if (inherits(.control, "foceiControl")) return(.control)
  }
  stop("cannot find nonmem2rx related control object", call. = FALSE)
}

#' Does the installed nlmixr2est keep the `$PK` record time?
#'
#' With `rxControl(nonmem = TRUE)` (nlmixr2/rxode2#1429), statements that
#' do not depend on a state (NONMEM's `$PK`) read `time` as the time of
#' the data record that ends the interval being integrated, the way
#' NONMEM evaluates `$PK` at its records.  nlmixr2est only keeps that
#' time through its symengine models and table solves when it loads
#' them with `rxode2::rxS(pkTime = TRUE)` (nlmixr2/nlmixr2est#1167);
#' without it the objective would use the record time while IPRED and
#' CWRES use the continuous time.  nlmixr2est has no version with it
#' yet, so this checks for its `.rxSHasPkTime()`, which is `TRUE` only
#' when rxode2 supports `rxS(pkTime = TRUE)` too.
#'
#' @return logical
#' @noRd
#' @author Matthew L. Fidler
.nonmem2rxHasNonmemSolve <- function() {
  if (!any(names(formals(rxode2::rxSolve)) == "nonmem")) {
    return(FALSE)
  }
  .est <- asNamespace("nlmixr2est")
  .hasPkTime <- get0(".rxSHasPkTime", .est, mode = "function", inherits = FALSE)
  !is.null(.hasPkTime) && isTRUE(.hasPkTime())
}

#' Should a nonmem2rx import be solved with `rxControl(nonmem = TRUE)`?
#'
#' rxode2 treats a `delay()` assigned outside of `d/dt()` as a statement
#' that does not depend on a state, so models with `delay()` (nonmem2rx's
#' delay differential equation translations) keep the continuous time,
#' as does a model whose code cannot be checked.  This mirrors how
#' nonmem2rx validates the import.
#'
#' @param model rxode2 ui of the imported model
#' @return logical
#' @noRd
#' @author Matthew L. Fidler
.nonmem2rxUseNonmemSolve <- function(model) {
  if (!.nonmem2rxHasNonmemSolve()) {
    return(FALSE)
  }
  .code <- try(rxode2::rxNorm(model), silent = TRUE)
  if (inherits(.code, "try-error")) {
    return(FALSE)
  }
  !any(grepl("\\bdelay\\(", .code))
}

.nonmem2rxToFoceiControl <- function(env, model, assign = FALSE) {
  .args <- list(
    covsInterpolation = "nocb",
    atol = model$atol,
    rtol = model$rtol,
    ssRtol = model$ssRtol,
    ssAtol = model$ssAtol,
    method = "lsoda",
    safeZero = FALSE
  )
  if (.nonmem2rxUseNonmemSolve(model)) {
    # $PK statements read the record time and covariates between ADDL
    # doses are not carried from the dose, like NONMEM (#252)
    .args <- c(.args, list(nonmem = TRUE, addlKeepsCov = FALSE))
  }
  .rxControl <- do.call(rxode2::rxControl, .args)
  .foceiControl <- nlmixr2est::foceiControl(
    rxControl = .rxControl,
    maxOuterIterations = 0L,
    maxInnerIterations = 0L,
    etaMat = env$etaMat,
    covMethod = 0L,
    interaction = 1L
  )
  if (assign) {
    env$control <- .foceiControl
  }
  .foceiControl
}

#' Put an imported eta table on nlmixr2's subject codes
#'
#' NONMEM/Monolix write the etas under the data's own IDs, while an nlmixr2
#' fit keys `etaObf` by the subject code (the position in `idLvl`); with
#' IDs that skip a number (ie 1-10, 12-33) the tables would otherwise look
#' up the wrong subject or none at all.
#'
#' @param etaObf data frame with the data's ID, the etas and OBJI (or `NULL`)
#' @param idLvl subject ID levels from `.foceiPreProcessData()`
#' @return `etaObf` with ID as subject codes, in subject order; unchanged
#'   when it is `NULL` or has IDs that are not in `idLvl`
#' @author Matthew L. Fidler
#' @noRd
.importEtaObfIds <- function(etaObf, idLvl) {
  if (is.null(etaObf) || is.null(idLvl)) {
    return(etaObf)
  }
  .id <- match(as.character(etaObf$ID), as.character(idLvl))
  if (anyNA(.id)) {
    return(etaObf)
  }
  etaObf$ID <- .id
  etaObf <- etaObf[order(.id), , drop = FALSE]
  row.names(etaObf) <- NULL
  etaObf
}

#' Get the eta matrix of an imported NONMEM/Monolix fit
#'
#' @param ui rxode2 ui of the imported model
#' @param etaObf data frame with ID, the etas and OBJI
#' @param nsub number of subjects in the processed data (`dataSav`)
#' @return matrix of the etas in the order of the model's etas; zero
#'   etas when they are not exactly the eta columns of `etaObf`, have
#'   missing values, or `etaObf` does not have one row per subject (for
#'   example when subjects without observations were dropped); `NULL`
#'   when the model has no etas
#' @author Matthew L. Fidler
#' @noRd
.importEtaMat <- function(ui, etaObf, nsub) {
  .iniDf <- ui$iniDf
  .iniDf <- .iniDf[is.na(.iniDf$ntheta) & .iniDf$neta1 == .iniDf$neta2, ]
  .etaNames <- .iniDf$name[order(.iniDf$neta1)]
  if (length(.etaNames) == 0L) {
    return(NULL)
  }
  # zero etas are what nlmixr2est uses without an etaMat, but an explicit
  # matrix keeps it from using the etas of the last nlmixr2() fit
  .zero <- matrix(0, nsub, length(.etaNames))
  if (
    nrow(etaObf) != nsub ||
      !setequal(.etaNames, setdiff(names(etaObf), c("ID", "OBJI")))
  ) {
    return(.zero)
  }
  .ret <- as.matrix(etaObf[, .etaNames, drop = FALSE])
  if (anyNA(.ret)) {
    return(.zero)
  }
  dimnames(.ret) <- NULL
  storage.mode(.ret) <- "double"
  .ret
}

#' Stop when a nonmem2rx model still has NONMEM residual variables
#'
#' When nonmem2rx cannot translate the residual error, the NONMEM
#' `EPS(#)`/`ERR(#)` variables remain in the model as `eps#`/`err#`,
#' which would otherwise be treated as missing data covariates.
#'
#' @param x decompressed nonmem2rx ui
#' @return nothing, called for its side effect
#' @noRd
#' @author Matthew L. Fidler
.nonmem2rxAssertNoEps <- function(x) {
  .covs <- x$allCovs
  # A data column with the exact name supplies the value, so the model
  # can still be solved (nonmem2rx keeps data case, ie EPS1 != eps1)
  .covs <- setdiff(.covs, names(x$nonmemData))
  .eps <- .covs[grepl("^(eps|err)[0-9]+$", .covs)]
  if (length(.eps) == 0L) {
    return(invisible())
  }
  stop(
    "the model still contains untranslated NONMEM residual variable(s): ",
    paste(paste0("'", .eps, "'"), collapse = ", "),
    "\nthe residual error needs to be expressed in nlmixr2 format",
    " (ie `ipred ~ prop(prop.sd)`)",
    " and these variables removed;",
    " adjust manually and then use `as.nonmem2rx(new, old)` to update",
    " and re-verify the manual model translation",
    call. = FALSE
  )
}

#' @export
as.nlmixr2.nonmem2rx <- function(
  x,
  ...,
  table = nlmixr2est::tableControl(),
  rxControl = rxode2::rxControl(),
  ci = 0.95
) {
  #need x$nonmemData
  # need x to have at least one endpoint
  # The environment needs:
  env <- new.env(parent = emptyenv())
  x <- rxode2::rxUiDecompress(x)
  .nonmem2rxAssertNoEps(x)
  if (is.null(x$predDf)) {
    stop(
      "The input model does not have a endpoint specified in nlmixr2 format.",
      " Please adjust manually and then use `as.nonmem2rx(new, old)` to update",
      " and adjust and re-verify the manual model translation",
      call. = FALSE
    )
  }
  nlmixr2est::nlmixrWithTiming(
    "as.nlmixr2",
    {
      .ui <- new.env(parent = emptyenv())
      .oldUi <- x
      for (n in ls(envir = .oldUi, all.names = TRUE)) {
        assign(n, get(n, envir = .oldUi), envir = .ui)
      }
      class(.ui) <- class(.oldUi)
      # - $table for table options -- already present
      env$table <- table
      env$origData <- x$nonmemData
      nlmixr2est::.foceiPreProcessData(env$origData, env, .ui, rxControl)
      # - $origData -- Original Data -- already present
      # - $dataSav -- Processed data from .foceiPreProcessData --already present
      # - $idLvl -- Level information for ID factor added -- already present
      env$ui <- .ui
      # - $ui for ui fullTheta Full theta information
      env$fullTheta <- .ui$nonmemFullTheta
      # - $etaObf data frame with ID, etas and OBJI
      env$etaObf <- .importEtaObfIds(.ui$nonmemEtaObf, env$idLvl)
      if (is.null(env$etaObf)) {
        .df <- data.frame(ID = unique(env$dataSav$ID))
        for (.n in .getEtaNames(.ui)) {
          .df[[.n]] <- 0
        }
        .df[["OBJI"]] <- NA_real_
        env$etaObf <- .df
        warning("since NONMEM did not output between subject variability, assuming all ETA(#) are zero", call. = FALSE)
      }
      # - $cov For covariance
      .cov <- .ui$nonmemCovariance
      if (!is.null(.cov)) {
        env$cov <- .cov
        # - $covMethod for the method of calculating the covariance
        env$covMethod <- "nonmem2rx"
      }
      env$nobs <- x$dfObs
      env$nobs2 <- x$dfObs
      # - $objective objective function value: nlmixr2est takes it as the
      # -2 log-likelihood with the normal constant and reports the OBJF as
      # objective - nobs log(2 pi), so NONMEM's constant-free objective
      # gets the constant here, as the est="nonmem" path does (#267)
      env$objective <- .ui$nonmemObjf + env$nobs * log(2 * pi)
      # - $extra Extra print information
      env$extra <- paste0(" reading NONMEM ver ", env$ui$nonmemOutputVersion)
      # - $method Estimation method (for printing)
      env$method <- "nonmem2rx"
      # - $omega Omega matrix
      env$omega <- .ui$nonmemOutputOmega
      # - $theta Is a theta data frame
      env$theta <- .ui$nonmemThetaDf
      # - $model a list of model information for table generation.  Needs a `predOnly` model
      env$model <- .ui$ebe
      # - $message Message for display
      env$message <- ""
      # - $est estimation method
      env$est <- "nonmem2rx"
      # - $ofvType (optional) tells the type of ofv is currently being used
      #env$ofvType
      env$ofvType <- .ui$nonmemObjfType
      # Add parameter history
      # a posthoc run (MAXEVALS=0) has no parameter history
      .parHist <- .ui$nonmemParHistory
      if (!is.null(.parHist)) {
        env$parHistData <- .parHist
      }
      # Run before converting to nonmemControl
      .objf <- .ui$nonmemObjf
      # Start from the imported etas; otherwise nlmixr2est may start from
      # the etas of the last nlmixr2() fit (like the one run for the FOCEi
      # objective of an earlier import with tableControl(cwres=TRUE))
      env$etaMat <- .importEtaMat(.ui, env$etaObf, length(unique(env$dataSav$ID)))
      # When running the focei problem to create the nlmixr object, you also need a
      #  foceiControl object
      .nonmem2rxToFoceiControl(env, x, TRUE)
      .ofvType <- env$ofvType
      .ret <- nlmixr2est::nlmixr2CreateOutputFromUi(
        env$ui,
        data = env$origData,
        control = env$control,
        table = env$table,
        env = env,
        est = "nonmem2rx"
      )
      if (inherits(.ret, "nlmixr2FitData")) {
        # nlmixr2CreateOutputFromUi() may add its own objective (like FOCEi
        # with tableControl(cwres=TRUE)) and make it the one in use; keep
        # the imported NONMEM objective in use, like the fit itself (#94)
        if (any(row.names(.ret$objDf) == .ofvType)) {
          nlmixr2est::setOfv(.ret, .ofvType)
        }
        assign("nonmemControl", list(ci = ci), .ret$env)
        .msg <- .nonmemMergePredsAndCalcRelativeErr(.ret)
        rm("nonmemControl", envir = .ret$env)
        .prderrPath <- file.path(x$nonmemExportPath, "PRDERR")
        .msg$message <- c(.ui$nonmemTransMessage, .ui$nonmemTermMessage, .msg$message)
        if (file.exists(.prderrPath)) {
          .prderr <- paste(readLines(.prderrPath), collapse = "\n")
          .msg$message <- c(.msg$message, "there are solving errors during optimization (see '$prderr')")
          assign("prderr", .prderr, envir = .ret$env)
        }
        .msg$message <- c(.msg$message, paste0("nonmem2rx model file: '", x$file, "'"))
        assign("message", paste(.msg$message, collapse = "\n    "), envir = .ret$env)
      }
      .time <- get("time", .ret$env)
      .time <- .time[, !(names(.time) %in% c("optimize", "covariance"))]
      assign("time", cbind(.time, data.frame(NONMEM = .ui$nonmemRunTime)), .ret$env)
      .ret
    },
    env = env
  )
}
