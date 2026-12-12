rex::register_shortcuts("babelmixr2")

.rxNMcnt <- c(
  # "band"
  # "bsmm"
  # "categorical"
  # "categories"

  # "amtDose"
  # "inftDose"
  #tlast="tDose",
  time = "TIME",
  M_E = "2.718281828459045090796",
  M_LOG2E = "1.442695040888963387005",
  M_LOG10E = "0.4342944819032518166679",
  M_LN2 = "0.6931471805599452862268",
  M_LN10 = "2.302585092994045901094",
  M_PI = "3.141592653589793115998",
  M_PI_2 = "1.570796326794896557999",
  M_PI_4 = "0.7853981633974482789995",
  M_1_PI = "0.3183098861837906912164",
  M_2_PI = "0.6366197723675813824329",
  M_2_SQRTPI = "1.128379167095512558561",
  M_SQRT2 = "1.414213562373095145475",
  M_SQRT1_2 = "0.707106781186547461715",
  M_SQRT_3 = "1.732050807568877193177",
  M_SQRT_32 = "5.656854249492380581898",
  M_LOG10_2 = "0.3010299956639811980175",
  M_2PI = "6.283185307179586231996",
  M_SQRT_PI = "1.772453850905515881919",
  M_1_SQRT_2PI = "0.3989422804014327028632",
  M_SQRT_2dPI = "0.7978845608028654057264",
  M_LN_SQRT_PI = "0.5723649429246999709164",
  M_LN_SQRT_2PI = "0.918938533204672669541",
  M_LN_SQRT_PId2 = "0.2257913526447273278031",
  pi = "3.141592653589793115998"
)

.rxNMbad <- c("NA", "NaN", "Inf", "newind", "NEWIND")

.rxNMbadF <- c("digamma", "trigamma", "tetragamma", "pentagamma", "psigamma", "choose", "lchoose", "qnorm")

.rxNMprotectZero <-
  c("gammafn", "lgammafn", "lgamma", "loggamma", "log10", "log2", "sqrt", "log")

.rxNmProtectZeroP1 <- c("log1p", "lfactorial", "lgamma1p", "factorial")

# NONMEM's protected functions (NONMEM 7.4+); with `$ABBR PROTECT` these
# names cannot be used as model variables
.rxNMprotectFun <- c(
  "PLOG",
  "PLOG10",
  "PSQRT",
  "PEXP",
  "PDZ",
  "PZR",
  "PNP",
  "PNG",
  "PHE",
  "PTAN",
  "PATAN",
  "PACOS",
  "PASIN"
)

.rxNMexpit <- function(x, low = 0, high = 1) {
  (high - low) / (1 + exp(-x)) + low
}

# Functions evaluated in R when their arguments are numbers.  NM-TRAN's
# `$ABBR PROTECT` mistranslates a protected function of a constant (like
# `EXP(0)`), so these are written as numbers instead
.rxNMfoldConstant <- list(
  exp = exp,
  log = log,
  sqrt = sqrt,
  log10 = log10,
  log2 = log2,
  log1p = log1p,
  expm1 = expm1,
  tan = tan,
  atan = atan,
  asin = asin,
  acos = acos,
  log1pexp = function(x) log1p(exp(x)),
  log1pmx = function(x) log1p(x) - x,
  gammafn = gamma,
  lgammafn = lgamma,
  lgamma = lgamma,
  loggamma = lgamma,
  factorial = factorial,
  lfactorial = lfactorial,
  lgamma1p = function(x) lgamma(x + 1),
  sum = sum,
  prod = prod,
  max = max,
  min = min,
  expit = .rxNMexpit,
  invLogit = .rxNMexpit,
  logitInv = .rxNMexpit,
  logit = function(x, low = 0, high = 1) {
    .p <- (x - low) / (high - low)
    -log(1 / .p - 1)
  }
)

# Arithmetic evaluated in R when all its arguments are numbers
.rxNMfoldOp <- c("+", "-", "*", "/", "^", "**", "Rx_pow", "Rx_pow_di")

# Largest integer power written as a product with `$ABBR PROTECT`;
# larger powers are written as powers of `x*x`
.rxNMmaxIntPow <- 12

#' Should the control stream use NONMEM's `$ABBR PROTECT`?
#'
#' @param ui rxode2 ui
#' @return boolean
#' @author Matthew L. Fidler
#' @noRd
.nonmemProtect <- function(ui) {
  isTRUE(rxode2::rxGetControl(
    ui,
    "protect",
    getOption("babelmixr2.nmProtect", TRUE)
  ))
}

#' Numeric value of a constant expression written in R
#'
#' @param x R expression like `2`, `-(2)`, `1+1` or `log(2)`
#' @return the number, or `NULL` when `x` is not a finite constant
#'   expression
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemNumber <- function(x) {
  if (is.numeric(x) && length(x) == 1L) {
    if (!is.finite(x)) {
      return(NULL)
    }
    return(x)
  }
  if (is.name(x)) {
    # named constants like pi or M_LN2
    .x <- as.character(x)
    if (.x == "time") {
      return(NULL)
    }
    .v <- .rxNMcnt[.x]
    if (is.na(.v)) {
      return(NULL)
    }
    return(as.numeric(.v))
  }
  if (!is.call(x) || !is.name(x[[1]])) {
    return(NULL)
  }
  .f <- as.character(x[[1]])
  if (.f == "(" && length(x) == 2L) {
    return(.rxToNonmemNumber(x[[2]]))
  }
  .fun <- NULL
  if (.f %in% .rxNMfoldOp && length(x) %in% 2:3) {
    .fun <- match.fun(ifelse(.f %in% c("**", "Rx_pow", "Rx_pow_di"), "^", .f))
  } else {
    .fun <- .rxNMfoldConstant[[.f]]
  }
  if (is.null(.fun)) {
    return(NULL)
  }
  .args <- lapply(as.list(x)[-1], .rxToNonmemNumber)
  if (any(vapply(.args, is.null, logical(1)))) {
    return(NULL)
  }
  .ret <- suppressWarnings(do.call(.fun, .args))
  if (length(.ret) != 1L || !is.finite(.ret)) {
    return(NULL)
  }
  .ret
}

#' Write a number computed in R for NONMEM
#'
#' @param x number
#' @return the number formatted for NONMEM, or `NULL` when it is not
#'   finite
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemFormatNumber <- function(x) {
  if (length(x) != 1L || !is.finite(x)) {
    return(NULL)
  }
  if (x == 0) {
    # drop the sign of -0
    x <- 0
  }
  .ret <- sprintf("%.17g", x)
  if (abs(x) > .Machine$integer.max && !grepl("[.e]", .ret)) {
    # a whole number this large is not a valid Fortran integer
    .ret <- sprintf("%.16e", x)
  }
  .ret <- gsub("e", "D", .ret, fixed = TRUE)
  if (x < 0) {
    .ret <- paste0("(", .ret, ")")
  }
  .ret
}

#' The probability part of `expit()` for NONMEM
#'
#' @param x R expression for the argument of `expit()`
#' @param nm NONMEM translation of `x`
#' @return `1/(1+DEXP(-(x)))`, or its value when `x` is a number (so
#'   `$ABBR PROTECT` never sees `DEXP()` of a constant)
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemExpitP <- function(x, nm) {
  .v <- .rxToNonmemNumber(x)
  if (!is.null(.v)) {
    .ret <- .rxToNonmemFormatNumber(1 / (1 + exp(-.v)))
    if (!is.null(.ret)) {
      return(.ret)
    }
  }
  paste0("1/(1+DEXP(-(", nm, ")))")
}

#' Is this name one of NONMEM's protected functions used by `$ABBR PROTECT`?
#'
#' @param uvar upper case NONMEM variable name
#' @param ui rxode2 ui
#' @return boolean
#' @author Matthew L. Fidler
#' @noRd
.nonmemIsProtectFun <- function(uvar, ui) {
  uvar %in% .rxNMprotectFun && .nonmemProtect(ui)
}

#' Fold a function of numbers into a number
#'
#' @param x call like `exp(0)`, `log(1+1)` or `expit(0)`
#' @return the value formatted for NONMEM, or `NULL` when the call
#'   should not be folded
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemFoldConstant <- function(x) {
  if (is.null(.rxNMfoldConstant[[as.character(x[[1]])]])) {
    return(NULL)
  }
  .val <- .rxToNonmemNumber(x)
  if (is.null(.val)) {
    return(NULL)
  }
  .rxToNonmemFormatNumber(.val)
}

#' Write a power so `$ABBR PROTECT` keeps its value
#'
#' Under `$ABBR PROTECT`, NM-TRAN writes `B**E` as `PEXP(E*PLOG(B))`,
#' which is wrong for a negative `B` (`PLOG()` of a negative number is
#' a large negative number) and mistranslates `PLOG()` of a constant.
#' Integer powers are written as products and powers of a positive
#' number as `DEXP()`
#'
#' @param base R expression for the base
#' @param expo R expression for the exponent
#' @param ui rxode2 ui
#' @return NONMEM code for the power, or `NULL` when the power is
#'   written as usual
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemProtectPow <- function(base, expo, ui) {
  if (!.nonmemProtect(ui)) {
    return(NULL)
  }
  .b <- .rxToNonmemNumber(base)
  .e <- .rxToNonmemNumber(expo)
  if (!is.null(.b) && !is.null(.e)) {
    .ret <- .rxToNonmemFormatNumber(.b^.e)
    if (!is.null(.ret)) return(.ret)
  }
  if (!is.null(.e) && .e == round(.e)) {
    if (.e == 0) {
      return("1")
    }
    .base <- .rxToNonmem(base, ui = ui)
    .simple <- is.name(base) || is.numeric(base) || (is.call(base) && identical(base[[1]], quote(`(`)))
    if (!.simple) {
      .base <- paste0("(", .base, ")")
    }
    if (abs(.e) <= .rxNMmaxIntPow) {
      .ret <- paste0("(", paste(rep(.base, abs(.e)), collapse = "*"), ")")
    } else {
      # x^n = (x*x)^(n/2) (times x when n is odd); x*x is never
      # negative, so PEXP(E*PLOG(x*x)) keeps the value
      .ret <- paste0(
        "((",
        .base,
        "*",
        .base,
        ")**",
        sprintf("%.0f", abs(.e) %/% 2),
        ")"
      )
      if (abs(.e) %% 2 == 1) {
        .ret <- paste0("(", .base, "*", .ret, ")")
      }
    }
    if (.e < 0) {
      .ret <- paste0("(1/", .ret, ")")
    }
    return(.ret)
  }
  if (!is.null(.b)) {
    if (.b > 0) {
      return(paste0(
        "DEXP((",
        .rxToNonmem(expo, ui = ui),
        ")*",
        .rxToNonmemFormatNumber(log(.b)),
        ")"
      ))
    }
    warning(
      "with $ABBR PROTECT, NONMEM writes '",
      deparse1(base),
      "^",
      deparse1(expo),
      "' as PEXP(E*PLOG(B)) which is wrong for a base <= 0; ",
      "consider nonmemControl(protect=FALSE)",
      call. = FALSE
    )
  }
  NULL
}

# "log1pexp" = c("DLOG(1+DEXP(", "))", "log1pexp"), ???

.rxNMsingle <- list(
  "gammafn" = c("DEXP(GAMLN(", "))"),
  "lgammafn" = c("GAMLN(", ")"),
  "lgamma" = c("GAMLN(", ")"),
  "loggamma" = c("GAMLN(", ")"),
  "cospi" = c("DCOS(3.141592653589793115998*(", "))"),
  "sinpi" = c("DSIN(3.141592653589793115998*(", "))"),
  "tanpi" = c("DTAN(3.141592653589793115998*(", "))"),
  "log1p" = c("DLOG(1+", ")"),
  "expm1" = c("(DEXP(", ")-1)"),
  "lfactorial" = c("GAMLN((", ")+1)"),
  "lgamma1p" = c("GAMLN((", ")+1)"),
  "expm1" = c("(DEXP(", ")-1)"),
  "log10" = c("DLOG10(", ")"),
  "log2" = c("(DLOG(", ")*1.442695040888963387005)"),
  "log1pexp" = c("DLOG(1+DEXP(", "))", "log1pexp"),
  "phi" = c("PHI(", ")"),
  "pnorm" = c("PHI(", ")"),
  "fabs" = c("DABS(", ")"),
  "sqrt" = c("DSQRT(", ")"),
  "exp" = c("DEXP(", ")"),
  "abs" = c("DABS(", ")"),
  "log" = c("DLOG(", ")"),
  "normcdf" = c("PHI(", ")"),
  # probitInv() is normalized to erf(); erf(x) = 2*PHI(sqrt(2)*x) - 1
  "erf" = c("(2*PHI(1.414213562373095145475*(", "))-1)"),
  "sin" = c("DSIN(", ")"),
  "cos" = c("DCOS(", ")"),
  "tan" = c("DTAN(", ")"),
  "asin" = c("DASIN(", ")"),
  "acos" = c("DACOS(", ")"),
  "atan" = c("DATAN(", ")"),
  "sinh" = c("DSINH(", ")"),
  "cosh" = c("DCOSH(", ")"),
  "atan2" = c("DATAN2(", ")"),
  "floor" = c("FLOOR(", ")"),
  "ceil" = c("CEILING(", ")"),
  "factorial" = c("DEXP(GAMLN((", ")+1))")
)

.rxNMlogic <- c(
  `==` = ".EQ.",
  `>` = ".GT.",
  `>=` = ".GE.",
  `<` = ".LT.",
  `<=` = ".LE.",
  `!=` = ".NE.",
  `&&` = ".AND.",
  `||` = ".OR.",
  `&` = ".AND.",
  `|` = ".OR."
)

.rxNMbin <- c(`*` = "*", `^` = "**", `**` = "**", `+` = "+", `-` = "-", `/` = "/")

#' Help show where code came from (but stop at 500 characters of deparsing and
#' stop on the first line)
#'
#' @param x rxode2 expression line
#' @inheritParams deparse
#' @return R expression as NONMEM comement
#' @author Bill Denney
#' @noRd
.babelmixr2Deparse <- function(x, width.cutoff = 500L) {
  ret <- deparse(x, width.cutoff = width.cutoff)
  if (length(ret) > 1) {
    ret <- paste0(ret[1], "...")
  }
  paste0(" ; ", ret)
}

.nmNumReg <- function(var = "ETA", C = FALSE) {
  .nmEtaNum <- rex::rex(var, "1":"9")
  .nmEtaNum2 <- rex::rex(var, "1":"9", "0":"9")
  if (C) {
    .var2 <- paste0(var, "C")
    rex::rex(or(var, .var2, .nmEtaNum, .nmEtaNum2))
  } else {
    rex::rex(or(var, .nmEtaNum, .nmEtaNum2))
  }
}


.nmRes <- rex::rex(
  start,
  or(
    "GETETA",
    "SIMETA",
    "SIMEPS",
    "COMSAV",
    "NWIND",
    "ETEXT",
    "IERPRD",
    "MSEC",
    "MFIRST",
    "NETEXT",
    .nmNumReg("ETA"),
    .nmNumReg("THETA"),
    .nmNumReg("EPS"),
    .nmNumReg("MU_"),
    .nmNumReg("UM_"),
    .nmNumReg("A"),
    .nmNumReg("B"),
    .nmNumReg("C"),
    .nmNumReg("D"),
    .nmNumReg("E"),
    .nmNumReg("F"),
    .nmNumReg("P"),
    .nmNumReg("Q"),
    .nmNumReg("MC"),
    .nmNumReg("ME"),
    .nmNumReg("MG"),
    .nmNumReg("MT"),
    .nmNumReg("ROCM"),
    .nmNumReg("S", TRUE),
    .nmNumReg("F", TRUE),
    "FO",
    .nmNumReg("R", TRUE),
    .nmNumReg("D", TRUE),
    .nmNumReg("ALAG", TRUE),
    .nmNumReg("TSCALE", TRUE),
    .nmNumReg("XSCALE", TRUE),
    "A_0FLG",
    "A_0",
    "DADT",
    "CALLFL",
    "Y",
    "NEWL2",
    "ICALL",
    "EXIT",
    "CALL",
    "GETETA",
    "SIMETA",
    "SIMEPS",
    "COMSAV",
    "NWIND",
    "ETEXT",
    "IERPRD",
    "MSEC",
    "MFIRST",
    "NETEXT",
    "IPRED",
    "IPRE",
    "IPR"
  ),
  end
)
#' Remember the NONMEM name of a renamed reserved variable
#'
#' The name is recorded under the original variable, so a model
#' variable that is literally named like the new name (like `RXR1`)
#' gets a different name
#'
#' @param var rxode2 variable name
#' @param nm NONMEM name
#' @param .var current `.nmGetVarDf`
#' @param ui rxode2 ui
#' @return `nm`
#' @author Matthew L. Fidler
#' @noRd
.nmGetVarRegister <- function(var, nm, .var, ui) {
  if (!any(.var$var == var)) {
    .var <- rbind(.var, data.frame(var = var, nm = nm))
    rxode2::rxAssignControlValue(ui, ".nmGetVarDf", .var)
  }
  nm
}

#' NONMEM names of model names that differ only by case
#'
#' Names like `wt` and `WT` are both `WT` in NONMEM.  The map is made
#' once for the whole control stream (data file, `$INPUT`, `$MODEL`,
#' `$PK`, `$DES` and `$ERROR`), so it does not depend on which name is
#' seen first.  It covers the names the translation sees: covariates,
#' model variables, compartments and the `rx__` / `rxpk_` names of
#' `$PK` (the `ini()` names themselves become `THETA()`/`ETA()`).
#'
#' Each group of names with the same NONMEM name is split into items:
#' covariates are matched to the data ignoring case (like rxode2), so
#' covariates differing only by case (like `wt` and `WT`) are one item;
#' every other name is its own item.  One item keeps the NONMEM name: a
#' closed-form ADVAN parameter (like `ka` for `KA`), else a covariate,
#' else a name already in upper case, else the first in sort order.
#' Each other item becomes `RXC001`, `RXC002`, ...
#'
#' @param ui rxode2 ui
#' @return data frame with `var` and `nm`; its `up` attribute has every
#'   NONMEM name of the model, so new names can avoid them
#' @noRd
.nmGetVarCaseDf <- function(ui) {
  .case <- rxode2::rxGetControl(ui, ".nmGetVarCaseDf", NULL)
  if (!is.null(.case)) {
    return(.case)
  }
  .covs <- character(0)
  .keep <- character(0)
  .all <- tryCatch(
    {
      .mv <- rxode2::rxModelVars(ui)
      .covs <- ui$allCovs
      .keep <- .nonmemLinCmtAdvan(ui)$keep
      .ini <- ui$iniDf
      .theta <- .ini$name[!is.na(.ini$ntheta)]
      unique(c(
        .covs,
        setdiff(.mv$params, .ini$name),
        .mv$lhs,
        .mv$state,
        paste0("rx__", .theta),
        paste0("rxpk_", .mv$lhs)
      ))
    },
    error = function(e) character(0)
  )
  .all <- sort(.all, method = "radix")
  .up <- gsub(".", "_", toupper(.all), fixed = TRUE)
  .case <- data.frame(var = character(0), nm = character(0))
  .num <- 1L
  for (.u in unique(.up[duplicated(.up)])) {
    .g <- .all[.up == .u]
    # items: case-equal covariates are one item, other names are alone
    .item <- ifelse(.g %in% .covs, paste0("cov:", toupper(.g)), paste0("var:", .g))
    .rank <- ifelse(
      .g %in% .keep,
      1L,
      ifelse(.g %in% .covs, ifelse(toupper(.g) == .u, 2L, 3L), ifelse(.g == toupper(.g), 4L, 5L))
    )
    .items <- unique(.item[order(.rank, .g, method = "radix")])
    for (.i in seq_along(.items)) {
      if (.i == 1L) {
        .nm <- .u
      } else {
        while (sprintf("RXC%03d", .num) %in% .up) {
          .num <- .num + 1L
        }
        .nm <- sprintf("RXC%03d", .num)
        .num <- .num + 1L
      }
      .v <- .g[.item == .items[.i]]
      .case <- rbind(.case, data.frame(var = .v, nm = rep(.nm, length(.v))))
    }
  }
  # every NONMEM name the model uses, so new names (like RXR1) avoid them
  attr(.case, "up") <- .up
  rxode2::rxAssignControlValue(ui, ".nmGetVarCaseDf", .case)
  .case
}

#' Gets variable, respecting the many reserved names in NONMEM
#'
#'
#' @param var Variable name in rxode2 syntax
#' @param ui UI for saving and retrieving information
#' @return NONMEM-compatible variable name
#' @author Matthew L. Fidler
#' @noRd
.nmGetVar <- function(var, ui) {
  .reserved <- rxode2::rxGetControl(ui, ".nmGetVarReservedDf", data.frame(var = character(0), nm = character(0)))
  .uvar <- gsub(".", "_", toupper(var), fixed = TRUE)
  .var <- rxode2::rxGetControl(
    ui,
    ".nmGetVarDf",
    data.frame(var = character(0), nm = character(0))
  )
  .case <- .nmGetVarCaseDf(ui)
  .wc <- which(.case$var == var)
  if (length(.wc) == 1 && .case$nm[.wc] != .uvar) {
    # renamed for a case clash (RXC###, never reserved)
    return(.nmGetVarRegister(var, .case$nm[.wc], .var, ui))
  }
  # names sharing one NONMEM name (like the covariates f and F) share
  # its reserved rename too
  .same <- if (length(.wc) == 1) .case$var[.case$nm == .case$nm[.wc]] else var
  .w <- which(.reserved$var %in% .same)
  if (length(.w) >= 1) {
    if (!any(.reserved$var == var)) {
      .reserved <- rbind(.reserved, data.frame(var = var, nm = .reserved$nm[.w[1]]))
      rxode2::rxAssignControlValue(ui, ".nmGetVarReservedDf", .reserved)
    }
    return(.nmGetVarRegister(var, .reserved$nm[.w[1]], .var, ui))
  } else if (
    regexpr(.nmRes, .uvar, perl = TRUE) != -1 ||
      .uvar %in% rxode2::rxGetControl(ui, ".nmLinCmtReserved", character(0)) ||
      .nonmemIsProtectFun(.uvar, ui)
  ) {
    .num <- rxode2::rxGetControl(ui, ".nmVarResNum", 1)
    # skip names the model already uses (like a variable named RXR1)
    while (sprintf("RXR%d", .num) %in% c(.var$nm, .reserved$nm, .case$nm, attr(.case, "up"))) {
      .num <- .num + 1
    }
    .newVar <- sprintf("RXR%d", .num)
    rxode2::rxAssignControlValue(ui, ".nmVarResNum", .num + 1)
    .reserved <- rbind(.reserved, data.frame(var = var, nm = .newVar))
    rxode2::rxAssignControlValue(ui, ".nmGetVarReservedDf", .reserved)
    rxode2::.minfo(paste0(
      "renamed model variable '",
      var,
      "' to '",
      .newVar,
      "' because '",
      .uvar,
      "' collides with a NONMEM reserved name"
    ))
    return(.nmGetVarRegister(var, .newVar, .var, ui))
  }
  if (length(.wc) == 1) {
    return(.nmGetVarRegister(var, .case$nm[.wc], .var, ui))
  }
  .w <- which(.var$var == var)
  if (length(.w) == 1) {
    return(.var$nm[.w])
  }
  .w <- which(.var$nm == .uvar)
  .doRx <- FALSE
  if (length(.w) >= 1) {
    .doRx <- TRUE
  }
  .extra <- rxode2::rxGetControl(ui, ".nmVarExtra", "")
  if (.doRx) {
    .num <- rxode2::rxGetControl(ui, ".nmVarNum", 1)
    .newVar <- sprintf("RX%s%03d", .extra, .num)
    rxode2::rxAssignControlValue(ui, ".nmVarNum", .num + 1)
  } else {
    .newVar <- .uvar
  }
  .var <- rbind(.var, data.frame(var = var, nm = .newVar))
  rxode2::rxAssignControlValue(ui, ".nmGetVarDf", .var)
  .newVar
}
#'
#' @param x Expression
#' @param ui User interface
#' @return Symbol, converted to NONMEM compatible name
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemHandleNamesOrAtomic <- function(x, ui) {
  if (is.character(x)) {
    stop("strings in nlmixr<->monolix are not supported", call. = FALSE)
  }
  .ret <- as.character(x)
  if (tolower(.ret) %in% c("t", "time")) {
    return("TIME")
  }
  if (exists(".thetaMu", ui)) {
    .thetaMu <- ui$.thetaMu
    .w <- which(names(.thetaMu) == .ret)
    if (length(.w) == 1) {
      .ret <- .thetaMu[.w]
      if (!is.na(.ret)) return(.ret)
    }
  }
  .ref <- .nonmemGetThetaNum(x, ui)
  if (!is.na(.ref)) {
    return(.ref)
  }
  .ref <- .nonmemGetEtaNum(x, ui)
  if (!is.na(.ref)) {
    return(.ref)
  }
  if (is.na(.ret) | (.ret %in% .rxNMbad)) {
    stop("'", .ret, "' cannot be translated to NONMEM", call. = FALSE)
  }
  .v <- .rxNMcnt[.ret]
  if (is.na(.v)) {
    if (is.numeric(.ret)) {
      .ret <- gsub("e", "D", as.character(.ret))
      return(.ret)
    } else if (
      regexpr(
        "^(?:-)?(?:(?:0|(?:[1-9][0-9]*))|(?:(?:[0-9]+\\.[0-9]*)|(?:[0-9]*\\.[0-9]+))(?:(?:[Ee](?:[+\\-])?[0-9]+))?|[0-9]+[Ee](?:[\\-+])?[0-9]+)$",
        .ret,
        perl = TRUE
      ) !=
        -1
    ) {
      .ret <- gsub("e", "D", .ret)
      return(.ret)
    } else {
      .cmt <- .rxGetCmtNumber(.ret, ui, error = FALSE)
      if (!is.na(.cmt)) {
        return(paste0("A(", .cmt, ")"))
      }
      return(.nmGetVar(.ret, ui))
    }
  } else {
    return(.v)
  }
}

.rxIsPossibleBinaryOperator <- function(expr) {
  identical(expr, quote(`*`)) ||
    identical(expr, quote(`^`)) ||
    identical(expr, quote(`**`)) ||
    identical(expr, quote(`+`)) ||
    identical(expr, quote(`-`)) ||
    identical(expr, quote(`/`))
}

#'  Handle d/dt() expression
#'
#' @param x d/dt() expression
#' @param ui rxode2 ui
#' @return DADT(#) for NONMEM
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemHandleDdt <- function(expr, ui) {
  stopifnot(.rxIsDdt(expr))
  .cmt <- .rxGetCmtNumber(expr[[3]][[2]], ui)
  sprintf("DADT(%g)", .cmt)
}

#' Handle d/dt() line and add rxode code as a comment
#'
#' @param x expression
#' @param ui rxode2 ui object
#' @return d/dt() nonmem line
#' @author Matthew L. Fidler with influence from Bill Denney
#' @noRd
.rxToNonmemHandleDdtLine <- function(x, ui) {
  paste0(.rxToNonmemHandleDdt(x[[2]], ui), " = ", .rxToNonmem(x[[3]], ui = ui))
}

#' Comment explaining a zero-protection IF block
#'
#' The generated `IF` blocks that keep a value away from zero can be
#' confusing when reading the control stream, so each one is preceded
#' by a NONMEM comment saying which variable is protected and why.
#'
#' The comment describes what the block does (not the first expression
#' that needed it) since a protected variable is reused by any later
#' expression needing the same protection.
#'
#' @param newVar the NONMEM variable being protected (like `RXDZ001`)
#' @param type type of protection: "plus" (keep positive), "one" (keep
#'   above -1) or "sign" (keep away from zero, preserving the sign)
#' @param ui rxode2 ui
#' @return NONMEM comment line
#' @author Matthew L. Fidler
#' @noRd
.rxProtectZeroComment <- function(newVar, type = c("plus", "one", "sign"), ui) {
  type <- match.arg(type)
  paste0(
    .rxToNonmemGetIndent(ui),
    "; IF block below keeps ",
    newVar,
    " ",
    switch(
      type,
      plus = "positive (used by log, sqrt, etc.)",
      one = "above -1 (lfactorial, log1p, etc. need x+1 > 0)",
      sign = "away from zero keeping its sign (avoids 1/0 and 0**-n)"
    )
  )
}

#' Protect Zeros for dlog(x) or dsqrt(x)
#'
#' @param x Expression to protect
#' @param ui rxode2 to get information
#' @param one if this is protecting a plus one expression like `lfactorial()`
#' @return expression, with prefix lines calculated
#' @author Matthew L. Fidler
#' @noRd
.rxProtectPlusZero <- function(x, ui, one = FALSE) {
  .ret <- .rxToNonmem(x, ui = ui)
  if (.rxShouldProtectZeros(.ret, ui)) {
    .df <- rxode2::rxGetControl(ui, ".nmGetDivideZeroDf", data.frame(expr = character(0), nm = character(0)))
    # Keyed separately from the +/- protection of the same expression,
    # which keeps negative values (and needs to for 1/x to keep its sign)
    .expr <- paste0(.ret, ifelse(one, "+++1", "+++0"))
    .w <- which(.df$expr == .expr)
    if (length(.w) == 1) {
      # Previously protected this expression
      .ret <- .df$nm[.w]
    } else {
      .prefixLines <- rxode2::rxGetControl(ui, ".nmPrefixLines", NULL)
      .num <- rxode2::rxGetControl(ui, ".nmVarDZNum", 1)
      .extra <- rxode2::rxGetControl(ui, ".nmVarExtra", "")
      .newVar <- sprintf("RXDZ%s%03d", .extra, .num)
      rxode2::rxAssignControlValue(ui, ".nmVarDZNum", .num + 1)
      .sigdig <- rxode2::rxGetControl(ui, "iniSigDig", 5)
      # For x+1 protection keep x just above -1 (e.g. -0.999999) so x+1
      # stays positive; more than ~15 nines rounds to -1 in double precision
      if (one) {
        .sigdig <- min(.sigdig, 12)
      }
      .num <- ifelse(
        one,
        paste0("-0.", paste(rep("9", .sigdig + 1), collapse = "")),
        paste0("0.", paste(rep("0", .sigdig), collapse = ""), "1")
      )
      .type <- ifelse(one, "one", "plus")
      .prefixLines <- c(
        .prefixLines,
        .rxProtectZeroComment(.newVar, .type, ui),
        paste0(.rxToNonmemGetIndent(ui), .newVar, "=", .ret),
        paste0(.rxToNonmemGetIndent(ui), "IF (", .newVar, " .LE. ", .num, ") THEN")
      )
      .rxToNonmemIndent(ui)
      .prefixLines <- c(
        .prefixLines,
        paste0(.rxToNonmemGetIndent(ui), .newVar, "=", .num),
        paste0(.rxToNonmemGetIndent(ui, FALSE), "END IF")
      )
      .df <- rbind(.df, data.frame(expr = .expr, nm = .newVar))
      rxode2::rxAssignControlValue(ui, ".nmGetDivideZeroDf", .df)
      rxode2::rxAssignControlValue(ui, ".nmPrefixLines", .prefixLines)
      .ret <- .newVar
    }
  }
  .ret
}

#'  Protect Zero expressions but preserves negative/positive
#'
#' @param x expression to protect
#' @param ui User interface
#' @return expression, but adds prefix lines to protect the expression
#' @author Matthew L. Fidler
#' @noRd
.rxProtectPlusOrMinusZero <- function(x, ui) {
  .denom <- .rxToNonmem(x, ui = ui)
  if (.rxShouldProtectZeros(.denom, ui)) {
    .df <- rxode2::rxGetControl(ui, ".nmGetDivideZeroDf", data.frame(expr = character(0), nm = character(0)))
    .w <- which(.df$expr == .denom)
    if (length(.w) == 1) {
      # Previously protected this expression
      .denom <- .df$nm[.w]
    } else {
      .prefixLines <- rxode2::rxGetControl(ui, ".nmPrefixLines", NULL)
      .num <- rxode2::rxGetControl(ui, ".nmVarDZNum", 1)
      .extra <- rxode2::rxGetControl(ui, ".nmVarExtra", "")
      .newVar <- sprintf("RXDZ%s%03d", .extra, .num)
      rxode2::rxAssignControlValue(ui, ".nmVarDZNum", .num + 1)
      .sigdig <- rxode2::rxGetControl(ui, "iniSigDig", 5)
      .num <- paste0("0.", paste(rep("0", .sigdig), collapse = ""), "1")
      .prefixLines <- c(
        .prefixLines,
        .rxProtectZeroComment(.newVar, "sign", ui),
        paste0(.rxToNonmemGetIndent(ui), .newVar, "=", .denom),
        paste0(.rxToNonmemGetIndent(ui), "IF (", .newVar, " .GE. 0.0 .AND. ", .newVar, " .LE. ", .num, ") THEN")
      )
      .rxToNonmemIndent(ui)
      .prefixLines <- c(
        .prefixLines,
        paste0(.rxToNonmemGetIndent(ui), .newVar, "=", .num),
        paste0(
          .rxToNonmemGetIndent(ui, FALSE),
          "END IF\n",
          .rxToNonmemGetIndent(ui),
          "IF (",
          .newVar,
          " .GE. -",
          .num,
          " .AND. ",
          .newVar,
          " .LT. 0.) THEN"
        )
      )
      .rxToNonmemIndent(ui)
      .prefixLines <- c(
        .prefixLines,
        paste0(.rxToNonmemGetIndent(ui), .newVar, "= -", .num),
        paste0(.rxToNonmemGetIndent(ui, FALSE), "END IF")
      )
      .df <- rbind(.df, data.frame(expr = .denom, nm = .newVar))
      rxode2::rxAssignControlValue(ui, ".nmGetDivideZeroDf", .df)
      rxode2::rxAssignControlValue(ui, ".nmPrefixLines", .prefixLines)
      .denom <- .newVar
    }
  }
  .denom
}

#' This handles divide by zero for NONMEM control streams
#'
#' @param x2 numerator
#' @param x3 denominator
#' @param ui rxode2 ui
#' @return division operator, as a side effect lines are prepended to protect divide by zero errors
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemHandleDivideZero <- function(x2, x3, x, ui) {
  paste0(
    .rxToNonmem(x2, ui = ui),
    .rxNMbin[as.character(x[[1]])],
    .rxProtectPlusOrMinusZero(x3, ui)
  )
}
#' This is where binary operators are converted to NONMEM operators
#'
#' @param x Binary operator R expression
#' @param ui rxode2 user interface function
#' @return NONMEM equivalent binary operator
#' @author Matthew L. Fidler
#' @noRd
.rxToNonmemHandleBinaryOperator <- function(x, ui) {
  if (identical(x[[1]], quote(`/`)) && .nonmemProtect(ui)) {
    # $ABBR PROTECT writes a/b with PDZ(), a protected function, so a
    # division of numbers is written as a number
    .ret <- .rxToNonmemFormatNumber(.rxToNonmemNumber(x))
    if (!is.null(.ret)) {
      return(.ret)
    }
  }
  if (identical(x[[1]], quote(`/`))) {
    .x2 <- x[[2]]
    .x3 <- x[[3]]
    if (.rxIsDdt(x)) {
      return(.rxToNonmemHandleDdt(x, ui))
    } else {
      if (length(.x2) == 2 && length(.x3) == 2) {
        if (
          identical(.x2[[1]], quote(`df`)) &&
            identical(.x3[[1]], quote(`dy`))
        ) {
          stop('df()/dy() is not supported in NONMEM conversion', call. = FALSE)
        }
      }
      return(.rxToNonmemHandleDivideZero(.x2, .x3, x, ui))
    }
  } else if (
    identical(x[[1]], quote(`^`)) ||
      identical(x[[1]], quote(`**`))
  ) {
    .ret <- .rxToNonmemProtectPow(x[[2]], x[[3]], ui)
    if (!is.null(.ret)) {
      return(.ret)
    }
    .needProtect <- TRUE
    if (is.numeric(x[[3]]) && x[[3]] > 0) {
      .needProtect <- FALSE
    }
    .ret <- paste0(
      ifelse(.needProtect, .rxProtectPlusOrMinusZero(x[[2]], ui), .rxToNonmem(x[[2]], ui)),
      .rxNMbin[as.character(x[[1]])],
      .rxToNonmem(x[[3]], ui = ui)
    )
  } else {
    .ret <- paste0(
      .rxToNonmem(x[[2]], ui = ui),
      .rxNMbin[as.character(x[[1]])],
      .rxToNonmem(x[[3]], ui = ui)
    )
  }
  return(.ret)
}


.rxIsLogicalOperator <- function(expr) {
  identical(expr, quote(`==`)) ||
    identical(expr, quote(`>`)) ||
    identical(expr, quote(`<`)) ||
    identical(expr, quote(`<=`)) ||
    identical(expr, quote(`>=`)) ||
    identical(expr, quote(`!=`)) ||
    identical(expr, quote(`&&`)) ||
    identical(expr, quote(`||`)) ||
    identical(expr, quote(`|`)) ||
    identical(expr, quote(`&`))
}

# Indent more
.rxToNonmemIndent <- function(ui) {
  rxode2::rxAssignControlValue(ui, ".nmIndent", rxode2::rxGetControl(ui, ".nmIndent", 2) + 2)
}

# Indent less
.rxToNonmemUnIndent <- function(ui) {
  rxode2::rxAssignControlValue(ui, ".nmIndent", max(2, rxode2::rxGetControl(ui, ".nmIndent", 2) - 2))
}

# Get spaces for NONMEM indentation (and maybe indent more or less)
.rxToNonmemGetIndent <- function(ui, ind = NA) {
  if (is.na(ind)) {} else if (ind) {
    .rxToNonmemIndent(ui)
  } else {
    .rxToNonmemUnIndent(ui)
  }
  .nindent <- rxode2::rxGetControl(ui, ".nmIndent", 2)
  paste(vapply(seq_len(.nindent), function(x) " ", character(1), USE.NAMES = FALSE), collapse = "")
}

#' Get (and clear) the lines that need to be written before a line
#'
#' @param ui rxode2 ui
#' @return the prefix lines followed by a new line, or `""` when there
#'   are no prefix lines
#' @noRd
#' @author Matthew L. Fidler
.rxToNonmemFlushPrefixLines <- function(ui) {
  # the indicator variables are only reused within the same line
  rxode2::rxAssignControlValue(ui, ".nmLogicalDf", NULL)
  .prefixLines <- rxode2::rxGetControl(ui, ".nmPrefixLines", NULL)
  if (is.null(.prefixLines)) {
    return("")
  }
  rxode2::rxAssignControlValue(ui, ".nmPrefixLines", NULL)
  paste0(paste(.prefixLines, collapse = "\n"), "\n")
}

#' Translate a condition (like in `if ()`) to NONMEM
#'
#' @param x rxode2 condition expression
#' @param ui rxode2 ui
#' @return NONMEM logical expression
#' @noRd
#' @author Matthew L. Fidler
.rxToNonmemCondition <- function(x, ui) {
  if (is.call(x)) {
    if (identical(x[[1]], quote(`(`))) {
      return(paste0("(", .rxToNonmemCondition(x[[2]], ui), ")"))
    }
    if (identical(x[[1]], quote(`!`))) {
      return(paste0(".NOT. (", .rxToNonmemCondition(x[[2]], ui), ")"))
    }
    .op <- as.character(x[[1]])
    if (length(x) == 3L && .op %in% c("&&", "||", "&", "|")) {
      return(paste0(
        .rxToNonmemCondition(x[[2]], ui),
        .rxNMlogic[.op],
        .rxToNonmemCondition(x[[3]], ui)
      ))
    }
    if (length(x) == 3L && .rxIsLogicalOperator(x[[1]])) {
      return(paste0(
        .rxToNonmem(x[[2]], ui = ui),
        .rxNMlogic[.op],
        .rxToNonmem(x[[3]], ui = ui)
      ))
    }
  }
  # a numeric expression is true when it is not zero
  paste0("(", .rxToNonmem(x, ui = ui), ").NE.0")
}

#' Translate a logical expression used as a number to NONMEM
#'
#' NONMEM cannot use a logical expression (like `(WT > 70)`) as a
#' number, which is how pruned `if`/`else` branches are written.  This
#' writes a 0/1 indicator variable in the lines before the current line
#' and uses that variable instead.
#'
#' @param x rxode2 logical expression
#' @param ui rxode2 ui
#' @return NONMEM indicator variable name
#' @noRd
#' @author Matthew L. Fidler
.rxToNonmemLogicalIndicator <- function(x, ui) {
  .cond <- .rxToNonmemCondition(x, ui)
  .df <- rxode2::rxGetControl(
    ui,
    ".nmLogicalDf",
    data.frame(cond = character(0), nm = character(0))
  )
  .w <- which(.df$cond == .cond)
  if (length(.w) == 1L) {
    return(.df$nm[.w])
  }
  .num <- rxode2::rxGetControl(ui, ".nmVarLNum", 1)
  .extra <- rxode2::rxGetControl(ui, ".nmVarExtra", "")
  .newVar <- sprintf("RXL%s%03d", .extra, .num)
  rxode2::rxAssignControlValue(ui, ".nmVarLNum", .num + 1)
  .prefixLines <- rxode2::rxGetControl(ui, ".nmPrefixLines", NULL)
  .prefixLines <- c(
    .prefixLines,
    paste0(.rxToNonmemGetIndent(ui), .newVar, "=0"),
    paste0(.rxToNonmemGetIndent(ui), "IF (", .cond, ") ", .newVar, "=1")
  )
  rxode2::rxAssignControlValue(ui, ".nmPrefixLines", .prefixLines)
  rxode2::rxAssignControlValue(
    ui,
    ".nmLogicalDf",
    rbind(.df, data.frame(cond = .cond, nm = .newVar))
  )
  .newVar
}

.rxToNonmemIfErrorMessage <- function(what) {
  paste0(
    "babelmixr2 will not allow ",
    what,
    " statements in NONMEM models",
    "; prune the if/else branches with `nonmemControl(prune=TRUE)`"
  )
}

.rxToNonmemHandleIfExpressions <- function(x, ui) {
  if (length(x) > 3L) {
    stop(.rxToNonmemIfErrorMessage("`else if` or `else`"), call. = FALSE)
  }
  if (rxode2::rxGetControl(ui, ".ifelse", FALSE)) {
    stop(.rxToNonmemIfErrorMessage("nested `if`"), call. = FALSE)
  }
  .cond <- .rxToNonmemCondition(x[[2]], ui)
  .ret <- paste0(
    .rxToNonmemFlushPrefixLines(ui),
    .rxToNonmemGetIndent(ui),
    "IF (",
    .cond,
    ") THEN\n"
  )
  .rxToNonmemIndent(ui)
  rxode2::rxAssignControlValue(ui, ".ifelse", TRUE)
  on.exit(rxode2::rxAssignControlValue(ui, ".ifelse", FALSE))
  .ret <- paste0(.ret, .rxToNonmem(x[[3]], ui = ui))
  paste0(.ret, "\n", .rxToNonmemGetIndent(ui, FALSE), "END IF\n")
}

.nonmemGetCmtProperties <- function(ui) {
  rxode2::rxGetControl(
    ui,
    ".cmtProperties",
    data.frame(
      cmt = integer(0),
      f = character(0),
      dur = character(0),
      lag = character(0),
      rate = character(0),
      init = character(0)
    )
  )
}

#' Get the lines written before the compartment properties
#'
#' @param ui rxode2 ui
#' @return character vector of lines (like the indicator variables for
#'   pruned `if`/`else` branches) to write before the compartment
#'   properties in $PK
#' @noRd
#' @author Matthew L. Fidler
.nonmemGetCmtPropertyPrefix <- function(ui) {
  .pre <- rxode2::rxGetControl(ui, ".cmtPropertyPre", list())
  .pre <- unlist(.pre, use.names = FALSE)
  .pre[.pre != ""]
}

.nonmemSetCmtProperty <- function(ui, state, extra, type = "f", pre = "") {
  .prop <- .nonmemGetCmtProperties(ui)
  .state <- rxode2::rxState(ui)
  .cmt <- .rxGetCmtNumber(state, ui)
  .w <- which(.prop$cmt == .cmt)
  if (length(.w) == 0L) {
    .prop <- rbind(
      .prop,
      data.frame(
        cmt = .cmt,
        f = NA_character_,
        dur = NA_character_,
        lag = NA_character_,
        rate = NA_character_,
        init = NA_character_
      )
    )
    .w <- which(.prop$cmt == .cmt)
  }
  if (type == "f") {
    .prop[.w, "f"] <- extra
  } else if (type == "dur") {
    .prop[.w, "dur"] <- extra
  } else if (type == "lag" || type == "alag") {
    # lag(cmt)/alag(cmt) both resolve to prefix "alag" upstream; store in lag column
    .prop[.w, "lag"] <- extra
  } else if (type == "rate") {
    .prop[.w, "rate"] <- extra
  } else if (type == "init") {
    .prop[.w, "init"] <- extra
  } else {
    stop("unknown compartment property type: ", type, call. = FALSE)
  }
  rxode2::rxAssignControlValue(ui, ".cmtProperties", .prop)
  .pre <- rxode2::rxGetControl(ui, ".cmtPropertyPre", list())
  .pre[[paste0(.cmt, ":", type)]] <- sub("\n$", "", pre)
  rxode2::rxAssignControlValue(ui, ".cmtPropertyPre", .pre)
}

.rxToNonmemHandleAssignmentOperator <- function(x, ui) {
  if (length(x[[2]]) == 1L) {
    .rxToNonmemHandleAssignmentOperatorSimpleLHS(x, ui)
  } else {
    .rxToNonmemHandleAssignmentOperatorComplexLHS(x, ui)
  }
}

#' Forget zero protections of expressions using a reassigned variable
#'
#' A zero-protected expression is cached so later uses share one
#' `RXDZ###` variable.  Once a variable in that expression is
#' reassigned, the cached variable holds the old value, so the
#' protection has to be recalculated.
#'
#' @param var NONMEM variable being assigned
#' @param ui rxode2 ui
#' @return nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.rxNmForgetZeroProtection <- function(var, ui) {
  .df <- rxode2::rxGetControl(ui, ".nmGetDivideZeroDf", NULL)
  if (is.null(.df) || nrow(.df) == 0L) {
    return(invisible())
  }
  # NONMEM variable names are only letters, digits and underscores
  .reg <- paste0("(^|[^A-Za-z0-9_])", var, "($|[^A-Za-z0-9_(])")
  .w <- grepl(.reg, .df$expr, perl = TRUE)
  if (any(.w)) {
    rxode2::rxAssignControlValue(
      ui,
      ".nmGetDivideZeroDf",
      .df[!.w, , drop = FALSE]
    )
  }
  invisible()
}

# When there is a simple left-hand-side assignment (e.g. set a variable)
.rxToNonmemHandleAssignmentOperatorSimpleLHS <- function(x, ui) {
  stopifnot(length(x[[2]]) == 1)
  .var <- .rxToNonmem(x[[2]], ui = ui)
  .val <- .rxToNonmem(x[[3]], ui = ui)
  .rxNmForgetZeroProtection(.var, ui)
  paste0(
    .rxToNonmemFlushPrefixLines(ui),
    .rxToNonmemGetIndent(ui),
    .var,
    "=",
    .val,
    .babelmixr2Deparse(x) # Show the source where this code came from
  )
}

# When there is a more complex left-hand-side assignment (e.g. initial condition
# setting or lag time setting)
.rxToNonmemHandleAssignmentOperatorComplexLHS <- function(x, ui) {
  if (.rxIsDdt(x[[2]])) {
    # Currently d/dt() the only 3-long option that is used in practice
    # Specifying the jacobian is possible but an error will the thrown
    # anyway in this implementation and I don't think people use it in
    # nlmixr models.  The information may be thrown away depending on
    # what procedure is run.
    .ret <- .rxToNonmemHandleDdtLine(x, ui)
  } else if (identical(x[[2]][[2]], 0)) {
    # set initial conditions
    return(paste0(.rxToNonmemGetIndent(ui), .rxToNonmemHandleInitialConditions(x, ui)))
  } else if (length(x[[2]]) == 2) {
    return(paste0(.rxToNonmemGetIndent(ui), .rxToNonmemHandleAssignmentPrefix(x, ui)))
  } else {
    stop("the left hand expression '", deparse1(x), "' is not supported", call. = FALSE)
  }
  paste0(
    .rxToNonmemFlushPrefixLines(ui),
    .rxToNonmemGetIndent(ui),
    .ret,
    .babelmixr2Deparse(x)
  )
}
#' Replace the THETA/ETA with names and return an expression
#'
#' @param txt text to replace
#' @param ui parsed ui object
#' @return expression
#' @noRd
#' @author Matthew L. Fidler
.nonmemReplaceThetaEtaWithNames <- function(txt, ui) {
  .tmp <- txt
  .iniDf <- ui$iniDf
  .theta <- .iniDf[!is.na(.iniDf$ntheta), ]
  for (.n in seq_along(.theta$ntheta)) {
    .t <- .theta$ntheta[.n]
    .v <- .theta$name[.n]
    .tmp <- gsub(paste0("\\bTHETA\\[", .t, "\\]"), .v, .tmp, perl = TRUE)
  }
  .eta <- .iniDf[is.na(.iniDf$ntheta), ]
  .eta <- .eta[.eta$neta1 == .eta$neta2, ]
  for (.n in seq_along(.eta$neta1)) {
    .e <- .eta$neta1[.n]
    .v <- .eta$name[.n]
    .tmp <- gsub(paste0("\\bETA\\[", .e, "\\]"), .v, .tmp, perl = TRUE)
  }
  .tmp <- str2lang(.tmp)
  .tmp
}
#' This replaces the NONMEM THETA(#) with MU_# when appropriate
#'
#' @param txt input text
#' @param ui parsed ui
#' @return model with mu expression
#' @noRd
#' @author Matthew L. Fidler
.nonmemReplaceNonmemThetaWithMu <- function(txt, ui) {
  if (!rxode2::rxGetControl(ui, "muRef", TRUE)) {
    return(txt)
  }
  .tmp <- txt
  .iniDf <- ui$iniDf
  .theta <- .iniDf[!is.na(.iniDf$ntheta), ]
  for (.n in seq_along(.theta$ntheta)) {
    .t <- .theta$ntheta[.n]
    .v <- .theta$name[.n]
    .mu <- .nonmemGetMuNum(.v, ui)
    if (!is.na(.mu)) {
      .tmp <- gsub(paste0("\\bTHETA\\(", .t, "\\)"), .mu, .tmp, perl = TRUE)
    }
  }
  .tmp
}

#' Handle compartment number initial conditions
#'
#' @param x rxode2 expression line
#' @param ui User interface
#' @return String for NONMEM style initial condition
#' @author Matt Fidler and Bill Denney
#' @noRd
.rxToNonmemHandleInitialConditions <- function(x, ui) {
  .state <- as.character(x[[2]][[1]])
  # Cannot use ifelse in the block
  rxode2::rxAssignControlValue(ui, ".ifelse", TRUE)
  on.exit(rxode2::rxAssignControlValue(ui, ".ifelse", FALSE))
  .tmp <- paste0(.state, "(0)")
  .tmp <- rxode2::rxToSE(.tmp)
  .tmp <- get(.tmp, envir = rxUiGetNonememModelEnv$rxS)
  .tmp <- rxode2::rxFromSE(.tmp)
  .tmp <- .bblIfelseToBlend(.nonmemReplaceThetaEtaWithNames(.tmp, ui))
  .extra <- paste0(.nonmemReplaceNonmemThetaWithMu(.rxToNonmem(.tmp, ui = ui), ui), .babelmixr2Deparse(x))
  .pre <- .nonmemReplaceNonmemThetaWithMu(.rxToNonmemFlushPrefixLines(ui), ui)
  .nonmemSetCmtProperty(ui, .state, .extra, type = "init", pre = .pre)
  return(paste0(.rxToNonmemGetIndent(ui), ";", .state, "(0) defined in $PK block"))
}

.rxToNonmemHandleAssignmentPrefix <- function(x, ui) {
  .lhs <- x[[2]]
  stopifnot(length(.lhs) == 2)
  .state <- as.character(.lhs[2])
  .prefix <-
    list(
      f = "f", # bioavailability
      F = "f",
      alag = "alag", # lag time
      lag = "alag",
      rate = "rate", # rate of infusion
      dur = "dur" # duration of infusion
    )[[as.character(.lhs[[1]])]]
  if (is.null(.prefix)) {
    stop("unknown rxode2 assignment type:\n", deparse1(x), .call. = FALSE)
  }
  .tmp <- paste0(.prefix, "(", .state, ")")
  .tmp <- rxode2::rxToSE(.tmp)
  .tmp <- get(.tmp, envir = rxUiGetNonememModelEnv$rxS)
  .tmp <- rxode2::rxFromSE(.tmp)
  # newer rxode2 writes an if/else property as ifelse()
  .tmp <- .bblIfelseToBlend(.nonmemReplaceThetaEtaWithNames(.tmp, ui))
  # The property is written in $PK apart from the other lines, so it
  # neither reuses a protection defined elsewhere (like $DES) nor lets
  # other lines reuse its protection before it is defined
  .zeroDf <- rxode2::rxGetControl(ui, ".nmGetDivideZeroDf", NULL)
  rxode2::rxAssignControlValue(
    ui,
    ".nmGetDivideZeroDf",
    data.frame(expr = character(0), nm = character(0))
  )
  .extra <- paste0(.nonmemReplaceNonmemThetaWithMu(.rxToNonmem(.tmp, ui = ui), ui = ui), .babelmixr2Deparse(x))
  rxode2::rxAssignControlValue(ui, ".nmGetDivideZeroDf", .zeroDf)
  .pre <- .nonmemReplaceNonmemThetaWithMu(
    .rxToNonmemFlushPrefixLines(ui),
    ui = ui
  )
  .nonmemSetCmtProperty(ui, .state, .extra, type = .prefix, pre = .pre)
  paste0("; ", .prefix, "(", .state, ") defined in $PK block")
}

.rxToNonmemHandleCall <- function(x, ui) {
  if (is.name(x[[1]])) {
    .ret <- .rxToNonmemFoldConstant(x)
    if (!is.null(.ret)) return(.ret)
  }
  if (
    length(x) == 3L &&
      (identical(x[[1]], quote(`Rx_pow_di`)) || identical(x[[1]], quote(`Rx_pow`)))
  ) {
    # rxode2's normalized powers
    .ret <- .rxToNonmemProtectPow(x[[2]], x[[3]], ui)
    if (!is.null(.ret)) {
      return(.ret)
    }
    return(paste0("(", .rxToNonmem(x[[2]], ui = ui), ")**(", .rxToNonmem(x[[3]], ui = ui), ")"))
  }
  if (identical(x[[1]], quote(`(`))) {
    return(paste0("(", .rxToNonmem(x[[2]], ui = ui), ")"))
  } else if (identical(x[[1]], quote(`{`))) {
    .x2 <- x[-1]
    .ret <- paste(
      lapply(.x2, function(x) {
        .rxToNonmem(x, ui = ui)
      }),
      collapse = "\n"
    )
    return(.ret)
  } else if (.rxIsPossibleBinaryOperator(x[[1]])) {
    if (length(x) == 3) {
      return(.rxToNonmemHandleBinaryOperator(x, ui))
    } else {
      ## Unary Operators
      return(paste(
        as.character(x[[1]]),
        .rxToNonmem(x[[2]], ui = ui)
      ))
    }
  } else if (identical(x[[1]], quote(`if`))) {
    return(.rxToNonmemHandleIfExpressions(x, ui))
  } else if (.rxIsLogicalOperator(x[[1]]) || identical(x[[1]], quote(`!`))) {
    # a logical expression used as a number
    return(.rxToNonmemLogicalIndicator(x, ui))
  } else if (.rxIsAssignmentOperator(x[[1]])) {
    return(.rxToNonmemHandleAssignmentOperator(x, ui))
  } else if (identical(x[[1]], quote(`[`))) {
    .type <- toupper(as.character(x[[2]]))
    if (any(.type == c("THETA", "ETA"))) {
      stop("'THETA'/'ETA' not supported by babelmixr2", call. = FALSE)
    }
  } else if (identical(x[[1]], quote(`log1pmx`))) {
    if (length(x == 2)) {
      .a <- .rxToNonmem(x[[2]], ui = ui)
      return(paste0("(DLOG(1+", .a, ")-(", .a, "))"))
    } else {
      stop("'log1pmx' only takes 1 argument", call. = FALSE)
    }
  } else if (
    (identical(x[[1]], quote(`pnorm`))) |
      (identical(x[[1]], quote(`normcdf`))) |
      (identical(x[[1]], quote(`phi`)))
  ) {
    if (length(x) == 4) {
      .q <- .rxToNonmem(x[[2]], ui = ui)
      .mean <- .rxToNonmem(x[[3]], ui = ui)
      .sd <- .rxToNonmem(x[[4]], ui = ui)
      return(paste0("PHI(((", .q, ")-(", .mean, "))/(", .sd, "))"))
    } else if (length(x) == 3) {
      .q <- .rxToNonmem(x[[2]], ui = ui)
      .mean <- .rxToNonmem(x[[3]], ui = ui)
      return(paste0("PHI(((", .q, ")-(", .mean, ")))"))
    } else if (length(x) == 2) {
      .q <- .rxToNonmem(x[[2]], ui = ui)
      return(paste0("PHI(", .q, ")"))
    } else {
      stop("'pnorm' can only take 1-3 arguments", call. = FALSE)
    }
  } else {
    # handle single function translations
    if (length(x[[1]]) == 1) {
      .x1 <- as.character(x[[1]])
      .xc <- .rxNMsingle[[.x1]]
      if (!is.null(.xc)) {
        if (length(x) == 2) {
          if (.x1 %in% .rxNMprotectZero) {
            .expr <- .rxProtectPlusZero(x[[2]], ui = ui, one = FALSE)
          } else if (.x1 %in% .rxNmProtectZeroP1) {
            .expr <- .rxProtectPlusZero(x[[2]], ui = ui, one = TRUE)
          } else {
            .expr <- .rxToNonmem(x[[2]], ui = ui)
          }
          .ret <- paste0(
            .xc[1],
            .expr,
            .xc[2]
          )
          if (.ret == "DEXP(1)") {
            return("2.718281828459045090796")
          }
          return(.ret)
        } else {
          stop(sprintf("'%s' only accepts 1 argument", .x1), call. = FALSE)
        }
      }
    }
    # There are no identical functions from nlmixr2 to NONMEM.
    .ret0 <- c(list(as.character(x[[1]])), lapply(x[-1], .rxToNonmem, ui = ui))
    .fun <- paste(.ret0[[1]])
    .ret0 <- .ret0[-1]
    .ret <- paste0("(", paste(unlist(.ret0), collapse = ","), ")")
    if (any(.fun == c("cmt", "dvid"))) {
      return("")
    } else if (any(.fun == c("max", "min"))) {
      .ret0 <- unlist(.ret0)
      .ret <- paste0(toupper(.fun), "(", paste(.ret0, collapse = ","), ")")
    } else if (.fun == "sum") {
      .ret <- paste0("(", paste(paste0("(", unlist(.ret0), ")"), collapse = "+"), ")")
    } else if (.fun == "prod") {
      .ret <- paste0("(", paste(paste0("(", unlist(.ret0), ")"), collapse = "*"), ")")
    } else if (.fun == "probitInv") {
      ##erf <- function(x) 2 * pnorm(x * sqrt(2)) - 1 (probitInv=pnorm)
      if (length(.ret0) == 1) {
        .ret <- paste0("PHI(", unlist(.ret0)[1], ")")
      } else if (length(.ret0) == 2) {
        .ret0 <- unlist(.ret0)
        .p <- paste0("PHI(", .ret0[1], ")")
        ## return (high-low)*p+low;
        .low <- paste(.ret0[2])
        if (regexpr("^-?[0-9]+$", .low) != -1) {
          .low <- paste0(.low, ".0")
        }
        .ret <- paste0(
          "(1.0-(",
          .low,
          "))*(",
          .p,
          ")+(",
          .low,
          ")"
        )
      } else if (length(.ret0) == 3) {
        .ret0 <- unlist(.ret0)
        .low <- paste(.ret0[2])
        if (regexpr("^-?[0-9]+$", .low) != -1) {
          .low <- paste0(.low, ".0")
        }
        .hi <- paste(.ret0[3])
        if (regexpr("^-?[0-9]+$", .hi) != -1) {
          .hi <- paste0(.hi, ".0")
        }
        .p <- paste0("PHI(", .ret0[1], ")")
        .ret <- paste0(
          "((",
          .hi,
          ")-(",
          .low,
          "))*(",
          .p,
          ")+(",
          .low,
          ")"
        )
      } else {
        stop("'probitInv' requires 1-3 arguments", call. = FALSE)
      }
    } else if (.fun == "probit") {
      ##erfinv <- function (x) qnorm((1 + x)/2)/sqrt(2) (probit=qnorm )
      stop("probit not supported in nonmem (though probitInv is supported)")
    } else if (.fun == "logit") {
      if (length(.ret0) == 1) {
        .ret <- paste0("-DLOG(1/(", unlist(.ret0), ")-1)")
      } else if (length(.ret0) == 2) {
        .ret0 <- unlist(.ret0)
        .low <- paste(.ret0[2])
        if (regexpr("^-?[0-9]+$", .low) != -1) {
          .low <- paste0(.low, ".0")
        }
        .p <- paste0(
          "((",
          .ret0[1],
          ")-(",
          .low,
          "))/(1.0-",
          "(",
          .low,
          "))"
        )
        .ret <- paste0("-DLOG(1/(", .p, ")-1)")
      } else if (length(.ret0) == 3) {
        .ret0 <- unlist(.ret0)
        .low <- paste(.ret0[2])
        if (regexpr("^-?[0-9]+$", .low) != -1) {
          .low <- paste0(.low, ".0")
        }
        .hi <- paste(.ret0[3])
        if (regexpr("^-?[0-9]+$", .hi) != -1) {
          .hi <- paste0(.hi, ".0")
        }
        ## (x-low)/(high-low)
        .p <- paste0(
          "((",
          .ret0[1],
          ")-(",
          .low,
          "))/((",
          .hi,
          ")-(",
          .low,
          "))"
        )
        .ret <- paste0("-DLOG(1/(", .p, ")-1)")
      } else {
        stop("'logit' requires 1-3 arguments", call. = FALSE)
      }
    } else if (any(.fun == c("expit", "invLogit", "logitInv"))) {
      if (length(.ret0) == 1) {
        .ret <- .rxToNonmemExpitP(x[[2]], unlist(.ret0)[1])
      } else if (length(.ret0) == 2) {
        .ret0 <- unlist(.ret0)
        .low <- paste(.ret0[2])
        if (regexpr("^-?[0-9]+$", .low) != -1) {
          .low <- paste0(.low, ".0")
        }
        .p <- .rxToNonmemExpitP(x[[2]], .ret0[1])
        ## return (high-low)*p+low;
        .ret <- paste0(
          "(1.0-(",
          .low,
          "))*(",
          .p,
          ")+(",
          .low,
          ")"
        )
      } else if (length(.ret0) == 3) {
        .ret0 <- unlist(.ret0)
        .p <- .rxToNonmemExpitP(x[[2]], .ret0[1])
        .low <- paste(.ret0[2])
        if (regexpr("^-?[0-9]+$", .low) != -1) {
          .low <- paste0(.low, ".0")
        }
        .hi <- paste(.ret0[3])
        if (regexpr("^-?[0-9]+$", .hi) != -1) {
          .hi <- paste0(.hi, ".0")
        }
        .ret <- paste0(
          "((",
          .hi,
          ")-(",
          .low,
          "))*(",
          .p,
          ")+(",
          .low,
          ")"
        )
      } else {
        stop("'expit' requires 1-3 arguments", call. = FALSE)
      }
    } else {
      stop(sprintf(gettext("function '%s' is not supported in NONMEM<->nlmixr"), .fun), call. = FALSE)
    }
  }
}

.rxIsAssignmentOperator <- function(expr) {
  identical(expr, quote(`=`)) ||
    identical(expr, quote(`<-`)) ||
    identical(expr, quote(`~`))
}

.rxToNonmem <- function(x, ui) {
  if (is.name(x) || is.atomic(x)) {
    .rxToNonmemHandleNamesOrAtomic(x, ui)
  } else if (is.call(x)) {
    .rxToNonmemHandleCall(x, ui)
  } else {
    stop("unrecognized model part")
  }
}

#' Convert RxODE syntax to NONMEM syntax
#'
#' @param x Expression
#' @param ui rxode2 ui
#' @return NONMEM syntax
#' @author Matthew Fidler
#' @export
rxToNonmem <- function(x, ui) {
  ui <- rxode2::assertRxUi(ui)
  ui <- rxode2::rxUiDecompress(ui)
  if (is(substitute(x), "character")) {
    force(x)
  } else if (is(substitute(x), "{")) {
    x <- deparse1(substitute(x))
    if (x[1] == "{") {
      x <- x[-1]
      x <- x[-length(x)]
    }
    x <- paste(x, collapse = "\n")
  } else {
    .xc <- as.character(substitute(x))
    x <- substitute(x)
    if (length(.xc == 1)) {
      .found <- FALSE
      .frames <- seq_len(sys.nframe())
      .frames <- .frames[.frames != 0]
      for (.f in .frames) {
        .env <- parent.frame(.f)
        if (exists(.xc, envir = .env)) {
          .val2 <- try(get(.xc, envir = .env), silent = TRUE)
          if (inherits(.val2, "character")) {
            .val2 <- eval(parse(text = paste0("quote({", .val2, "})")))
            return(.rxToNonmem(.val2, ui = ui))
          } else if (inherits(.val2, "numeric") || inherits(.val2, "integer")) {
            return(sprintf("%s", .val2))
          }
        }
      }
    } else {
      stop("too many lines to parse")
    }
    return(.rxToNonmem(x, ui = ui))
  }
  return(.rxToNonmem(eval(parse(text = paste0("quote({", x, "})"))), ui = ui))
}
