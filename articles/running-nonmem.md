# Running NONMEM with nlmixr2

``` r

library(babelmixr2)
```

## Step 0: What do you need to do to have `nlmixr2` run `NONMEM` from a nlmixr2 model

To use `NONMEM` in nlmixr, you do not need to change your data or your
`nlmixr2` dataset. `babelmixr2` will do the heavy lifting here.

You do need to setup how to run `NONMEM`. For many cases this is easy;
You simply have to figure out the command to run `NONMEM` (it is often
useful to use the full command path). You can set it in
`options("babelmixr2.nonmem"="nmfe743")` or use
`nonmemControl(runCommand="nmfe743")`. I prefer the
[`options()`](https://rdrr.io/r/base/options.html) method since you only
need to set it once. This could also be a function if you prefer (but I
will not cover using the function here).

## Step 1: Run a `nlmixr2` in NONMEM

Lets take the classic warfarin example to start the comparison.

The model we use in the `nlmixr2` vignettes is:

``` r

library(babelmixr2)
pk.turnover.emax3 <- function() {
  ini({
    tktr <- log(1)
    tka <- log(1)
    tcl <- log(0.1)
    tv <- log(10)
    ##
    eta.ktr ~ 1
    eta.ka ~ 1
    eta.cl ~ 2
    eta.v ~ 1
    prop.err <- 0.1
    pkadd.err <- 0.1
    ##
    temax <- logit(0.8)
    tec50 <- log(0.5)
    tkout <- log(0.05)
    te0 <- log(100)
    ##
    eta.emax ~ .5
    eta.ec50  ~ .5
    eta.kout ~ .5
    eta.e0 ~ .5
    ##
    pdadd.err <- 10
  })
  model({
    ktr <- exp(tktr + eta.ktr)
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    emax = expit(temax+eta.emax)
    ec50 =  exp(tec50 + eta.ec50)
    kout = exp(tkout + eta.kout)
    e0 = exp(te0 + eta.e0)
    ##
    DCP = center/v
    PD=1-emax*DCP/(ec50+DCP)
    ##
    effect(0) = e0
    kin = e0*kout
    ##
    d/dt(depot) = -ktr * depot
    d/dt(gut) =  ktr * depot -ka * gut
    d/dt(center) =  ka * gut - cl / v * center
    d/dt(effect) = kin*PD -kout*effect
    ##
    cp = center / v
    cp ~ prop(prop.err) + add(pkadd.err)
    effect ~ add(pdadd.err) | pca
  })
}
```

Now you can run the `nlmixr2` model using `NONMEM` you simply can run it
directly:

``` r

try(nlmixr(pk.turnover.emax3, nlmixr2data::warfarin, "nonmem",
           nonmemControl(readRounding=FALSE, modelName="pk.turnover.emax3")),
    silent=TRUE)
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> 
#> 
#>  WARNINGS AND ERRORS (IF ANY) FOR PROBLEM    1
#> 
#>  (WARNING  2) NM-TRAN INFERS THAT THE DATA ARE POPULATION.
#> 
#> 
#> 0MINIMIZATION TERMINATED
#>  DUE TO ROUNDING ERRORS (ERROR=134)
#>  NO. OF FUNCTION EVALUATIONS USED:     1088
#>  NO. OF SIG. DIGITS UNREPORTABLE
#> 0PARAMETER ESTIMATE IS NEAR ITS BOUNDARY
#> 
#> nonmem model: 'pk.turnover.emax3-nonmem/pk.turnover.emax3.nmctl'
#> → terminated with rounding errors, can force nlmixr2/rxode2 to read with nonmemControl(readRounding=TRUE)
```

That this is the same way you would run an ordinary `nlmixr2` model, but
it is simply a new estimation method `"nonmem"` with a new controller
([`nonmemControl()`](https://nlmixr2.github.io/babelmixr2/reference/nonmemControl.md))
to setup options for estimation.

A few options in the
[`nonmemControl()`](https://nlmixr2.github.io/babelmixr2/reference/nonmemControl.md)
here is `modelName` which helps control the output directory of `NONMEM`
(if not specified `babelmixr2` tries to guess based on the model name
based on the input).

If you try this yourself, you see that `NONMEM` fails with rounding
errors. You could do the standard approach of changing `sigdig`, `sigl`,
`tol` etc, to get a successful `NONMEM` model convergence, of course
that is supported. But with `babelmixr2` you can *do more*.

## Optional Step 2: Recover a failed NONMEM run

One of the other approaches is to **ignore** the rounding errors that
have occurred and read into `nlmixr2` anyway:

``` r

# Can still load the model to get information (possibly pipe) and create a new model
f <- nlmixr(pk.turnover.emax3, nlmixr2data::warfarin, "nonmem",
            nonmemControl(readRounding=TRUE, modelName="pk.turnover.emax3"))
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> → finding duplicate expressions in EBE model...
#> [====|====|====|====|====|====|====|====|====|====] 0:00:00
#> → compiling EBE model...
#> ✔ done
#> rxode2 5.1.8.9000 using 2 threads (see ?getRxThreads)
#>   no cache: create with `rxCreateCache()`
#> → Calculating residuals/tables
#> ✔ done
#> → compress origData in nlmixr2 object, save 27816
#> → compress parHistData in nlmixr2 object, save 5040
```

You may see more work happening than you expected to need for an already
completed model. When reading in a NONMEM model, `babelmixr2` grabs:

- `NONMEM`’s objective function value
- `NONMEM`’s covariance (if available)
- `NONMEM`’s optimization history
- `NONMEM`’s final parameter estimates (including the ETAs)
- `NONMEM`’s `PRED` and `IPRED` values (for validation purposes)

These are used to solve the ODEs *as if they came from an nlmixr2*
optimization procedure.

This means that you can compare the `IPRED` and `PRED` values of
`nlmixr2`/`rxode2` and *know immediately* if your model validates.

This is similar to the procedure Kyle Baron advocates for validating a
NONMEM model against a `mrgsolve` model (see
<https://mrgsolve.org/blog/posts/2022-05-validate-translation/> and
<https://mrgsolve.org/blog/posts/2023-update-validation.html>),

The advantage of this method is that you need to simply write one model
to get a validated `roxde2`/`nlmixr2` model.

In this case you can see the validation when you print the fit object:

``` r

print(f)
#> ── nlmixr² nonmem ver 7.4.3 ──
#> 
#>                 OBJF      AIC      BIC Log-likelihood Condition#(Cov)
#> nonmem focei 1326.91 2252.605 2332.025      -1107.302              NA
#>              Condition#(Cor)
#> nonmem focei              NA
#> 
#> ── Time (sec $time): ──
#> 
#>             setup preprocess postprocess table compress NONMEM
#> elapsed 0.0896603      0.069       0.027 0.034    0.012 320.27
#> 
#> ── Population Parameters ($parFixed or $parFixedDf): ──
#> 
#>               Est. SE %RSE Back-transformed(95%CI) BSV(CV% or SD) Shrink(SD)%
#> tktr       6.24e-7                            1.00           86.5       59.8 
#> tka       -3.01e-6                            1.00           86.5       59.8 
#> tcl          -2.00                           0.135           28.6       1.34 
#> tv            2.05                            7.78           22.8       6.44 
#> prop.err    0.0986                          0.0986                           
#> pkadd.err    0.512                           0.512                           
#> temax         6.42                           0.998        0.00707        100 
#> tec50        0.141                            1.15           45.0       6.06 
#> tkout        -2.95                          0.0522           9.16       32.4 
#> te0           4.57                            96.6           5.24       18.1 
#> pdadd.err     3.72                            3.72                           
#>  
#>   No correlations in between subject variability (BSV) matrix
#>   Full BSV covariance ($omega) or correlation ($omegaR; diagonals=SDs) 
#>   Distribution stats (mean/skewness/kurtosis/p-value) available in $shrink 
#>   Information about run found ($runInfo):
#>    • NONMEM terminated due to rounding errors, but reading into nlmixr2/rxode2 anyway 
#>    • omega collapsed (<0.001 x initial): eta.emax 
#>    • high eta shrinkage (>=30%): eta.ktr, eta.ka, eta.emax, eta.kout 
#>   Censoring ($censInformation): No censoring
#>   Minimization message ($message):  
#>     
#> 
#>  WARNINGS AND ERRORS (IF ANY) FOR PROBLEM    1
#> 
#>  (WARNING  2) NM-TRAN INFERS THAT THE DATA ARE POPULATION.
#> 
#>     
#> 0MINIMIZATION TERMINATED
#>  DUE TO ROUNDING ERRORS (ERROR=134)
#>  NO. OF FUNCTION EVALUATIONS USED:     1088
#>  NO. OF SIG. DIGITS UNREPORTABLE
#> 0PARAMETER ESTIMATE IS NEAR ITS BOUNDARY
#> 
#>     IPRED relative difference compared to Nonmem IPRED: 0%; 95% percentile: (0%,0%); rtol=6.42e-06
#>     PRED relative difference compared to Nonmem PRED: 0%; 95% percentile: (0%,0%); rtol=6.08e-06
#>     IPRED absolute difference compared to Nonmem IPRED: 95% percentile: (2.54e-06, 0.000503); atol=7.15e-05
#>     PRED absolute difference compared to Nonmem PRED: 95% percentile: (3.79e-07,0.00311); atol=6.08e-06
#>     there are solving errors during optimization (see '$prderr')
#>     nonmem model: 'pk.turnover.emax3-nonmem/pk.turnover.emax3.nmctl' 
#> 
#> ── Fit Data (object is a modified tibble): ──
#> # A tibble: 483 × 35
#>   ID     TIME CMT      DV  PRED   RES IPRED   IRES  IWRES eta.ktr eta.ka eta.cl
#>   <fct> <dbl> <fct> <dbl> <dbl> <dbl> <dbl>  <dbl>  <dbl>   <dbl>  <dbl>  <dbl>
#> 1 1       0.5 cp      0    1.16 -1.16 0.444 -0.444 -0.864  -0.506 -0.506  0.699
#> 2 1       1   cp      1.9  3.37 -1.47 1.45   0.446  0.840  -0.506 -0.506  0.699
#> 3 1       2   cp      3.3  7.51 -4.21 3.96  -0.660 -1.03   -0.506 -0.506  0.699
#> # ℹ 480 more rows
#> # ℹ 23 more variables: eta.v <dbl>, eta.emax <dbl>, eta.ec50 <dbl>,
#> #   eta.kout <dbl>, eta.e0 <dbl>, cp <dbl>, depot <dbl>, gut <dbl>,
#> #   center <dbl>, effect <dbl>, ktr <dbl>, ka <dbl>, cl <dbl>, v <dbl>,
#> #   emax <dbl>, ec50 <dbl>, kout <dbl>, e0 <dbl>, DCP <dbl>, PD <dbl>,
#> #   kin <dbl>, tad <dbl>, dosenum <dbl>
```

Which shows the `preds` and `ipreds` match between `NONMEM` and
`nlmixr2` quite well.

## Optional Step 3: Use `nlmixr2` to help understand why `NONMEM` failed

Since it *is* a `nlmixr2` fit, you can do interesting things with this
fit that you couldn’t do in `NONMEM` or even in another translator. For
example, if you wanted to add a covariance step you can with
[`getVarCov()`](https://rdrr.io/pkg/nlme/man/getVarCov.html):

``` r

getVarCov(f)
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> [====|====|====|====|====|====|====|====|====|====] 0:00:00
#> → calculate sensitivities
#> [====|====|====|====|====|====|====|====|====|====] 0:00:00
#> → calculate ∂(f)/∂(η)
#> [====|====|====|====|====|====|====|====|====|====] 0:00:00
#> → finding duplicate expressions in inner model...
#> [====|====|====|====|====|====|====|====|====|====] 0:00:00
#> → finding duplicate expressions in EBE model...
#> [====|====|====|====|====|====|====|====|====|====] 0:00:00
#> → compiling inner model...
#> ✔ done
#> → finding duplicate expressions in FD model...
#> [====|====|====|====|====|====|====|====|====|====] 0:00:00
#> → compiling EBE model...
#> ✔ done
#> → compiling events FD model...
#> ✔ done
#> calculating covariance matrix
#> [====|====|====|====|====|====|====|====|====|====] 0:01:47
#> Warning: "r,s" not usable (S not PD: tka, tktr collinear); installed "r"
#> → compress origData in nlmixr2 object, save 27816
#> Updated original fit object f
#>                      tktr           tka           tcl            tv
#> tktr         1.123855e-01  1.145226e-01  6.854545e-03 -1.403791e-02
#> tka          1.145226e-01  1.167892e-01  6.959897e-03 -1.430635e-02
#> tcl          6.854545e-03  6.959897e-03  3.395494e-03 -1.635840e-04
#> tv          -1.403791e-02 -1.430635e-02 -1.635840e-04  3.436428e-03
#> prop.err     7.195273e-03  7.320202e-03  6.977211e-04 -1.005756e-03
#> pkadd.err   -6.396239e-02 -6.486608e-02 -4.261707e-03  7.095078e-03
#> temax        3.858947e-02  3.812122e-02 -2.499059e-03 -8.613252e-03
#> tec50       -3.682961e-03 -3.838629e-03 -1.815319e-03 -6.132792e-04
#> tkout       -3.066637e-03 -3.158654e-03 -2.092366e-04  2.344889e-04
#> te0         -5.631794e-04 -5.388053e-04 -7.908445e-05  1.314280e-04
#> pdadd.err    7.912941e-03  8.407633e-03  4.560624e-05  1.037289e-04
#> om.eta.ktr  -5.799275e-02 -6.195434e-02 -2.496589e-03  7.497784e-03
#> om.eta.ka   -4.516610e-02 -4.842795e-02 -1.771246e-03  5.827571e-03
#> om.eta.cl    4.732732e-04  4.793475e-04  4.684718e-04 -1.898399e-04
#> om.eta.v    -7.604998e-04 -7.716810e-04 -4.426158e-05  1.357213e-04
#> om.eta.emax  1.937384e-04  1.958027e-04  1.627548e-05 -3.347451e-05
#> om.eta.ec50  4.263396e-03  4.361627e-03  3.809833e-04 -6.776097e-05
#> om.eta.kout  9.752613e-05  9.569554e-05 -1.189405e-05 -3.667853e-05
#> om.eta.e0    1.655651e-05  1.377872e-05  9.917545e-06 -1.782994e-05
#>                  prop.err     pkadd.err         temax         tec50
#> tktr         7.195273e-03 -6.396239e-02  3.858947e-02 -3.682961e-03
#> tka          7.320202e-03 -6.486608e-02  3.812122e-02 -3.838629e-03
#> tcl          6.977211e-04 -4.261707e-03 -2.499059e-03 -1.815319e-03
#> tv          -1.005756e-03  7.095078e-03 -8.613252e-03 -6.132792e-04
#> prop.err     6.342778e-04 -4.726875e-03  2.527686e-04 -3.807431e-04
#> pkadd.err   -4.726875e-03  5.289804e-02 -1.206672e-02  1.531374e-03
#> temax        2.527686e-04 -1.206672e-02  2.361534e-01  1.129728e-02
#> tec50       -3.807431e-04  1.531374e-03  1.129728e-02  7.842074e-03
#> tkout       -1.586379e-04  1.477123e-03 -2.121186e-03  1.187482e-03
#> te0         -7.480615e-05 -1.517449e-04 -9.511738e-04 -4.862942e-05
#> pdadd.err    4.186096e-04 -1.226510e-02 -1.311637e-02  1.600399e-02
#> om.eta.ktr  -3.083566e-03  1.942095e-02  1.700730e-02  3.659685e-03
#> om.eta.ka   -2.278630e-03  1.364635e-02  1.503534e-02  2.695698e-03
#> om.eta.cl    4.544792e-06 -6.794018e-04  2.020260e-04  1.503893e-04
#> om.eta.v    -7.416260e-05  8.507993e-04 -1.373896e-03  9.797944e-06
#> om.eta.emax  1.881252e-05 -1.234653e-04  6.193809e-05 -1.340325e-05
#> om.eta.ec50  3.828183e-04 -4.652966e-03 -6.954150e-03 -1.173786e-03
#> om.eta.kout  1.960828e-05 -2.066860e-04  2.365022e-04  1.408277e-04
#> om.eta.e0    3.603496e-06  3.085504e-05  1.522869e-04 -6.173814e-07
#>                     tkout           te0     pdadd.err    om.eta.ktr
#> tktr        -3.066637e-03 -5.631794e-04  7.912941e-03 -5.799275e-02
#> tka         -3.158654e-03 -5.388053e-04  8.407633e-03 -6.195434e-02
#> tcl         -2.092366e-04 -7.908445e-05  4.560624e-05 -2.496589e-03
#> tv           2.344889e-04  1.314280e-04  1.037289e-04  7.497784e-03
#> prop.err    -1.586379e-04 -7.480615e-05  4.186096e-04 -3.083566e-03
#> pkadd.err    1.477123e-03 -1.517449e-04 -1.226510e-02  1.942095e-02
#> temax       -2.121186e-03 -9.511738e-04 -1.311637e-02  1.700730e-02
#> tec50        1.187482e-03 -4.862942e-05  1.600399e-02  3.659685e-03
#> tkout        6.883479e-04  3.500616e-05  2.812428e-03  2.660553e-03
#> te0          3.500616e-05  1.420403e-04 -1.807621e-04 -5.851493e-04
#> pdadd.err    2.812428e-03 -1.807621e-04  1.332108e-01 -1.224784e-02
#> om.eta.ktr   2.660553e-03 -5.851493e-04 -1.224784e-02  1.257096e-01
#> om.eta.ka    2.123786e-03 -4.821123e-04 -1.033178e-02  1.045044e-01
#> om.eta.cl   -4.717019e-05 -3.707037e-05  2.308773e-03 -6.714578e-04
#> om.eta.v     3.315836e-05 -3.359140e-05 -3.993965e-04 -4.703861e-04
#> om.eta.emax -3.350211e-06 -3.550713e-06 -1.901759e-04 -5.022444e-05
#> om.eta.ec50  7.233465e-05  6.952610e-05  1.169674e-03 -1.936150e-03
#> om.eta.kout  4.501164e-05 -3.260639e-07 -9.328941e-05  1.121181e-04
#> om.eta.e0   -1.567707e-06 -8.901239e-06 -8.412621e-05  6.110918e-05
#>                 om.eta.ka     om.eta.cl      om.eta.v   om.eta.emax
#> tktr        -4.516610e-02  4.732732e-04 -7.604998e-04  1.937384e-04
#> tka         -4.842795e-02  4.793475e-04 -7.716810e-04  1.958027e-04
#> tcl         -1.771246e-03  4.684718e-04 -4.426158e-05  1.627548e-05
#> tv           5.827571e-03 -1.898399e-04  1.357213e-04 -3.347451e-05
#> prop.err    -2.278630e-03  4.544792e-06 -7.416260e-05  1.881252e-05
#> pkadd.err    1.364635e-02 -6.794018e-04  8.507993e-04 -1.234653e-04
#> temax        1.503534e-02  2.020260e-04 -1.373896e-03  6.193809e-05
#> tec50        2.695698e-03  1.503893e-04  9.797944e-06 -1.340325e-05
#> tkout        2.123786e-03 -4.717019e-05  3.315836e-05 -3.350211e-06
#> te0         -4.821123e-04 -3.707037e-05 -3.359140e-05 -3.550713e-06
#> pdadd.err   -1.033178e-02  2.308773e-03 -3.993965e-04 -1.901759e-04
#> om.eta.ktr   1.045044e-01 -6.714578e-04 -4.703861e-04 -5.022444e-05
#> om.eta.ka    8.711749e-02 -6.429513e-04 -5.540723e-04 -3.343241e-05
#> om.eta.cl   -6.429513e-04  5.372807e-04  9.946967e-05 -3.867749e-06
#> om.eta.v    -5.540723e-04  9.946967e-05  1.799076e-04 -8.061376e-07
#> om.eta.emax -3.343241e-05 -3.867749e-06 -8.061376e-07  1.225914e-06
#> om.eta.ec50 -1.359409e-03 -1.328125e-04 -3.744321e-05  1.488216e-05
#> om.eta.kout  1.103465e-04 -1.450620e-05 -1.156543e-05  3.335389e-06
#> om.eta.e0    4.877558e-05  6.577398e-06  4.414974e-06  4.268257e-07
#>               om.eta.ec50   om.eta.kout     om.eta.e0
#> tktr         4.263396e-03  9.752613e-05  1.655651e-05
#> tka          4.361627e-03  9.569554e-05  1.377872e-05
#> tcl          3.809833e-04 -1.189405e-05  9.917545e-06
#> tv          -6.776097e-05 -3.667853e-05 -1.782994e-05
#> prop.err     3.828183e-04  1.960828e-05  3.603496e-06
#> pkadd.err   -4.652966e-03 -2.066860e-04  3.085504e-05
#> temax       -6.954150e-03  2.365022e-04  1.522869e-04
#> tec50       -1.173786e-03  1.408277e-04 -6.173814e-07
#> tkout        7.233465e-05  4.501164e-05 -1.567707e-06
#> te0          6.952610e-05 -3.260639e-07 -8.901239e-06
#> pdadd.err    1.169674e-03 -9.328941e-05 -8.412621e-05
#> om.eta.ktr  -1.936150e-03  1.121181e-04  6.110918e-05
#> om.eta.ka   -1.359409e-03  1.103465e-04  4.877558e-05
#> om.eta.cl   -1.328125e-04 -1.450620e-05  6.577398e-06
#> om.eta.v    -3.744321e-05 -1.156543e-05  4.414974e-06
#> om.eta.emax  1.488216e-05  3.335389e-06  4.268257e-07
#> om.eta.ec50  2.132592e-03  5.266516e-05 -1.036127e-05
#> om.eta.kout  5.266516e-05  2.225324e-05  4.027743e-07
#> om.eta.e0   -1.036127e-05  4.027743e-07  1.018302e-06
```

`nlmixr2` is more generous in what constitutes a covariance step. The
`r,s` covariance matrix is the “most” successful covariance step for
`focei`, but the system will fall back to other methods if necessary.

While this covariance matrix is not `r,s`, and should be regarded with
caution, it can still give us some clues on why this things are not
working in `NONMEM`.

When examining the fit, you can see the shrinkage is high for `temax`,
`tktr` and `tka`, so they could be dropped, making things more likely to
converge in `NONMEM`.

## Optional Step 4: Use model piping to get a successful NONMEM run

If we use model piping to remove the parameters, the new run will start
at the last model’s best estimates (saving a bunch of model development
time).

In this case, I specify the output directory `pk.turnover.emax4` with
the control and get the following:

``` r

f2 <- f %>% model(ktr <- exp(tktr)) %>%
  model(ka <- exp(tka)) %>%
  model(emax = expit(temax)) %>%
  nlmixr(data=nlmixr2data::warfarin, est="nonmem",
         control=nonmemControl(readRounding=FALSE,
                               modelName="pk.turnover.emax4"))
#> ! remove between subject variability `eta.ktr`
#> ! remove between subject variability `eta.ka`
#> ! remove between subject variability `eta.emax`
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> → finding duplicate expressions in EBE model...
#> [====|====|====|====|====|====|====|====|====|====
#> ] 0:00:00
#> → compiling EBE model...
#> ✔ done
#> → Calculating residuals/tables
#> ✔ done
#> → compress origData in nlmixr2 object, save 27816
#> → compress parHistData in nlmixr2 object, save 7528
```

You can see the `NONMEM` run is now successful and validates against the
`rxode2` model below:

``` r

f2
```

``` math
\begin{align*}
{ktr} & = \exp\left({tktr}\right) \\
{ka} & = \exp\left({tka}\right) \\
{cl} & = \exp\left({tcl}+{eta.cl}\right) \\
{v} & = \exp\left({tv}+{eta.v}\right) \\
{emax} & = expit({temax}, {0}, {1}) \\
{ec50} & = \exp\left({tec50}+{eta.ec50}\right) \\
{kout} & = \exp\left({tkout}+{eta.kout}\right) \\
{e0} & = \exp\left({te0}+{eta.e0}\right) \\
{DCP} & = \frac{{center}}{{v}} \\
{PD} & = {1}-\frac{{emax} {\times} {DCP}}{\left({ec50}+{DCP}\right)} \\
effect({0}) & = {e0} \\
{kin} & = {e0} {\times} {kout} \\
\frac{d \: depot}{dt} & = -{ktr} {\times} {depot} \\
\frac{d \: gut}{dt} & = {ktr} {\times} {depot}-{ka} {\times} {gut} \\
\frac{d \: center}{dt} & = {ka} {\times} {gut}-\frac{{cl}}{{v}} {\times} {center} \\
\frac{d \: effect}{dt} & = {kin} {\times} {PD}-{kout} {\times} {effect} \\
{cp} & = \frac{{center}}{{v}} \\
{cp} & \sim prop({prop.err})+add({pkadd.err}) \\
{effect} & \sim add({pdadd.err}){\lor}{pca}
\end{align*}
```

One thing to emphasize: unlike other translators, you will know
immediately if the translation is off because the model will not
validate. Hence you can start this process with confidence - you will
know immediately if something is wrong.

This is related to [converting NONMEM to a nlmixr2
fit](https://nlmixr2.github.io/nonmem2rx/articles/convert-nlmixr2.html).

Since it is a `nlmixr2` object it would be easy to perform a VPC too
(the same is true for NONMEM models):

``` r

v1s <- vpcPlot(f2, show=list(obs_dv=TRUE), scales="free_y") +
  ylab("Warfarin Cp [mg/L] or PCA") +
  xlab("Time [h]")
#> Warning in filter_dv(obs, verbose): No software packages matched for filtering values, not filtering.
#>  Object class: other, data.frame
#>  Available filters: phoenix, nonmem
#> Warning in filter_dv(sim, verbose): No software packages matched for filtering values, not filtering.
#>  Object class: other, nlmixr2vpcSim, data.frame
#>  Available filters: phoenix, nonmem

v2s <- vpcPlot(f2, show=list(obs_dv=TRUE), pred_corr = TRUE, scales="free_y") +
  ylab("Prediction Corrected Warfarin Cp [mg/L] or PCA") +
  xlab("Time [h]")
#> Warning in filter_dv(obs, verbose): No software packages matched for filtering values, not filtering.
#>  Object class: other, data.frame
#>  Available filters: phoenix, nonmem
#> Warning in filter_dv(obs, verbose): No software packages matched for filtering values, not filtering.
#>  Object class: other, nlmixr2vpcSim, data.frame
#>  Available filters: phoenix, nonmem


library()

v1s
```

![](running-nonmem_files/figure-html/unnamed-chunk-2-1.png)

``` r


v2s
```

![](running-nonmem_files/figure-html/unnamed-chunk-2-2.png)
