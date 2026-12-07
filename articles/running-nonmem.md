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
#> elapsed 0.1261577      0.091       0.029 0.044    0.016 320.27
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
#> [====|====|====|====|====|====|====|====|====|====] 0:02:21
#> Warning: "r,s" not usable (sandwich doubtful); installed "r"
#> → compress origData in nlmixr2 object, save 27816
#> Updated original fit object f
#>                      tktr           tka           tcl            tv
#> tktr         1.127012e-01  1.141343e-01  6.999634e-03 -1.399409e-02
#> tka          1.141343e-01  1.156542e-01  7.051172e-03 -1.417164e-02
#> tcl          6.999634e-03  7.051172e-03  3.404178e-03 -1.790777e-04
#> tv          -1.399409e-02 -1.417164e-02 -1.790777e-04  3.414588e-03
#> prop.err     7.332856e-03  7.409759e-03  7.165329e-04 -1.015744e-03
#> pkadd.err   -6.479675e-02 -6.533949e-02 -4.395784e-03  7.133435e-03
#> temax        4.425811e-02  4.396072e-02 -5.381830e-04 -8.307311e-03
#> tec50       -2.539566e-03 -2.582614e-03 -1.534877e-03 -6.362829e-04
#> tkout       -2.874551e-03 -2.932396e-03 -1.894288e-04  2.111826e-04
#> te0         -5.919378e-04 -5.690936e-04 -8.362836e-05  1.304154e-04
#> pdadd.err    1.077692e-02  1.116422e-02  3.580118e-04 -3.462785e-04
#> om.eta.ktr  -4.678380e-02 -4.963603e-02 -1.784107e-03  6.112064e-03
#> om.eta.ka   -3.853518e-02 -4.089737e-02 -1.489167e-03  5.070899e-03
#> om.eta.cl    4.334183e-04  4.451589e-04  4.638950e-04 -1.942581e-04
#> om.eta.v    -7.975758e-04 -7.860964e-04 -5.327747e-05  1.359649e-04
#> om.eta.emax  1.548067e-05  1.555306e-05 -2.628990e-07 -2.882634e-06
#> om.eta.ec50  4.100307e-03  4.160814e-03  3.425953e-04 -5.050670e-05
#> om.eta.kout  1.165423e-04  1.161546e-04 -5.149216e-06 -3.535899e-05
#> om.eta.e0    2.367201e-05  2.150768e-05  1.027570e-05 -1.732708e-05
#>                  prop.err     pkadd.err         temax         tec50
#> tktr         7.332856e-03 -6.479675e-02  4.425811e-02 -2.539566e-03
#> tka          7.409759e-03 -6.533949e-02  4.396072e-02 -2.582614e-03
#> tcl          7.165329e-04 -4.395784e-03 -5.381830e-04 -1.534877e-03
#> tv          -1.015744e-03  7.133435e-03 -8.307311e-03 -6.362829e-04
#> prop.err     6.542887e-04 -4.860569e-03  9.532384e-04 -2.775668e-04
#> pkadd.err   -4.860569e-03  5.377010e-02 -1.490111e-02  8.348779e-04
#> temax        9.532384e-04 -1.490111e-02  1.826760e-01  3.502280e-03
#> tec50       -2.775668e-04  8.348779e-04  3.502280e-03  6.302773e-03
#> tkout       -1.433835e-04  1.370656e-03 -3.008205e-03  1.041255e-03
#> te0         -7.732870e-05 -1.287324e-04 -8.066328e-04 -2.606768e-05
#> pdadd.err    7.637799e-04 -1.445329e-02 -2.343666e-02  1.504236e-02
#> om.eta.ktr  -2.425709e-03  1.482870e-02  5.998863e-03  1.390630e-03
#> om.eta.ka   -1.986587e-03  1.178245e-02  4.644973e-03  1.172818e-03
#> om.eta.cl    2.144014e-06 -6.671267e-04  2.320613e-04  1.717317e-04
#> om.eta.v    -8.004978e-05  8.766962e-04 -1.060269e-03 -7.049815e-07
#> om.eta.emax  1.256400e-06 -9.399867e-06  9.244392e-06  4.725120e-06
#> om.eta.ec50  3.757215e-04 -4.611452e-03 -5.734860e-03 -8.549273e-04
#> om.eta.kout  2.000885e-05 -2.044258e-04  1.730590e-05  1.136408e-04
#> om.eta.e0    4.109161e-06  2.188762e-05  1.269892e-04 -2.879677e-06
#>                     tkout           te0     pdadd.err    om.eta.ktr
#> tktr        -2.874551e-03 -5.919378e-04  1.077692e-02 -4.678380e-02
#> tka         -2.932396e-03 -5.690936e-04  1.116422e-02 -4.963603e-02
#> tcl         -1.894288e-04 -8.362836e-05  3.580118e-04 -1.784107e-03
#> tv           2.111826e-04  1.304154e-04 -3.462785e-04  6.112064e-03
#> prop.err    -1.433835e-04 -7.732870e-05  7.637799e-04 -2.425709e-03
#> pkadd.err    1.370656e-03 -1.287324e-04 -1.445329e-02  1.482870e-02
#> temax       -3.008205e-03 -8.066328e-04 -2.343666e-02  5.998863e-03
#> tec50        1.041255e-03 -2.606768e-05  1.504236e-02  1.390630e-03
#> tkout        6.724455e-04  3.548069e-05  2.836377e-03  2.057348e-03
#> te0          3.548069e-05  1.399604e-04 -2.298309e-04 -5.068651e-04
#> pdadd.err    2.836377e-03 -2.298309e-04  1.319423e-01 -1.227070e-02
#> om.eta.ktr   2.057348e-03 -5.068651e-04 -1.227070e-02  9.481883e-02
#> om.eta.ka    1.716677e-03 -3.884475e-04 -1.010222e-02  7.866241e-02
#> om.eta.cl   -4.294421e-05 -3.777008e-05  2.235790e-03 -5.911332e-04
#> om.eta.v     2.962844e-05 -2.939196e-05 -4.215093e-04 -5.701528e-04
#> om.eta.emax  3.601816e-07 -3.474865e-07  1.901798e-05 -2.664314e-06
#> om.eta.ec50  1.064723e-04  6.714845e-05  1.805095e-03 -1.306579e-03
#> om.eta.kout  3.839290e-05 -5.223629e-07  9.561331e-06  7.368214e-05
#> om.eta.e0   -1.668119e-06 -8.093315e-06 -7.523546e-05  4.904270e-05
#>                 om.eta.ka     om.eta.cl      om.eta.v   om.eta.emax
#> tktr        -3.853518e-02  4.334183e-04 -7.975758e-04  1.548067e-05
#> tka         -4.089737e-02  4.451589e-04 -7.860964e-04  1.555306e-05
#> tcl         -1.489167e-03  4.638950e-04 -5.327747e-05 -2.628990e-07
#> tv           5.070899e-03 -1.942581e-04  1.359649e-04 -2.882634e-06
#> prop.err    -1.986587e-03  2.144014e-06 -8.004978e-05  1.256400e-06
#> pkadd.err    1.178245e-02 -6.671267e-04  8.766962e-04 -9.399867e-06
#> temax        4.644973e-03  2.320613e-04 -1.060269e-03  9.244392e-06
#> tec50        1.172818e-03  1.717317e-04 -7.049815e-07  4.725120e-06
#> tkout        1.716677e-03 -4.294421e-05  2.962844e-05  3.601816e-07
#> te0         -3.884475e-04 -3.777008e-05 -2.939196e-05 -3.474865e-07
#> pdadd.err   -1.010222e-02  2.235790e-03 -4.215093e-04  1.901798e-05
#> om.eta.ktr   7.866241e-02 -5.911332e-04 -5.701528e-04 -2.664314e-06
#> om.eta.ka    6.527672e-02 -5.117817e-04 -4.960713e-04 -2.193802e-06
#> om.eta.cl   -5.117817e-04  5.413212e-04  9.471878e-05 -2.628983e-07
#> om.eta.v    -4.960713e-04  9.471878e-05  1.652705e-04 -2.828813e-07
#> om.eta.emax -2.193802e-06 -2.628983e-07 -2.828813e-07  8.493213e-09
#> om.eta.ec50 -1.012056e-03 -1.421323e-04 -4.874527e-05 -1.717091e-07
#> om.eta.kout  6.667234e-05 -8.727529e-06 -1.027293e-05  6.511060e-08
#> om.eta.e0    3.770629e-05  6.191404e-06  3.505267e-06  9.312867e-09
#>               om.eta.ec50   om.eta.kout     om.eta.e0
#> tktr         4.100307e-03  1.165423e-04  2.367201e-05
#> tka          4.160814e-03  1.161546e-04  2.150768e-05
#> tcl          3.425953e-04 -5.149216e-06  1.027570e-05
#> tv          -5.050670e-05 -3.535899e-05 -1.732708e-05
#> prop.err     3.757215e-04  2.000885e-05  4.109161e-06
#> pkadd.err   -4.611452e-03 -2.044258e-04  2.188762e-05
#> temax       -5.734860e-03  1.730590e-05  1.269892e-04
#> tec50       -8.549273e-04  1.136408e-04 -2.879677e-06
#> tkout        1.064723e-04  3.839290e-05 -1.668119e-06
#> te0          6.714845e-05 -5.223629e-07 -8.093315e-06
#> pdadd.err    1.805095e-03  9.561331e-06 -7.523546e-05
#> om.eta.ktr  -1.306579e-03  7.368214e-05  4.904270e-05
#> om.eta.ka   -1.012056e-03  6.667234e-05  3.770629e-05
#> om.eta.cl   -1.421323e-04 -8.727529e-06  6.191404e-06
#> om.eta.v    -4.874527e-05 -1.027293e-05  3.505267e-06
#> om.eta.emax -1.717091e-07  6.511060e-08  9.312867e-09
#> om.eta.ec50  2.110039e-03  4.925616e-05 -9.438168e-06
#> om.eta.kout  4.925616e-05  1.666463e-05  3.992499e-07
#> om.eta.e0   -9.438168e-06  3.992499e-07  8.633365e-07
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
