# MaxEnt quirks

By default, `MaxEnt` uses a C++ translation (in `src/`) of the MaxEnt Java software, version 3.4.4. 
With `fix=FALSE`, the translation reproduces what the Java software does, including things that look like mistakes or 
that are questionable. These are listed here. Most mistakes are corrected with `fix=TRUE`, the default. The Java software is used with `java=TRUE`. The numbers are used in the 
source code: search for "QUIRK 1", etc. The Java files are in `density/` in the MaxEnt source code.

Most models stop at the maximum number of iterations, or because the loss changes little, and not at the 
exact optimum. The result thus depends on the path taken, and even a correct change to the fitting 
algorithm (1, 2, 3) changes the predictions a little.


## What is fixed

`fix=TRUE` makes the corrections listed in `.mx_fixes`, at the top of `R/maxent_cpp.R`. Change that line to change the selection. 
It is also possible to select them by number, for example `fix=c(1, 4)`.

| quirk | | with `fix=TRUE` | effect on predictions |
|---|---|---|---|
| 1 | wrong step | yes | up to 0.044 (0.003 or less on average) |
| 2 | not converged | yes | up to 0.10 (0.007 or less on average) |
| 3 | old values used to select the next feature | no, a deliberate shortcut. Use `fix=c(..., 3)` | up to 0.063 |
| 4 | `>` or `>=` for thresholds | yes | only for values that are exactly on a threshold |
| 5 | a zero changes the knots | yes | none in the example data; 0.10 with data made to show it |
| 6 | single precision | yes | less than 0.0000001 |
| 7 | minimum standard deviation for hinge only | no, a choice, and it is not clear what is better | |
| 8 | duplicate presences | no, a choice. Use `fix=c(..., 8)` | none without duplicates; 0.19 in an example with them |
| 9 | -1 is missing | yes | none. It affects thresholds and AUC, but it is very unlikely |
| 10 | maximum AUC truncated | yes | none |
| 11 | a single permutation | no, a choice | none |
| 12 | wrong binomial probabilities | yes | none |
| 13 | 0.75 or .075 | yes | none |
| 14 | rounded results | yes | none |
| 15 | permutation importance and output format | no, it makes little difference | none |
| 16, 19 | rounding noise and ties | yes | none, but the threshold values and areas change |
| 17 | ignored `predict` arguments | yes | only if these arguments are used |
| 18 | cumulative output | yes | only for this output |
| 20 | contributions of polyhedral features | yes | none |
| 21 | random values with `allowpartialdata` | yes | only for this argument |
| 22 | hinge features with `debiasaverages` | yes | only for this argument |
| 23 | the prior is used twice | never copied | only for this argument |

The effects are the largest differences for nine data sets (mostly subsets of the Bradypus data), compared with `fix=FALSE`. 
With all of `fix=TRUE` predictions changed by up to 0.10 (0.007 or less on average).

With only 1, a model is not necessarily closer to the exact solution after 500 iterations: the largest difference was between 0.0000 and 0.0865 
with the correction, and between 0.0001 and 0.0998 without it. If the models are allowed to converge, the results with and without the 
correction are almost the same (differences up to 0.003). Convergence (2) is thus the more important issue.


## Most important

**1. The wrong step for features that are not yet used.** 
`Sequential.java`, `deriv`; `src/maxent_fit.cpp`, `Model::deriv`.
If the coefficient of a feature is zero, the regularization has the wrong sign. The step for these features is
therefore too large (or in the wrong direction). Bad steps are rejected because the loss is checked, so the 
solution is still valid, but it takes another path. It should be:

```
if (d + b < 0) return d + b;
if (d - b > 0) return d - b;
return 0;
```

In tests this changed predictions by up to about 0.05. *Fixed with `fix=TRUE`*.

**2. Models are often not converged.** 
`Sequential.java`, `terminationTest`; `src/maxent_fit.cpp`.
The default maximum of 500 iterations is often reached before convergence. In addition, the loss is compared with 
the loss of 20 iterations ago, whereas the documentation says that `convergencethreshold` is the change per iteration. 
In two of the five models tested the maximum was reached before convergence, and more iterations (1020 and 740) changed 
predictions by up to 0.10 and 0.06. A stricter threshold (1e-9) changed predictions by up to another 0.03.
Comparing the change per iteration, as documented, would make models stop earlier, which is worse. With `fix=TRUE` there are up to 10000 iterations, and 
the threshold is 0.000001 (for 20 iterations), unless these are set with `args`. That is still fast: 1.7 instead of 0.7 seconds for 
the largest data set with real data, and 2.3 instead of 1 second with 10,000 background points. The remaining difference with the exact solution was up to 0.02.

**9. A linear predictor of exactly -1 is treated as missing data.** 
`FeaturedSpace.java`; `src/maxent_fit.cpp`. It is unlikely, but such a record is ignored when computing the densities.

**17. `predict` ignores three arguments.** 
`mebridge.java`; `R/maxent_cpp.R`, `.mx_predict_args`.
`extrapolate`, `minclamping` and `fadebyclamping` have no effect in Java because they are read before the arguments 
are set. *This is slightly different in C++*: they also have no effect, but there is a warning. They work 
with `fix=TRUE`, and are then the same as in the Java projection program (`density.Project`), except for small rounding differences.

**18. `predict` with `outputformat=cumulative` does not work.** 
`R/maxent_cpp.R`, `.mx_predict_args`. Java returns -9999 for all records. *Not copied*: with C++ this is an error. 
It works with `fix=TRUE`. The values are based on all background points; Java's projection program interpolates in the omission table (differences up to 0.13, on a scale of 0 to 100).


## Fitting

**3. Selecting the next feature uses old values.** 
`Sequential.java`; `src/maxent_fit.cpp`. The expectations are updated for all features every 20 iterations, and in between 
for the features that looked best. It is a shortcut for speed, but the best feature is not always selected.

**4. Threshold features use `>` when fitting but `>=` when predicting.** 
`src/maxent_features.cpp`, `src/maxent_predict.cpp`. Thresholds are halfway between two observed values, so this only matters
for new data that are exactly on a threshold.

**5. The distance between knots is estimated from the number of digits.** 
`src/maxent_features.cpp`, `precision`. Values that are close to each other do not get their own knot. What is close is derived
from the number of significant digits of the values. A single zero in the data makes that distance zero, 
such that all distinct values get a knot. The number of hinge and threshold features thus depends on how the data were rounded, 
and on whether there is a zero.

**7. Minimum standard deviation for hinge features only.** 
`HingeFeatureGenerator.java`; `src/maxent_features.cpp`. The standard deviation, used for regularization, 
is at least `max/sqrt(n)` for hinge features. There is no such minimum for the other feature types.

**8. Duplicate presences.** 
`src/maxent_features.cpp`. With `addsamplestobackground`, a presence is added to the background if there is no background record with 
the same data. Presences are not compared with each other, so if several presences have the same data, all of them are added.


**20. The contribution of polyhedral features is ignored.** 
`Runner.java`, `determineContributions`; `src/maxent_fit.cpp`, `Model::contributions`. The names of these features end with `^p`. That is not 
removed to get the name of the variable, so that their contribution is not included in the percent contribution of any variable. 
Note that a polyhedral feature is `(x - x^2) / 4`, a combination of the linear and quadratic features.

**21. Missing values are replaced by random values.** 
`Runner.java`, `featuresWithSamples`; `src/maxent_features.cpp`, `Data::fillMissing`. With `allowpartialdata`, a presence record with missing values 
gets values from other, randomly selected, presence records when it is added to the background. These values are then also used for the averages of the features, for the thresholds, etc., 
as if they had been observed. With `fix=TRUE`, missing values are ignored, and only complete records are added to the background. 
Without `addsamplestobackground` nothing is replaced, but Java stops with an error when it computes the permutation importance. *Not copied*: C++ uses the complete records for that.
With replicates or test data, the random values are not the same as in Java.

**22. The standard deviation of hinge features with `debiasaverages`.** 
`HingeFeatureGenerator.java`; `src/maxent_features.cpp`, `Generator::initialize`. With weights `w`, the sum of `w^2 x` is needed, but the sum of `w x` is used.

**23. A prior distribution is used twice.** 
`FeaturedSpace.java`, `getDensity`. With `priordistribution` or `biasisbayesianprior` the density is multiplied with the prior in 
`setDensity` and again when it is used to compute the size of the steps, and the expectations of hinge and threshold features. 
In an example, predictions changed by up to 0.19 without, and 0.92 with hinge features, compared to `factorbiasout`. It should be the same model. 
The parts that would use the prior in the predictions are not finished. *Not copied*: with C++ these are the same as `factorbiasout`.


## Prediction

**6. Single precision.** 
`Project.java`; `src/maxent_predict.cpp`. Predictor values and predictions are single precision (about 7 digits), 
whereas model fitting uses double precision.


## Evaluation

**10. The maximum AUC is truncated.** 
`FeaturedSpace.java`; `src/maxent_evaluate.cpp`. `aucmax2` is an integer, so that decimals are lost at each step.

**11. Permutation importance is based on a single permutation.** 
`PermutationImportance.java`; `src/maxent_evaluate.cpp`. The random seed is always 11111, so the result is reproducible, but there is no 
indication of how variable it is. It uses the background without the added presences, unlike the training AUC.

**12. The normal distribution is wrong for very small values.** 
`Runner.java`, `cPhi`; `src/maxent_evaluate.cpp`. It returns 0 if x <= -17, where it should be 1. This is used for the 
p-values of the binomial tests, with test data.

**13. A typing error in the cumulative levels.** 
`Runner.java`; `src/maxent_evaluate.cpp`. In .025, .05, 0.75, .1, .2 the 0.75 was probably meant to be .075. 
It affects which lines are written to the omission file.

**14. Rounding.** 
`src/maxent_rcpp.cpp`, `R/maxent_cpp.R`. Results have four decimals (or fewer digits for large numbers). With replicates, 
the averages are averages of the rounded values.

**15. Permutation importance ignores the output format.** 
`src/maxent_rcpp.cpp`. It always uses clamped, cloglog output. That makes little difference, as AUC only uses ranks.

**16. Thresholds depend on rounding noise.** 
`src/maxent_evaluate.cpp`. If a presence and a background record have the same data, their predictions should be the same, 
but they can differ in the last digit because they are computed in a different way. Whether a record is above or below a threshold can then change. 
The threshold values and areas in the results are therefore the only results that regularly 
differ between Java and C++. Java has the same problem: if its built-in `exp` and `log` are replaced by 
its other versions, a similar number of the threshold results change. 
With `fix=TRUE` they are computed in the same way.

**19. Ties in the omission table.** 
`src/maxent_evaluate.cpp`. If a predicted value occurs more than once, the cumulative value in the omission table only includes the first of 
these records, whereas the cumulative values of the background predictions include all.


## Differences between Java and C++

- Java gets the data via csv files, with 15 significant digits. C++ gets the exact values.
- With `randomseed`, or with bootstrap or subsample replicates, Java uses the clock as random seed. C++ uses the random number generator of R, 
such that `set.seed` makes the results reproducible.
- The html report is simpler, but the csv and lambdas files have the same names and contents.
- With `factorbiasout`, `debiasaverages` and `priordistribution` the bias is an argument of `MaxEnt` (`biasfile` or `bias`), and not a file name. Java ignores the bias, with a warning, 
if there are values that are zero or negative; with C++ that is an error. These arguments cannot be used with `java=TRUE`, as Java can only use a bias if all data are in raster files. 
- These arguments are only supported with `java=TRUE`, and otherwise give an error: 
`writeplotdata`, `applythresholdrule`, `perspeciesresults`, `nceas`, `appendtoresultsfile`, `printversion`, `togglespeciesselected`, and those that set input and output files 
(use the arguments of `MaxEnt`). `testsamplesfile` cannot be combined with replicates.
- `manualreplicates` is not supported. In Java it means that the species file has the presence records for each replicate, with names such as "species_0", "species_1". 
In R there is only one set of presence records. 
- Variable names cannot have the characters ``* = < ' ` ,`` or contain `^2` or `^p`, or end with `__rev`, because these have a meaning in the lambdas file.
- Not a difference, but unexpected: a factor that is also listed in `togglelayertype` becomes continuous again.
