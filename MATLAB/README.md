# Procrustes cross-validation for MATLAB

This part of repository contains implementation of [Procrustes cross-validation](https://github.com/svkucheryavski/pcv) in MATLAB as a dedicated toolbox.

Last version of the toolbox (1.3.1) was released in December, 2026. It is a bug-fix release: `pcvpca` no longer limits the number of components to 30 (30 is now only the default, as in R and Python), and the help for `pcv3whsv` explains how to interpret score distances of HSV PV-set on the HO-SVD model. Version 1.3.0 (December, 2026) added PCV for three-way data, see section [Three-way data](#three-way-data) below. It also limited the number of components by the largest cross-validation segment, so manual splits with segments of different size work correctly. Version 1.2.0 (November, 2026) contained stability fixes for columns with constant values and for signs of local loadings. Version 1.1.0 (August, 2023) introduced an experimental feature — CV scope. See details about this feature in the overall [project description](https://github.com/svkucheryavski/pcv).

## Getting started

All functions for running PCV in MATLAB are combined into a dedicated Toolbox which is available from Mathworks File Exchange repository ([direct link](https://se.mathworks.com/matlabcentral/fileexchange/121468-procrustes-cross-validation)). Alternatively you can click on "Add-Ons" button in MATLAB, select "Get Add-Ons", and search "Procrustes cross-validation".

You can also download the toolbox as `.mtlbx` file from the repository and install it manually.

The Toolbox has "Getting started" tutorial, where you can see examples of code and try them. Alternatively you can download file `demo.m` from this repository, which contains a demo code based on *Corn* dataset from [the paper](https://doi.org/10.1016/j.aca.2023.341096). See comments in the code for more details.

Below you will also find a very short description of main functions:

```matlab
% for PCA/SIMCA models
Xpv = pcvpca(X, 20, true, false, {"ven", 4});

% for PCR models
Xpv = pcvpcr(X, y, 20, true, false, {"ven", 4});

% for PLS models
Xpv = pcvpls(X, y, 20, true, false, {"ven", 4});
```

Here `X` is a matrix with predictors for your calibration set (as a numerical matrix). In case of regression model you also need to provide a vector or a matrix with response values for the training set, `y`. The method generates PV-set only for predictors, the response values for calibration set and PV-set are the same.

The next parameter (shown as 20 in the examples above) is a number of principal components in case of PCA/PCR models or number of latent variables in PLS model. Number of components must be large enough, larger than the expected optimal number. In case of PCA use components which explain at least 99% of the data.

Next two parameters with logical values define if the predictors must be mean centered and/or standardized. By default `Center` is set to `true` and `Scale` is set to  `false` as in the examples above. Regardless which settings you use, the resulted PV-set will be in original units (uncentered and unstandardized), so you can compare it directly with calibration set.

Finally, the last parameter defines how to split the rows of the training set. The split is similar to cross-validation splits, as PCV is based on cross-validation resampling. This parameter can have the following values:

* A cell array with 2 values: `{"name", nseg}`. In this case `"name"` defines the way to make the split, you can select one of the following: `"loo"` for leave-one-out, `"rand"` for random splits or `"ven"` for Venetian blinds (systematic) splits. The second parameter, `nseg`, is a number of segments for splitting the rows into.

* A vector with integer numbers, e.g. `[1, 2, 3, 1, 2, 3, 1, 2, 3]`. In this case number of values in this vector must be the same as number of rows in training set. The values specify which segment a particular row will belong to. In case of the example shown here, it is assumed that you have 9 rows in the calibration set, which will be split into 3 segments. The first segment will consist of measurements from rows 1, 4 and 7.

As it is written above, from *1.1.0*, there is an additional parameter, `CVScope`, which can have one of the two values, `"global"` or `"local"`. The default value is `"global"`, if you want to try the local scope, just add this parameter when you call one of the functions, like shown below:


```matlab
% PCV for PLS models with local CV scope
Xpv = pcvpls(X, y, 20, true, false, {"ven", 4}, "local");
```

The code will be improved and extended gradually. If you found a bug please report using [issues](https://github.com/svkucheryavski/pcv/issues) or send an email.


## Three-way data

From version 1.3.0 the toolbox also implements PCV for three-way data, for example fluorescence excitation-emission matrices (EEM), where every sample is a matrix (e.g. excitation wavelengths x emission wavelengths). The calibration set is a 3D array with samples in the first mode. There are three methods:

* `pcv3wfu()` unfolds every sample to a vector and generates PV-set with PCA based PCV (full unfolding, FU).

* `pcv3wbu()` splits the array into blocks along mode 2 or mode 3 and generates PV-set for each block with PCA based PCV, using the same split of the samples (block unfolding, BU).

* `pcv3whsv()` is based on HO-SVD (Tucker2) model with components in modes 2 and 3 (HSV). Projected onto the global HO-SVD model, the PV-set gives the same scores and orthogonal distances as cross-validation of this model.

All three functions return PV-set as a 3D array of the same size as the calibration set, in the original units. Function `pcv3whsv()` can also return a structure with additional information (e.g. how the local components were matched to the global ones). Use `[]` for an argument to keep its default value:

```matlab
% full unfolding with 20 components
Xpv = pcv3wfu(X, 20, true, false, {"ven", 4});

% block unfolding along mode 2 with 10 components
Xpv = pcv3wbu(X, 2, 10, true, false, {"ven", 4});

% HO-SVD based method with 6 x 6 components
[Xpv, info] = pcv3whsv(X, [6, 6], true, "none", {"ven", 4});
```

The split parameter works the same way as for the two-way methods. All three functions also have parameter `Seed` (the last one), which makes random splits and random parts of the PV-set reproducible. See `help pcv3whsv` for all parameters.

Three practical recommendations:

* HSV PV-set is a good choice in general. For validation of PARAFAC and Tucker3 models it can be replaced with FU PV-set.

* Generate PV-set with more components than the largest model you are going to validate. A PV-set carries the sampling variation only within the subspace it was generated in.

* Score distances of HSV PV-set projected onto the HO-SVD model can be much larger than for an independent test set, also for a model of the right size. The model often has score directions where the calibration samples barely vary, and small differences between local and global models are strongly magnified there. Do not judge the model complexity by these score distances alone, see the help for `pcv3whsv` for details.

The methods are described in: S. Kucheryavskiy, *Procrustes cross-validation for three-way data* (submitted).


