# Procrustes cross-validation for Python

Package `prcv` implements [Procrustes cross-validation](https://github.com/svkucheryavski/pcv) in Python language.

Last version of the package (1.3.0) was released in December, 2026. It adds PCV for three-way data, see section [Three-way data](#three-way-data) below. It also limits the number of components by the largest cross-validation segment, so manual splits with segments of different size work correctly (before, such splits could give an error). See details in the overall [project description](https://github.com/svkucheryavski/pcv).

## Getting started

You can install the package directly from PyPI by running `pip install prcv`. If you already have the package installed and want to upgrade it to the newest version use: `pip install prcv --upgrade`

There are three main functions in the package:

* `pcvpca()` is implementation of PCV for PCA/SIMCA models.

* `pcvpcr()` is implementation of PCV for PCR models.

* `pcvpls()` is implementation of PCV for PLS models.

All three functions return PV-set generated with given parameters. The PV-set has the same size as the calibration set. In case of regression (PCR or PLS) PV-set is generated only for predictors (X), the response values for PV-set are the same as for the calibration set.

The last two functions return the PV-set and an additional outcome, `D`, which is a matrix (2D Numpy array) containing scaling factors ($c_k/c$), for each segment and each component. See all details in [the paper](https://doi.org/10.1016/j.aca.2023.341096).

Below are examples of the function syntax with main parameters:

```python
from prcv.methods import pcvpca, pcvpcr, pcvpls

# set cross-validation settings — common for all methods above
cv = {'type': 'ven', 'nseg': 4}

# for PCA/SIMCA models
Xpv = pcvpca(X, ncomp = 20, center = True, scale = False, cv = cv)

# for PCR models
Xpv, D = pcvpcr(X, Y, ncomp = 20, center = True, scale = False, cv = cv)

# for PLS models
Xpv, D = pcvpls(X, Y, ncomp = 20, center = True, scale = False, cv = cv)
```

Here `X` is a matrix with predictors for your calibration set (2D Numpy array). In case of regression model you also need to provide an array with response values for the training set, `Y`. The method generates PV-set only for predictors, the response values for the calibration set and for the PV-set are the same.

Parameter `ncomp` is a number of principal components in case of PCA/PCR models or number of latent variables in case of PLS based method. Number of components must be large enough, larger than the expected optimal number. In case of PCA use components which explain at least 99% of the data.

Parameters `center` and `scale` define if columns of `X` and `Y` should be mean centered and/or standardized. By default `center = True` and `scale = False`. Regardless which settings you use, the resulted PV-set will be in original units (uncentered and unstandardized), so you can compare it directly with the calibration set.

Finally, parameter `cv` defines how to split the rows of the training set. The split is similar to cross-validation splits, as PCV is based on cross-validation resampling. This parameter can have the following values:

* A dictionary with 2 field: `'type'` and `'nseg'`. In this case `'type'` defines the way to make the splits. You can select one of the following: `'loo'` for leave-one-out, `'rand'` for random splits or `'ven'` for Venetian blinds (systematic) splits. The second field, `'nseg'`, should be a number of segments for splitting the rows into. For example, `cv = {'type': 'ven', 'nseg': 4}`, shown in the code examples above, tells PCV to use Venetian blinds splits with 4 segments.

* A vector with integer numbers, e.g. `cv = np.array([1, 2, 3, 1, 2, 3, 1, 2, 3], dtype = 'int')`. In this case number of values in this vector must be the same as number of rows in the training set. The values specify which segment a particular row will belong to. For the example shown here, it is assumed that you have 9 rows in the calibration set, which will be split into 3 segments. The first segment will consist of measurements from rows 1, 4 and 7.

As it is written above there is also additional parameter, `cvscope`, which can have one of the two values, `'global'` or `'local'`. The default value is `'global'`, if you want to try the local scope, just add this parameter when you call one of the functions, like shown below (in this example some of the arguments are skipped for simplicity):

```r
# PCV for PLS models with local CV scope
Xpv, D = pcvpls(X, Y, ncomp = 20,  cv = {'type': 'ven', 'nseg': 4}, cvscope = 'local')
```

Directory `demo`, which is available from [GitHub repository](https://github.com/svkucheryavski/pcv/Python), contains several files with dataset and demo code. Thus file `corn.csv` contains *Corn* dataset used in [the paper](https://doi.org/10.1016/j.aca.2023.341096) in Coma Separated Values format. File `demo.py` contains script with demo code and file `demo.ipynb` contains the same code but made as a Jupyter notebook. File `misc.py` contains several helper functions for the demo code, which are used in both the script and the notebook.

Download all files and make sure all files are located in the same folder in order to run the code.


The package code will be improved and extended gradually. If you found a bug please report using [issues](https://github.com/svkucheryavski/pcv/issues) or send an email.


## Three-way data

From version 1.3.0 the package also implements PCV for three-way data, for example fluorescence excitation-emission matrices (EEM), where every sample is a matrix (e.g. excitation wavelengths x emission wavelengths). The calibration set is a 3D Numpy array with samples in the first mode. There are three methods:

* `pcv3wfu()` unfolds every sample to a vector and generates PV-set with PCA based PCV (full unfolding, FU).

* `pcv3wbu()` splits the array into blocks along mode 2 or mode 3 and generates PV-set for each block with PCA based PCV, using the same split of the samples (block unfolding, BU).

* `pcv3whsv()` is based on HO-SVD (Tucker2) model with components in modes 2 and 3 (HSV). Projected onto the global HO-SVD model, the PV-set gives the same scores and orthogonal distances as cross-validation of this model.

All three functions return PV-set as a 3D array of the same size as the calibration set, in the original units. Function `pcv3whsv()` also returns a dictionary with additional information (e.g. how the local components were matched to the global ones):

```python
from prcv.pcv3w import pcv3wfu, pcv3wbu, pcv3whsv

cv = {'type': 'ven', 'nseg': 4}

# full unfolding
Xpv = pcv3wfu(X, ncomp = 20, cv = cv)

# block unfolding along mode 2
Xpv = pcv3wbu(X, mode = 2, ncomp = 10, cv = cv)

# HO-SVD based method with 6 x 6 components
Xpv, info = pcv3whsv(X, ncomp = (6, 6), cv = cv)
```

Parameter `cv` works the same way as for the two-way methods. All three functions also have parameter `seed`, which makes random splits and random parts of the PV-set reproducible.

Three practical recommendations:

* HSV PV-set is a good choice in general. For validation of PARAFAC and Tucker3 models it can be replaced with FU PV-set.

* Generate PV-set with more components than the largest model you are going to validate. A PV-set carries the sampling variation only within the subspace it was generated in.

* Score distances of HSV PV-set projected onto the HO-SVD model can be much larger than for an independent test set, also for a model of the right size. The model often has score directions where the calibration samples barely vary, and small differences between local and global models are strongly magnified there. Do not judge the model complexity by these score distances alone, see the help for `pcv3whsv` for details.

The methods are described in: S. Kucheryavskiy, *Procrustes cross-validation for three-way data* (submitted).


