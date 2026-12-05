# Procrustes cross-validation

<img src="logo.png" width="75" height="75" align="left" style="float:left;padding-right:10px;">Procrustes cross-validation (PCV) is a novel approach for validation of chemometric models. It generates a new dataset — *PV-set*, which can be used for validation of PCA/SIMCA/PCR/PLS models, as well as models for three-way data, in the same way as with an independent validation set.

You can learn more about the method in [this paper](https://doi.org/10.1016/j.aca.2023.341096). The paper is Open Access and is freely available for everyone. For more information see *References* section below.

This repository contains source code of PCV implementation in several programming languages (R, MATLAB, Python and Javascript) as well as some practical details. If you do not use any of the languages you can apply PCV to your own data via an interactive web-application: [https://mda.tools/pcv/](https://mda.tools/pcv/). The application takes your data as a CSV file (in case of regression first column must contain the response values), it does all calculations in your browser and does not send any information to server.


## Data augmentation

Our recent research published in pre-print ([arXiv:2312.04911v1](https://arxiv.org/abs/2312.04911)) demonstrates that PCV, in addition to its original purpose, can also address the problem of data augmentation. More information and two Jupyter notebook with examples can be found in the [Augmentation](./Augmentation) part of the repo.

## Release notes

Last minor update (1.3.0) was released in December, 2026 for R, Python and MATLAB. It adds PCV for three-way data, for example fluorescence excitation-emission matrices (EEM). There are three methods: `pcv3wfu()` (full unfolding), `pcv3wbu()` (block unfolding) and `pcv3whsv()` (based on HO-SVD). The methods are described in S. Kucheryavskiy, *Procrustes cross-validation for three-way data* (submitted). See the description for each language for details. The update also limits the number of components by the largest cross-validation segment, so manual splits with segments of different size work correctly.

A bug-fix release 1.3.1 for MATLAB followed in December, 2026: `pcvpca` no longer limits the number of components to 30 (as in R and Python), and the help for `pcv3whsv` explains how to interpret score distances of HSV PV-set on the HO-SVD model.

Previous minor update (1.2.x) was released on 3rd of December, 2025 for R and Python languages and on 23rd of November, 2026 for MATLAB (together with a bug-fix release 1.2.2 for Python). It contains small improvements related to stability and preventing situations when NaN values can
be generated (e.g. during scaling or normalization).

Version 1.1.0 introduced an experimental parameter, *CV scope*, which can be `"global"` or `"local"`. By default a *global* scope is used, so all local models have the same center as the global model in the original variable space. In this case all local calibration sets are autoscaled using globally computed mean and standard deviation values. This implementation is also described in [the paper](https://doi.org/10.1016/j.aca.2023.341096).

If you use a local CV-scope, then each local calibration and validation sets will be autoscaled independently by using mean values and standard deviations computed for the local calibration set. This will slightly increase the sampling error and, in theory, should make it more realistic. But the Procrustean rules for PV-sets computed using the local CV scope will only hold approximately true (there is a strong agreement in case of the global scope). This feature requires additional investigation so use it with caution.

Finally I have also implemented PCV for Python and Javascript languages, check links with additional information below.


## Implementation of PCV in different languages

Please use the links below to get to a part of the repository, describing implementation of PCV in a particular language:

* [R](R/README.md)
* [MATLAB](MATLAB/README.md)
* [Python](Python/README.md)
* [Javascript](Javascript/README.md)


## References

Here you can find some useful papers about PCV. Paper [1] describes the initial version of the method. Paper [2] shows some practical examples for using PCV in SIMCA models. Paper [3] introduces the new, more general and efficient version of the method.

Please cite the paper [3] if you use PCV in your projects.

1. Kucheryavskiy, S., Zhilin, S., Rodionova, O., & Pomerantsev, A. *Procrustes Cross-Validation—A Bridge between Cross-Validation and Independent Validation Sets.* Analytical Chemistry,  92 (17), 2020. pp.11842–11850. DOI: [10.1021/acs.analchem.0c02175](https://doi.org/10.1021/acs.analchem.0c02175)

2. Pomerantsev A. L., Rodionova O. Ye. *Procrustes Cross-Validation of short datasets in PCA context.* Talanta, 226, 2021. DOI: [10.1016/j.talanta.2021.122104](https://doi.org/10.1016/j.talanta.2021.122104)

3. Kucheryavskiy S., Rodionova, O., & Pomerantsev, A. *Procrustes Cross-Validation of multivariate regression model*. Analytica Chimica Acta, 1255, 2023 [10.1016/j.aca.2023.341096](https://doi.org/10.1016/j.aca.2023.341096).

4. Kucheryavskiy S. *Procrustes cross-validation for three-way data* (submitted). Describes PCV for three-way data (methods FU, BU and HSV).


## Bugs and improvements

The method and the implementations will be improved and extended gradually. If you found a bug please report using [issues](https://github.com/svkucheryavski/pcv/issues) or send an email.


