---
worth: later
where: MATLAB/pcvpca.m:71
added: 2026-11-24
---
# MATLAB pcvpca caps the number of components at 30, R and Python do not

`maxNComp = min([... , nCols, 30])` in MATLAB `pcvpca` quietly reduces any requested number of
components above 30. R `pcvpca` and Python `pcvpca` have no such cap. The three-way FU and BU methods
call `pcvpca`, so `pcv3wfu(X, 40)` gives a PV-set with 40 components in R and Python but 30 in MATLAB.
The 30 is used only as the default number of components in R/Python. Found by a reviewer of the MATLAB
three-way port (Nov 2026); left out of the 1.3.0 release to avoid changing two-way MATLAB behaviour
just before it.

Open question that decides the value: is the cap deliberate in MATLAB (e.g. speed of `svds`)? If not,
remove it (keep 30 only as the default) and add a test with more than 30 components.
