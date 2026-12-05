---
worth: later
added: 2026-12-05
---
# PCV with PCA of the core scores inside a Tucker2 model

Idea from the Codex discussion of the HSV score-distance problem (5 Dec 2026; details in the paper
repo, `Version 2/Code/hsv_h_study/codex_answer.md`, section 3C). Fix the mode ranks A2 x A3, then
decompose the calibration core scores (I x A2*A3) by SVD and keep d directions V_d. The loadings
W = (U3 kron U2) V_d are computed globally and for every segment, and PCA-style PCV is applied to
them. Varying d gives one nested complexity axis with only directions that have real spread, so
the score distance does not blow up as it does for `pcv3whsv` on the HO-SVD model.

Open question that decides the value: does it give anything beyond `pcv3wfu` (PCA of the unfolded
data, here restricted to the Tucker2 product space) and beyond a regularized h for the HO-SVD model
(planned study for the paper revision)? If the regularized h works, this is probably not needed.
