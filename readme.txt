This library contains scripts used to perform analyses on the maleCNS connectome for the manuscript "Parallel neuronal ensembles control behavior across sensorimotor levels in Drosophila"

All scripts written in R by Samuel Asinof. Scripts proofread using Claude Code and edits verified by human users.

Requires access to Neuprint and use of neuprintr and malecns libraries for R. Thank you to the authors of the following neuprint/natverse packages:

Bates AS, Manton JD, Jagannathan SR, Costa M, Schlegel P, Rohlfing T,
Jefferis GSXE (2020). "The natverse, a versatile toolbox for
combining and analysing neuroanatomical data." _Elife_, *9*.
doi:10.7554/eLife.53350

Bates A, Jefferis G, Franconville R (2021). _neuprintr: R Client
Utilities for Interacting with the neuPrint Connectome Analysis
Service_. R package version 1.3.2.9000,
<https://natverse.org/neuprintr>.

Jefferis G (2026). malecns: Access to the Latest 'Janelia FlyEM' Datasets. doi:10.5281/zenodo.21993185. R package version 0.4.2.9000, https://doi.org/10.5281/zenodo.21993185.

And the teams that built and maintain the maleCNS connectome:

Berg S, et al. (2026). “Sexual dimorphism in the complete Drosophila male central nervous system connectome.” Cell, 189, 1–23. doi:10.1016/j.cell.2026.08.015. https://doi.org/10.1016/j.cell.2026.08.015.

While scripts include a commented-out section for authenticating with neuprint, I strongly recommend following the instructions in https://natverse.org/neuprintr/ for editing the R environment to establish a persistent login.

