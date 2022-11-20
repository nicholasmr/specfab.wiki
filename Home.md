[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/logo.jpg|width=200px]]

# Python demos

The Python demos require `specfabpy` and the latest version of `numpy` (see main [README page](https://github.com/nicholasmr/specfab#installation)).

| Demo | Keywords |
| :--- | :--- |
| [ODF representation](https://github.com/nicholasmr/specfab/wiki/Spectral-basis) | Expansion coefficients, structure tensors, plotting, ...  |
| [Fabric evolution](https://github.com/nicholasmr/specfab/wiki/Fabric-evolution) | Lattice rotation, DDRX, CDRX, regularization |
| [Bulk strain-rate enhancement factors](https://github.com/nicholasmr/specfab/wiki/Enhancement-factors) | $E_{ij}$, Taylor/Sachs homogenizations, single-crystal viscosities |
| [Bulk rheologies](https://github.com/nicholasmr/specfab/wiki/Rheologies) | Transversely isotropic and orthotropic constitutive equations for fluids |
| [Bulk elasticities](https://github.com/nicholasmr/specfab/wiki/Elasticity) | Anisotropic constitutive equations for elastic solids, elastic P- and S-wave velocities, single-crystal elastic constants|

If in doubt or something is unclear, please don't hesitate to reach out.

## Initialization

Load `specfabpy` by running
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient for many cases
```
where the returned values are
* `nlm_len = len(nlm)` is the number of complex expansion coefficients, ![psilm], when the series is truncated at `l=L`
* `lm` is the list of integers (`l`,`m`) associated with each ![psilm] in the expansion-coefficient array `nlm`

## Notation
* The grain number distribution is in orientation space is 

   ><img src="https://render.githubusercontent.com/render/math?math=\large\displaystyle \psi(\theta,\phi)=\sum_{l=0}^{L}\sum_{m=-l}^{l}\psi_{l}^{m}Y_{l}^{m}(\theta,\phi)">

* The grain orientation distribution function (ODF) is the normalized number distribution 

   ><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \frac{\psi(\theta,\phi)}{N} \quad\text{where}\quad N=\int_{S^2}{\psi}d\Omega=\sqrt{4\pi}\psi_0^0">

* The array of complex expansion coefficients is `nlm` =

   ><img src="https://render.githubusercontent.com/render/math?math=\large\displaystyle \bf{\psi} = \left[\psi_0^0,\psi_2^{-2},\psi_2^{-1},\psi_2^{0},\psi_2^{1},\psi_2^{2},\psi_4^{-4},\cdots,\psi_4^{4},\cdots,\psi_L^{-L},\cdots,\psi_L^{L}\right]">

* The second-order structure tensor (3x3 matrix) is `a2` = 

   ><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(2)}=\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i">

* The fourth-order structure tensor (3x3x3x3 tensor) is `a4` =

   ><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(4)}=\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i">

[psilm]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m
