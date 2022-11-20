## Python demos

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/logo.jpg|width=150px]]

The Python demos require `specfabpy` and the latest version of `numpy` ([see installation](https://github.com/nicholasmr/specfab#installation)).

| Demo | Keywords |
| :--- | :--- |
| [Fabric representation](https://github.com/nicholasmr/specfab/wiki/Spectral-basis) | ODF spectral expansion series, structure tensors, plotting |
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
lm, nlm_len = sf.init(10) # L=10 truncation is sufficient for many cases
```
where the returned values are
* `nlm_len = len(nlm)` is the number of complex expansion coefficients, ![psilm], when the series is truncated at `l=L`
* `lm` is the list of integers (`l`,`m`) associated with each ![psilm] in the expansion-coefficient array `nlm`

[psilm]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m