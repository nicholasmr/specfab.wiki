## Python demos

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/logo.jpg|width=150px]]

The Python demos require `specfabpy` and the latest version of `numpy` ([see installation](https://github.com/nicholasmr/specfab#installation)).

| Demo | Keywords |
| :--- | :--- |
| [Fabric representation](https://github.com/nicholasmr/specfab/wiki/Spectral-basis) | ODF spectral expansion series, structure tensors, plotting |
| [Fabric evolution](https://github.com/nicholasmr/specfab/wiki/Fabric-evolution) | Lattice rotation, DDRX, CDRX, regularization |
| [Rheologies](https://github.com/nicholasmr/specfab/wiki/Rheologies) | Transverse isotropy, othotropy |
| [Bulk strain-rate enhancements](https://github.com/nicholasmr/specfab/wiki/Strainrate-enhancement-factors) | Taylor/Sachs homogenizations, single-crystal viscosities |
| [Elasticities](https://github.com/nicholasmr/specfab/wiki/Elasticity) | Transverse isotropy, single-crystal elastic constants|
| [Bulk strain enhancements](https://github.com/nicholasmr/specfab/wiki/Strain-enhancement-factors) | Voigt/Reuss homogenizations, single-crystal viscosities |
| [Wave propagation](https://github.com/nicholasmr/specfab/wiki/Wave-propagation) | Elastic (P,S) wave velocities, electromagnetic wave velocities |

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