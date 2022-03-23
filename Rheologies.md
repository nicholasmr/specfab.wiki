Different anisotropic power-law rheologies are supported in both forward ![fwdrheology] form and inverse ![invrheology] form, where ![strainrate] and ![stress] are the 3x3 strain-rate and deviatoric stress tensors, respectively.

## Transversely isotropic power-law rheology

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/traniso_rheology.png|width=300px]]

```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case, though spectral-space formulation is not used at all here

# Transversely isotropic rheology
#---------------------
# A:   flow rate factor
# n:   powerlaw exponent
# m:   rotational symmetry axis
# Emm: bulk enhancement for compression along m
# Emt: bulk enhancement for shear in the plane perpendicular to m
# ... where Emm and Emt can be calculated using sf.Eeiej() (see corresponding demo)
D = sf.eps_of_tau__tranisotropic(S, A, n, m, Emm, Emt) 
S = sf.tau_of_eps__tranisotropic(D, A, n, m, Emm, Emt) 
```
## Orthotropic power-law rheology

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/orthotropic_rheology.png|width=400px]]

```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case, though spectral-space formulation is not used at all here

# Orthotropic rheology
#---------------------
# A:        flow rate factor
# n:        powerlaw exponent
# m1,m2,m3: axes of reflectional symmetry
# Eij:      bulk enhancement factor matrix (for a definition, see demo for sf.Eeiej())
#---------------------
# Full (unapproximated) rheology
D = sf.eps_of_tau__orthotropic(S, A, n, m1,m2,m3, Eij) 
S = sf.tau_of_eps__orthotropic(D, A, n, m1,m2,m3, Eij) 
#---------------------
# Martin's approximation
D = sf.eps_of_tau__orthotropic_Martin(S, A, n, m1,m2,m3, Eij) 
S = sf.tau_of_eps__orthotropic_Martin(D, A, n, m1,m2,m3, Eij) 
#---------------------
# Pettit's approximation
D = sf.eps_of_tau__orthotropic_Pettit(S, A, n, m1,m2,m3, Eij) 
S = sf.tau_of_eps__orthotropic_Pettit(D, A, n, m1,m2,m3, Eij) 
```


## Validation for glacier ice
By combining the orthotropic rheology with calculated [[directional enhancement factors|Enhancement-factors]] for a unidirectional fabric (perfectly aligned c-axes), observed strain-rate enhancements along the axis of compression (![vee]) on glacier ice-core samples can be reproduced (Rathmann and Lilien, 2022):

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/rheology-compare/rheology-compare-Etheta.png|width=400px]]

where ![theta] is the misorientation angle between the preferred c-axis direction and the compressive axis.

[strainrate]: http://chart.apis.google.com/chart?cht=tx&chl=\bf{D}
[stress]: http://chart.apis.google.com/chart?cht=tx&chl=\bf{S}
[theta]: http://chart.apis.google.com/chart?cht=tx&chl=\theta
[vee]: http://chart.apis.google.com/chart?cht=tx&chl=v
[fwdrheology]: http://chart.apis.google.com/chart?cht=tx&chl=\bf{D}(\bf{S})
[invrheology]: http://chart.apis.google.com/chart?cht=tx&chl=\bf{S}(\bf{D})