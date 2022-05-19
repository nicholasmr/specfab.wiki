## Linear transversely isotropic elastic material

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/traniso_elasticity.png|width=400px]]

```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case, though spectral-space formulation is not used at all here

# Elastic parameters
#---------------------
# lam,mu:        isotropic Lame parameters
# Elam,Emu,Egam: anisotropic Lame enhancement factors (see figure above)
# m:             rotational symmetry axis
lam,mu,Elam,Emu,Egam = sf.Cij_to_Lame(C11,C33,C55,C12,C13) # Get Lame parameters from unique stiffness matrix entries
stresstensor = sf.stress_of_strain__tranisotropic(straintensor, lam,mu, Elam,Emu,Egam,m)
straintensor = sf.strain_of_stress__tranisotropic(stresstensor, lam,mu, Elam,Emu,Egam,m)
```

## Elastic phase velocities in an anisotropic medium