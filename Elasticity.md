## Linear transversely isotropic elastic material

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/traniso_elasticity.png|width=200px]]

Monocrystals of ice are approximately transversely isotropic in the basal plane with stiffness matrix (assuming the c-axis is aligned with the vertical z-axis)
><img src="https://render.githubusercontent.com/render/math?math=\bf{C}=%5Cbegin%7Bpmatrix%7D%20%0A%5Cgamma%20%26%20%5Clambda%20%26%20%5Chat%7B%5Clambda%7D%5Clambda%20%26%200%20%26%200%20%26%200%20%5C%5C%0A%5Clambda%20%26%20%5Cgamma%20%26%20%5Chat%7B%5Clambda%7D%5Clambda%20%26%200%20%26%200%20%26%200%20%5C%5C%0A%5Chat%7B%5Clambda%7D%5Clambda%20%26%20%5Chat%7B%5Clambda%7D%5Clambda%20%26%20%5Chat%7B%5Cgamma%7D%5Cgamma%20%26%200%20%26%200%20%26%200%20%5C%5C%0A0%20%26%200%20%26%200%20%26%20%5Chat%7B%5Cmu%7D%5Cmu%20%26%200%20%26%200%20%5C%5C%0A0%20%26%200%20%26%200%20%26%200%20%26%20%5Chat%7B%5Cmu%7D%5Cmu%20%26%200%20%5C%5C%0A0%20%26%200%20%26%200%20%26%200%20%26%200%20%26%20%5Cmu%0A%5Cend%7Bpmatrix%7D">
The corresponding elastic constitutive equation therefore involves five elastic (Lamé) parameters, and is available by:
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