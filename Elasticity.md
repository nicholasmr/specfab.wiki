Elastic constitutive equations are given in forward ${\bf E}({\bf S})$ form and inverse/reverse ${\bf S}({\bf E})$ form, where $\bf{E}$ and $\bf{S}$ are the 3x3 strain and stress tensors, respectively.
<br>
Note that ${\bf E}$ is to be distinguished from the [enhancement-factor tensor](https://github.com/nicholasmr/specfab/wiki/Strainrate-enhancement-factors) $E_{ij}$ used elsewhere.

## Transversely isotropic linear elastic

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/traniso-elasticity.png|width=300px]]

Transversely isotropic materials have a stiffness matrix (for symmetry axis ${\bf m} = {\bf \hat{z}}$)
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
lam,mu,Elam,Emu,Egam = sf.Cij_to_Lame_transisotropic(C11,C33,C55,C12,C13) # Get Lame parameters from unique stiffness matrix entries
m = [0,0,1] # m = z axis
S = sf.elas_rev__tranisotropic(E, lam,mu, Elam,Emu,Egam,m)
E = sf.elas_fwd__tranisotropic(S, lam,mu, Elam,Emu,Egam,m)
```

## Orthotropic linear elastic

Not yet available