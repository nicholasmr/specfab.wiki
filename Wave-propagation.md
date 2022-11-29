# Elastic waves

## Transversely isotropic grains

Elastic P and S plan-wave velocities permitted in an arbitrary anisotropic polycrystal (arbitrary ODF) can be determined for any linear combination of the Voigt and Reuss homogenization schemes by solving for the eigenvalues of the acoustic tensor (see [Rathmann et al., 2022](https://doi.org/10.1098/rspa.2022.0574)):

$$
{\bf {Q}}({\boldsymbol \psi},\alpha,\lambda,\mu,\hat{\lambda},\hat{\mu},\hat{\gamma}) = (1-\alpha){\bf Q_{\mathrm{Reuss}}} + \alpha{\bf Q_{\mathrm{Voigt}}} \quad\text{(Acoustic tensor)} .
$$

The Voigt scheme ( $\alpha=1$ ) assumes the strain field is homogeneous over the polycrystal scale, whereas the Reuss scheme ( $\alpha=0 $) assumes the stress is homogeneous.

Polycrystal grains are here modeled as [elastically transversely isotropic](https://github.com/nicholasmr/specfab/wiki/Elasticity#transversely-isotropic-linear-elastic), characterized by the five elastic constants $\lambda,\mu,\hat{\lambda},\hat{\mu},\hat{\gamma}$.

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/traniso-elasticity-grain.png|width=200px]]

### Example
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case
nlm = np.zeros((nlm_len), dtype=np.complex64) # array of expansion coefficients

# a4 to nlm
p = np.array([0,0,1]) # assume unidirectional fabric where all c-axes are aligned with the z-direction
a4 = np.einsum('i,j,k,l', p,p,p,p) # a4 if ODF = deltafunc(r-p) 
nlm[:] = sf.a4_to_nlm(a4) # l=2,4 expansion coefficients for corresponding ODF (a4 is normalized)

# Physical parameters
rho = 917 # density of ice
C11,C33,C55,C12,C13 = 14.060e9, 15.240e9, 3.060e9, 7.150e9, 5.880e9 # Bennett (1968) monocrystal stiffnesses for glacier ice
lam,mu,Elam,Emu,Egam = sf.Cij_to_Lame_tranisotropic(C11,C33,C55,C12,C13) # Get Lame parameters from stiffness tensor entries

# Homogenization scheme
alpha = 0.5 # Voigt--Reuss weight; 0.5 = Hill average

# Phase velocities
theta, phi = np.deg2rad([90,70,]), np.deg2rad([0,10,]) # wave-vector directions (theta is colatitude, phi is longitude)
Vi = sf.Vi_elastic_tranisotropic(nlm, alpha, lam,mu,Elam,Emu,Egam, rho, theta,phi) # phase velocities are V_S1=vi[0,:], V_S2=vi[1,:], V_P=vi[2,:]
```

## Orthotropic grains

Not yet available

# Electromagnetic waves

## Transversely isotropic grains

Not yet available

## Orthotropic grains

Not yet available