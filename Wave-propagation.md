## Elastic wave velocities

The elastic quasi P- and S-wave velocities permitted in an arbitrary anisotropic polycrystal (arbitrary ODF), composed of transversely isotropic grains can be determined for any linear combination (weight `alpha`) of Voigt and Reuss homogenization schemes ([Rathmann et al., 2022](https://doi.org/10.1098/rspa.2022.0574)).

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/traniso-elasticity-grain.png|width=200px]]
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
lam,mu,Elam,Emu,Egam = sf.Cij_to_Lame(C11,C33,C55,C12,C13) # Get Lame parameters from unique stiffness matrix entries

# Homogenization scheme
alpha = 0.5 # Voigt--Reuss weight; 0.5 = Hill average

# Phase velocities
omega = 10 # rad per second
theta, phi = np.deg2rad(90), np.deg2rad(0) # wave-vector direction (colat, lon)
V_i = sf.elastic_phase_velocities(nlm, alpha, lam,mu,Elam,Emu,Egam, omega, rho, theta,phi) # phase velocities (V_S1,V_S2,V_P) 
```

## Electromagnetic wave velocities

N/A, to be updated.