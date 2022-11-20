## Introduction 
If polycrystals are modelled as an ensemble of interactionless monocrystals that have a transversely isotropic rheology, then bulk, directional strain-rate enhancement factors can be calculated given `a2` and `a4` (Rathmann and Lilien, 2021).

The model assumes a linear combination of Taylor homogenization (constant strain rate over the polycrystal scale; ![taylor]) and Sachs homogenization (constant stress over the polycrystal scale; ![sachs]) schemes, such that the enhancement factors are given by:

><img src="https://render.githubusercontent.com/render/math?math=\Large E_{ij}\equiv\frac{(\bf{D})_{ij}}{(\bf{D}_{\mathrm{iso}})_{ij}}=\frac{\bf{D} : \bf{e}_i\otimes\bf{e}_j}{\bf{D}_{\mathrm{iso}}:\bf{e}_i\otimes\bf{e}_j}=(1-\alpha)E_{ij}^{\mathrm{Sachs}}%2B{\alpha}E_{ij}^{\mathrm{Taylor}}">

Here, `D` is the bulk strain-rate tensor, `ei` are the three (`i=1,2,3`) coordinate basis vectors of interest (e.g. the `a2` eigenvectors), and `alpha` is the Sachs&mdash;Taylor weight.
In this way, `Eij` for `i,j=0,0` is the longitudinal enhancement along `e1`, `Eij` for `i,j=0,1` is the `e1`&mdash;`e2` shear enhancement, and so on.

<img src="https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/cube-crush-animation/cube-crush.gif">

## Code example
The below example shows how `Eij` may be calculated given `a2`, `a4`, or `nlm`, and further details can be found in Rathmann and Lilien (2021).
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case

### Make synthetic ODF
# Suppose the fabric is unidirectional with all c-axes aligned in z-direction
# ...then ODF = deltafunc(r-m), and therefore (Rathmann et al., 2021)
m = np.array([0,0,1]) 
a2 = np.einsum('i,j', m,m) # Outer product
a4 = np.einsum('i,j,k,l', m,m,m,m) # Outer product
# ...and the expansion coefficients are given by
nlm = np.zeros((nlm_len), dtype=np.complex64) # Array of expansion coefficients
#nlm[:6] = sf.a2_to_nlm(a2) # Using only a2 (i.e. neglecting coefficients with l>0) can give a rather different behaviour.
nlm[:15] = sf.a4_to_nlm(a4)

### Coordinate basis vectors for enhancement-factor matrix
(e1,e2,e3, eigvals) = sf.frame(nlm, 'e') # a2 eigen basis
#(e1,e2,e3) = (np.array([1,0,0]),np.array([0,1,0]),np.array([0,0,1])) # x,y,z cartesian basis

### Transversely isotropic monocrystal parameters for ice
# Here the linear model by Rathmann & Lilien (2021) is used
nprime = 1      # n'=1 => linear grain rheology
Ecc    = 1      # Enhancement factor for compression along c-axis
Eca    = 1e3    # Enhancement factor for shear parallel to basal plane
alpha  = 0.0125 # Taylor--Sachs weight

### Calculate enhancement-factor matrix in the basis (e1,e2,e3)
Eij = sf.Eeiej(nlm, e1,e2,e3, Ecc,Eca,alpha,nprime) # 3x3 matrix
# Eij[0,0] is the longitudinal enhancement along e1, Eij[0,1] is the e1--e2 shear enhancement, and so on.
```

## Monocrystal parameters

If `Ecc`, `Eca`, and `alpha` are instead allowed to vary, the bulk longitudinal (![Emm]) and shear (![Emt]) enhancement factors for a unidirectional fabric (c-axes perfectly aligned with the `m` direction, and `t` being the orthogonal to `m`) take the values (see `demo/enhancement-factor` or Rathmann & Lilien (2021) for details):

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/enhancement-factor/enhancement-factor-lin-taylor-sachs.png|width=900px]]

[Eij]: http://chart.apis.google.com/chart?cht=tx&chl=E_{ij}
[Emm]: http://chart.apis.google.com/chart?cht=tx&chl=E_{mm}
[Emt]: http://chart.apis.google.com/chart?cht=tx&chl=E_{mt}
[sachs]: http://chart.apis.google.com/chart?cht=tx&chl=\langle\bf{S}\rangle=\bf{S}
[taylor]: http://chart.apis.google.com/chart?cht=tx&chl=\langle\bf{D}\rangle=\bf{D}