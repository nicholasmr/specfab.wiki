Bulk polycrystalline strain-rate enhancement factors ![Eij] for a linear combination of Taylor and Sachs homogenization schemes (Rathmann and Lilien, 2021)&mdash;i.e. assuming a constant strain-rate or stress over the polycrystal, respectively&mdash;can be calculated given `a4` (or `a2`) as shown below.

The polycrystal is modelled as an ensemble of interactionless monocrystals that have a transversely isotropic rheology (Rathmann and Lilien, 2021).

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
If `Ecc`, `Eca`, and `alpha` are allowed to vary, the bulk longitudinal (![Emm]) and shear (![Emt]) enhancement factors take the values (see Rathmann & Lilien (2021) for details; figure from the paper):

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/enhancement-factor/enhancement-factor-lin-taylor-sachs.png|width=900px]]

[Eij]: http://chart.apis.google.com/chart?cht=tx&chl=E_{ij}
[Emm]: http://chart.apis.google.com/chart?cht=tx&chl=E_{mm}
[Emt]: http://chart.apis.google.com/chart?cht=tx&chl=E_{mt}