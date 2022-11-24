# Transversely isotropic grains

If polycrystals are modeled as an ensemble of interactionless monocrystals that have a transversely isotropic rheology (characterized by the longitudinal and shear strain-rate enhancements $E_{cc}$ and $E_{ca}$)
then bulk, directional strain-rate enhancement factors can be calculated given [structure tensors](https://github.com/nicholasmr/specfab/wiki/Spectral-basis) `a2` and `a4` ([Rathmann and Lilien, 2021](https://doi.org/10.1017/jog.2021.88)).

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/traniso-rheology-grain.png|width=200px]]

The model assumes a linear combination of Taylor homogenization (constant strain rate over the polycrystal scale; $\langle\bf{D}\rangle=\bf{D}$) and Sachs homogenization (constant stress over the polycrystal scale; $\langle\bf{S}\rangle=\bf{S}$) schemes, such that the enhancement factors are given by:

$$ 
E_{ij} = \frac{{\bf D} : {\bf e_{\mathit{i}}}\otimes{\bf e_{\mathit{j}}}}{{\bf D_{\mathrm{iso}}} : {\bf e_{\mathit{i}} }\otimes{\bf e_{\mathit{j}}} }=(1-\alpha)E_{ij}^{\mathrm{Sachs}} + {\alpha}E_{ij}^{\mathrm{Taylor}} 
\quad\text{(Enhancement-factor tensor)}
$$

Here ${\bf D}$ is the bulk strain-rate tensor, ${\bf e}_{i}$ are the three ( $i=1,2,3$ ) directions of interest (typically `a2` eigenvectors), and $\alpha$ is the Sachs&mdash;Taylor weight. 
In this way
* ${E_{ij}}$ for $i,j=0,0$ is the longitudinal enhancement along ${\bf e}_{1}$
* ${E_{ij}}$ for $i,j=0,1$ is the 0&mdash;1 shear-component enhancement

and so on.

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/enhancement-tensor.png|width=250px]]

<!-- <img src="https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/cube-crush-animation/cube-crush.gif"> -->

## Example
The below example shows how $E_{ij}$ may be calculated given `a2`, `a4`, or `nlm`, and further details can be found in [Rathmann and Lilien (2021)](https://doi.org/10.1017/jog.2021.88).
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

## Choice of monocrystal parameters

If $E_{cc}$, $E_{ca}$, and $\alpha$ are instead allowed to vary, the bulk longitudinal ( $E_{mm}$ ) and shear ( $E_{mt}$ ) enhancement factors for a unidirectional fabric (c-axes perfectly aligned with the ${\bf m}$ direction, and ${\bf t}$ being the orthogonal to ${\bf m}$) take the values (see `demo/enhancement-factor` or [Rathmann and Lilien (2021)](https://doi.org/10.1017/jog.2021.88) for details):

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/enhancement-factor/enhancement-factor-lin-taylor-sachs.png|width=900px]]
