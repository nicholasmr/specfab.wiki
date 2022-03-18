## Spectral and tensorial representations
Converting between spectral and tensorial representations is a linear problem in the sense that
><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(2)}\equiv\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i = \bf{f}(\psi_0^0,\psi_2^{-2},\psi_2^{-1},\psi_2^{0},\psi_2^{1},\psi_2^{2})">
and
><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(4)}\equiv\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i = \bf{g}(\psi_0^0,\psi_2^{-2},\psi_2^{-1},\psi_2^{0},\psi_2^{1},\psi_2^{2},\psi_4^{-4},\cdots,\psi_4^{4})">
where `f` and `g` are linear in their arguments.

The below code examples show how this conversion can be done using specfab:

[psilm]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case
nlm = np.zeros((nlm_len), dtype=np.complex64) # array of expansion coefficients

### a2 
# a2 to nlm
a2 = np.diag([0.0,0.25,0.75]) # any second-order structure tensor (not necessarily diagonal)
nlm[:6] = sf.a2_to_nlm(a2) # l=2 expansion coefficients for corresponding ODF (a2 is normalized)
# nlm to a2 
a2 = sf.a2(nlm) 
print('a2 is: ', a2)

### a4
# a4 to nlm
p = np.array([0,0,1]) # unidirectional fabric where all c-axes are aligned with the z-direction
a4 = np.einsum('i,j,k,l', p,p,p,p) # a4 if ODF = deltafunc(r-p) 
nlm[:] = sf.a4_to_nlm(a4) # l=2,4 expansion coefficients for corresponding ODF (a4 is normalized)
# nlm to a4 
a4 = sf.a4(nlm) 
print('a4 is: ', a4)
```

### Deriving `nlm` from c-axis data (measurements)
If you wish to determine `nlm` given a discrete dataset of c-axis orientations, use the above approach for `a4` since it contains more information about the fine-scale ODF structure (i.e. expansion coefficients ![psilm] for `l<=4`), which includes the information contained in `a2`.

## ODF rotation
Rotating an ODF, given in terms of `nlm`, by `theta` about the y-axis (in the x-z plane) followed by `phi` about the z-axis (in the x-y plane) can accomplished by
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) 

# Construct an arbitrary fabric to rotate
a2 = np.diag([0.0,0.0,1.0]) # any second-order structure tensor (not necessarily diagonal)
nlm = np.zeros((nlm_len), dtype=np.complex64) # array of expansion coefficients
nlm[0:6] = sf.a2_to_nlm(a2) # l=2 expansion coefficients for corresponding ODF (a2 is normalized)

# Rotate ODF
# Assumes L=<4, larger L not yet implemented.
theta = np.deg2rad(-45) 
phi   = np.deg2rad(45)
nlm_rot1 = sf.rotate_nlm4(nlm, theta, 0) # first rotate around y axis in x--z plane
nlm_rot2 = sf.rotate_nlm4(nlm_rot1, 0, phi) # next rotate around z axis in x--y plane 
```
`nlm` and `nlm_rot*` can now [[be plotted|Plot-ODF]]:

[[https://github.com/nicholasmr/specfab/raw/main/tests/wigner-d-rotation-test/wigner-d-rotation-test.png|width=600px]]

## Reduced form
Not all expansion coefficients are independent if the ODF is real, in which case ![psilmreal].
This can be taken advantage of for large problems where many (e.g. gridded) ODFs need to be stored in memory, thereby effectively reducing the size of the problem. The reduced array of expansion coefficients, `rnlm`, can be constructed by:
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(2) # L=2 truncation is sufficient in this case

# Construct an arbitrary fabric
a2 = np.diag([0.1,0.2,0.7]) # any second-order structure tensor (not necessarily diagonal)
nlm = np.zeros((nlm_len), dtype=np.complex64) # array of expansion coefficients
nlm[0:6] = sf.a2_to_nlm(a2) # l=2 expansion coefficients for corresponding ODF (a2 is normalized)
print('original:', nlm)

# Get reduced form of coefficient array, rnlm
rnlm_len = sf.get_rnlm_len() 
rnlm = np.zeros((rnlm_len), dtype=np.complex64) # array of reduced expansion coefficients
rnlm[:] = sf.nlm_to_rnlm(nlm, rnlm_len) # reduced form
print('reduced:', rnlm)

# Recover full form (nlm) from reduced form (rnlm)
nlm[:] = sf.rnlm_to_nlm(rnlm, nlm_len)
print('recovered:', nlm)
```

[psilm]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m
[psilmreal]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^{-m}=(-1)^m(\psi_l^m)^*
[Lcap]: http://chart.apis.google.com/chart?cht=tx&chl=L