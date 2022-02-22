Converting between spectral and tensorial representations is accomplished by:
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient for many cases
nlm = np.zeros((nlm_len), dtype=np.complex64) # expansion coefficients

### a2 
# a2 to nlm
a2 = np.diag([0.0,0.25,0.75]) # any second-order structure tensor (not necessarily diagonal)
nlm[:6] = sf.a2_to_nlm(a2) # get l=2 expansion coefficients for the coresponding *normalized* grain distribution (a2 is normalized).
# nlm to a2 
a2 = sf.a2(nlm) 

### a4
# a4 to nlm
p = np.array([0,0,1]) # unidirectional fabric where all c-axes are aligned with the z-direction
a2 = np.einsum('i,j', p,p) # a2 if psi = deltafunc(r-p) 
a4 = np.einsum('i,j,k,l', p,p,p,p) # a4 if psi = deltafunc(r-p) 
nlm[:] = sf.a4_to_nlm(a2, a4) # get l=2,4 expansion coefficients for the coresponding *normalized* grain distribution (a2 and a4 are normalized).
# nlm to a4 
a4 = sf.a4(nlm) 
```

**Notice:** 
If you wish to determine `nlm` given a discrete dataset of c-axis orientations, use the above approach for `a4` since it contains more information about the fine-scale ODF structure, ![psilm] for `l<=4`, which includes the information contained in `a2`.

[psilm]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m