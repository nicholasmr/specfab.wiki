## Lattice rotation
Strain-induced rotation of c-axes can be modelled given a velocity gradient tensor `ugrad`:
```python
import numpy as np
from specfabpy import specfabpy as sf
# L=4 truncation is sufficient in this case, but larger L allows a very strong fabric to develop 
#  and minimizes the effect that regularization has on low wavenumber modes (l=2,4)
lm, nlm_len = sf.init(8) 

### Deformation rate (velocity gradient) experienced by parcel
ugrad = np.diag([0.5, 0.5, -1.0]) # Unconfined compression along z-direction (equal extension in x and y)
D = (ugrad+np.transpose(ugrad))/2 # Symmetric part (strain-rate tensor)
W = (ugrad-np.transpose(ugrad))/2 # Anti-symmetric part (spin tensor)

### Numerics 
Nt = 25 # Number of time steps
dt = 0.05 # Time-step size

### Initialize fabric as isotropic
nlm = np.zeros((Nt,nlm_len), dtype=np.complex64) # expansion coefficients
nlm[0,0] = 1/np.sqrt(4*np.pi) # Normalized ODF at t=0

### Euler integration of lattice rotation + regularization
for tt in np.arange(1,Nt):
    nlm_prev    = nlm[tt-1,:] # previous solution
    dndt_LATROT = sf.dndt_LATROT(nlm_prev, D,W) # lattice rotation operator (nlm_len x nlm_len matrix)
    dndt_REG    = sf.dndt_REG(nlm_prev, D)      # regularization operator (nlm_len x nlm_len matrix)
    dndt        = dndt_LATROT + dndt_REG
    nlm[tt,:] = nlm_prev + dt*np.matmul(dndt, nlm_prev) # complete Euler step
    
# To plot the ODF at time-step tt, use plot_ODF(nlm[tt,:], lm, ax, geo) (see the corresponding demo)
```

## Discontinous dynamic recrystallization (DDRX) 
```python
insert code (will be done soon)
```