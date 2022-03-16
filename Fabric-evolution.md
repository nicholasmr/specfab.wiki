The below demos show how fabric evolution may be modelled for material parcel (polycrystal) in a Lagrangian frame by prescribing the experienced velocity-gradient and stress tensor history.

For example, in Rathmann and Lilien (2022) we model a shearing ice parcel subject first to lattice rotation, next DDRX:

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/rheology-compare/rheology-compare-ss.png|width=600px]]


## Lattice rotation
Strain-induced rotation of c-axes (Rathmann et al, 2021; Svendsen and Hutter, 1996) can be modelled given a velocity gradient tensor `ugrad`:
```python
import numpy as np
from specfabpy import specfabpy as sf
# L=6 truncation is sufficient in this case, but larger L allows a very strong fabric to develop 
#  and minimizes the effect that regularization has on low wavenumber modes (l=2,4)
lm, nlm_len = sf.init(8) 

### Velocity gradient tensor experienced by parcel
ugrad = np.diag([0.5, 0.5, -1.0]) # Unconfined compression along z-direction (equal extension in x and y)
D = (ugrad+np.transpose(ugrad))/2 # Symmetric part (strain-rate tensor)
W = (ugrad-np.transpose(ugrad))/2 # Anti-symmetric part (spin tensor)

### Numerics 
Nt = 25 # Number of time steps
dt = 0.05 # Time-step size

### Initialize fabric as isotropic
nlm = np.zeros((Nt,nlm_len), dtype=np.complex64) # Array of expansion coefficients
nlm[0,0] = 1/np.sqrt(4*np.pi) # Normalized ODF at t=0

### Euler integration of lattice rotation + regularization
for tt in np.arange(1,Nt):
    nlm_prev    = nlm[tt-1,:] # Previous solution
    dndt_LATROT = sf.dndt_LATROT(nlm_prev, D,W) # Lattice rotation operator (nlm_len x nlm_len matrix)
    dndt_REG    = sf.dndt_REG(nlm_prev, D)      # Regularization operator (nlm_len x nlm_len matrix)
    dndt        = dndt_LATROT + dndt_REG
    nlm[tt,:] = nlm_prev + dt*np.matmul(dndt, nlm_prev) # Complete Euler step
    
# To plot the ODF at time-step tt, use plot_ODF(nlm[tt,:], lm, ax, geo) (see the corresponding demo)
# To derive the a2 structure tensor at time-step tt, use sf.a2(nlm[tt,:]) (see the corresponding demo)
```

## Discontinous dynamic recrystallization (DDRX) 
DDRX can be modelled as a orientation decay process (Rathmann and Lilien, 2021; Placidi and others, 2010) given the local stress tensor `S` and a DDRX decay rate magnitude `gamma0`:
```python
import numpy as np
from specfabpy import specfabpy as sf
# L=6 truncation is sufficient in this case, but larger L allows a very strong fabric to develop 
#  and minimizes the effect that regularization has on low wavenumber modes (l=2,4)
lm, nlm_len = sf.init(8) 

### Stress tensor experienced by parcel
S = np.diag([0.0, 1.0, -1.0]) # Confined compression along z-direction (extension confined to y-direction)
#S = np.diag([0.5, 0.5, -1.0]) # Unconfined compression along z-direction
gamma0 = 10 # DDRX decay-rate magnitude (may depend on temperature, strain-rate, and other factors, see e.g. Richards et al., 2021)

### Numerics 
Nt = 25 # Number of time steps
dt = 0.05 # Time-step size

### Initialize fabric as isotropic
nlm = np.zeros((Nt,nlm_len), dtype=np.complex64) # Array of expansion coefficients
nlm[0,0] = 1/np.sqrt(4*np.pi) # Normalized ODF at t=0

### Euler integration of DDRX
for tt in np.arange(1,Nt):
    nlm_prev = nlm[tt-1,:] # Previous solution
    dndt = gamma0 * sf.dndt_DDRX(nlm_prev, S) # DDRX operator (nlm_len x nlm_len matrix)
    nlm[tt,:] = nlm_prev + dt*np.matmul(dndt, nlm_prev) # Complete Euler step
    
# To plot the ODF at time-step tt, use plot_ODF(nlm[tt,:], lm, ax, geo) (see the corresponding demo)
# To derive the a2 structure tensor at time-step tt, use sf.a2(nlm[tt,:]) (see the corresponding demo)
```

### Plotting decay rates
If you are interested in plotting the orientation-dependent decay rates, ![decayrate], see the demo in `demo/ddrx-decayrate`

[decayrate]: http://chart.apis.google.com/chart?cht=tx&chl=\Gamma