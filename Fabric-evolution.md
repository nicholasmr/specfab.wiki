The below demos show how fabric evolution may be modelled for material parcel (polycrystal) in a Lagrangian frame by prescribing the parcel velocity-gradient (`ugrad`) and stress-tensor (`S`) history.

For example, in Rathmann and Lilien (2022) we model a shearing ice parcel subject first to lattice rotation, next DDRX (see also `demo/rheology-compare`):

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/rheology-compare/rheology-compare-ss.png|width=600px]]


## Lattice rotation
Strain-induced rotation of c-axes (Rathmann et al, 2021; Svendsen and Hutter, 1996) can be modelled given a velocity gradient tensor `ugrad` (see also `demo/fabric-evolution`):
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
    nlm[tt,:] = sf.apply_bounds(nlm[tt,:]) # Apply spectral bounds if needed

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
Gamma0 = 10 # DDRX decay-rate magnitude (may depend on temperature, strain-rate, and other factors, see e.g. Richards et al., 2021)

### Numerics 
Nt = 25 # Number of time steps
dt = 0.05 # Time-step size

### Initialize fabric as isotropic
nlm = np.zeros((Nt,nlm_len), dtype=np.complex64) # Array of expansion coefficients
nlm[0,0] = 1/np.sqrt(4*np.pi) # Normalized ODF at t=0

### Euler integration of DDRX
for tt in np.arange(1,Nt):
    nlm_prev = nlm[tt-1,:] # Previous solution
    dndt = Gamma0 * sf.dndt_DDRX(nlm_prev, S) # DDRX operator (nlm_len x nlm_len matrix)
    nlm[tt,:] = nlm_prev + dt*np.matmul(dndt, nlm_prev) # Complete Euler step
    nlm[tt,:] = sf.apply_bounds(nlm[tt,:]) # Apply spectral bounds if needed    

# To plot the ODF at time-step tt, use plot_ODF(nlm[tt,:], lm, ax, geo) (see the corresponding demo)
# To derive the a2 structure tensor at time-step tt, use sf.a2(nlm[tt,:]) (see the corresponding demo)
```

### The decay rate
The normalized DDRX decay rate, ![decayratenorm], is an orientation dependent field that favours grain nucleation (orientation production) in the directions where the resolved basal-plane shear stress is maximal (and decay elsewhere). 
The below figure (see also `demo/ddrx-decayrate`) shows the normalized decay rate in the case of (a) unconfined vertical pure shear, (b) confined verticl pure shear, and (c) vertical simple shear (for details see Rathmann and Lilien, 2021):

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/ddrx-decayrate/ddrx-decayrate.png|width=600px]]

Lilien et al. (2022) proposed modelling the DDRX decay rate **magnitude** as an Arrhenius activation function w.r.t. temperature `T`:

![decayratemag]

where `D` is the strain-rate tensor and `R` the gas constant. Specfabpy provides this function through `Gamma0 = sf.Gamma0(D, T, A, Q)`.

By tuning `A` and `Q` against observed EPICA Dome C measured fabrics (see `demo/ddrx-calibrate-gamma0`), it is possible to constrain these parameters using the classical Nye model for a dome:

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/ddrx-calibrate-gamma0/calibrate-ddrx-L8-EDC.png|width=700px]]

## Continous dynamic recrystallization (CDRX) 

Polygonization (rotation recrystallization, CDRX) accounts for the division of grains along internal sub-grain boundaries when exposed to bending stresses. In effect, CDRX reduces the average grain size upon grain division but does not necessarily change the orientation fabric much (Alley, 1992). The model follows Gödert (2003) by approximating the effect of CDRX on the orientation of grains as a Laplacian diffusive process (although such model will conserve the total number of c-axes/grains).
To model CDRX, add to the fabric operator `dndt` (in the above examples) the CDRX contribution:

```python
dndt += lam*dndt_CDRX(nlm)
```
where `lam` is the CDRX rate-factor magnitude that possibly depends on temperature, stress, strain-rate, etc. (Richards et al., 2021).

## Regularization

[decayrate]: http://chart.apis.google.com/chart?cht=tx&chl=\Gamma
[decayratenorm]: http://chart.apis.google.com/chart?cht=tx&chl=\Gamma/\Gamma_0
[decayratemag]: http://chart.apis.google.com/chart?cht=tx&chl=\Gamma_0=A\sqrt{\frac{1}{2}\bf{D}:\bf{D}}\exp[-Q/(RT)]