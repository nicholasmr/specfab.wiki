## Introduction

The below demos show how fabric evolution may be modelled for a material parcel (polycrystal) in a Lagrangian frame.

### Notation
Given a c-axis distribution expanded in terms of spherical harmonics:

$$ \psi(\theta,\phi)=\sum_{l=0}^{L}\sum_{m=-l}^{l}\psi_{l}^{m}Y_{l}^{m}(\theta,\phi) \quad\text{(c-axis distribution function)}, $$

fabric evolution processes can be written as matrix problems involving the vector of complex-valued expansion coefficients (`nlm` in specfab)

$$ {\boldsymbol \psi} = \left[\psi_0^0,\psi_2^{-2},\psi_2^{-1},\psi_2^{0},\psi_2^{1},\psi_2^{2},\psi_4^{-4},\cdots,\psi_4^{4},\cdots,\psi_L^{-L},\cdots,\psi_L^{L}\right]^{\mathrm{T}} \quad\text{(fabric state vector)},$$

such that 

$$ \frac{\partial}{\partial t} {\boldsymbol \psi} = {\bf M} {\boldsymbol \psi} \quad\text{(fabric evolution)},$$

where the operator (matrix) ${\bf M}$ represents the effect of a given fabric process, which may depend on stress, strain-rate, temperature, etc.<br>
To get the total effect of multiple processes acting simultaneously, simply add the operators, e.g.:

$$ {\bf M} = {\bf M_{\mathrm{LROT}}} + {\bf M_{\mathrm{DDRX}}} + {\bf M_{\mathrm{CDRX}}} + \cdots \quad\text{(fabric operator)} . $$

### Modes of deformation
In the following, three different modes of deformation are used to demonstrate the effect of different fabric processes:
<br><br>
[[https://raw.githubusercontent.com/nicholasmr/specfab/main/images/deformation-modes.png|width=630px]]

## Lattice rotation
[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/fabric-evolution/animation-LROT.gif|width=600px]]

The strain-induced rotation of c-axes is modelled given the (local) velocity gradient tensor $\nabla {\bf u}$ [(Svendsen and Hutter, 1996)](https://doi.org/10.3189/S0260305500013525).
The model is a kinematic model in the sense that c-axes rotate in response to the bulk rate of stretching, ${\bf D}$, and spin, ${\bf W}$, thereby allowing the detailed microscopic stress and strain rate fields to be neglected and hence interactions between neighbouring grains to be disregarded.
By moreover requiring that basal planes preserve their orientation when subject to simple shear (like a deck of cards), the rotation of a single c-axis (c-axis velocity field on the unit sphere) can be modelled as 

$$
{\bf \dot{c}} = ({\bf W}-{\bf D}\cdot{\bf c}\otimes{\bf c} + {\bf c}\otimes{\bf c}\cdot{\bf D}) \cdot {\bf c} \quad\text{where}\quad {\bf \dot{c}} = \frac{\partial}{\partial t}{\bf c}\quad\text{(c-axis velocity field)}
.
$$

The corresponding effect on the continuous c-axis distribution is modelled as a conservative advection process on the surface of the unit sphere:

$$ \frac{\partial}{\partial t} \psi = -\nabla_{S^2}\cdot(\psi{\bf \dot{c}}) $$

or

$$ \frac{\partial}{\partial t} {\boldsymbol  \psi} = {\bf M_{\mathrm{LROT}}}{\boldsymbol \psi} \quad\text{(matrix representation)}, $$

where ${\bf M_{\mathrm{LROT}}}$ is given analytically in [Rathmann et al. (2021)](https://doi.org/10.1017/jog.2020.117).

### c-axis velocity field 
The below figure shows examples of the (normalized) c-axis velocity field in the case of (a) unconfined vertical pure shear, (b) confined vertical pure shear, and (c) vertical simple shear:

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/latrot-caxis-velocity/latrot-caxis-velocity.png|width=600px]]

### Code example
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
    M_LATROT = sf.dndt_LATROT(nlm_prev, D,W) # Lattice rotation operator (nlm_len x nlm_len matrix)
    M_REG    = sf.dndt_REG(nlm_prev, D)      # Regularization operator (nlm_len x nlm_len matrix)
    M        = M_LATROT + M_REG
    nlm[tt,:] = nlm_prev + dt*np.matmul(M, nlm_prev) # Complete Euler step
    nlm[tt,:] = sf.apply_bounds(nlm[tt,:]) # Apply spectral bounds if needed

# To plot the ODF at time-step tt, use plot_ODF(nlm[tt,:], lm, ax, geo) (see the corresponding demo)
# To derive the a2 structure tensor at time-step tt, use sf.a2(nlm[tt,:]) (see the corresponding demo)
```

See also `demo/fabric-evolution`.

## Discontinous dynamic recrystallization (DDRX) 
[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/fabric-evolution/animation-DDRX.gif|width=600px]]

DDRX is modelled as a orientation decay/production process on the unit sphere [(Placidi and others, 2010)](https://doi.org/10.1007/s00161-009-0126-0):

$$ \frac{\partial}{\partial t} \psi = \Gamma\psi $$

or

$$ \frac{\partial}{\partial t} {\boldsymbol \psi} = {\bf M_{\mathrm{DDRX}}}{\boldsymbol \psi} \quad\text{(matrix representation)}, $$

where the decay rate 

$$\Gamma = \Gamma_0\left(D- {\langle} D {\rangle}\right) \quad\text{(decay rate)}$$

depends on the decay-rate magnitude $\Gamma_0$  (`Gamma0` in specfab), and the "deformability" $D$ as a function of the stress tensor ${\bf S}$:

$$
D = \frac{({\bf S}\cdot{\bf S}):({\bf c}\otimes{\bf c}) - {\bf S}:({\bf c}\otimes{\bf c}\otimes{\bf c}\otimes{\bf c}):{\bf S}}{{\bf S}:{\bf S}}\quad\text{(deformability)}
.
$$

The average deformability depends on the instantaneous fabric state (specifically, [structure tensors](https://github.com/nicholasmr/specfab/wiki/Spectral-basis) `a2` and `a4`), making the corresponding matrix problem nonlinear by conserving the total number of c-axes (grains), the latter arguably a crude approximation (see [Rathmann and Lilien (2021)](https://doi.org/10.1017/jog.2021.88) for further details).

### Normalized decay rate

The normalized DDRX decay rate $\Gamma/\Gamma_0 = D - \langle D \rangle$ is an orientation dependent field that favours grain nucleation (orientation production) in the directions where the resolved basal-plane shear stress is maximal (and orientation decay elsewhere). 
The below figure (see also `demo/ddrx-decayrate`) shows the normalized decay rate in the case of (a) unconfined vertical pure shear, (b) confined vertical pure shear, and (c) vertical simple shear (for details see [Rathmann and Lilien (2021)](https://doi.org/10.1017/jog.2021.88)):

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/ddrx-decayrate/ddrx-decayrate.png|width=600px]]

### Code example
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
    M = Gamma0 * sf.dndt_DDRX(nlm_prev, S) # DDRX operator (nlm_len x nlm_len matrix)
    nlm[tt,:] = nlm_prev + dt*np.matmul(M, nlm_prev) # Complete Euler step
    nlm[tt,:] = sf.apply_bounds(nlm[tt,:]) # Apply spectral bounds if needed    

# To plot the ODF at time-step tt, use plot_ODF(nlm[tt,:], lm, ax, geo) (see the corresponding demo)
# To derive the a2 structure tensor at time-step tt, use sf.a2(nlm[tt,:]) (see the corresponding demo)
```

<!--
### Decay rate magnitude
Lilien et al. (2022) proposed modelling the DDRX decay rate magnitude, ![decayratemag], as an Arrhenius activation function w.r.t. temperature `T`:

><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \Gamma_0=A\sqrt{\frac{\bf{D}:\bf{D}}{2}}\,\exp[-Q/(RT)]">

where `D` is the strain-rate tensor and `R` the gas constant. Specfab provides this function through `Gamma0 = sf.Gamma0(D, T, A, Q)`.

By tuning `A` and `Q` against observed EPICA Dome C measured fabrics (see `demo/ddrx-calibrate-gamma0`), it is possible to constrain these parameters using the classical Nye (zero-order) model for a dome:

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/ddrx-calibrate-gamma0/calibrate-ddrx-L8-EDC.png|width=700px]]
-->

## Continous dynamic recrystallization (CDRX) 

[[https://raw.githubusercontent.com/nicholasmr/specfab/main/demo/fabric-evolution/animation-CDRX.gif|width=600px]]

Polygonization (rotation recrystallization, CDRX) accounts for the division of grains along internal sub-grain boundaries when exposed to bending stresses. In effect, CDRX reduces the average grain size upon grain division but does not necessarily change the orientation fabric much [(Alley, 1992)](https://doi.org/10.3189/S0022143000003658). The model follows [Gödert (2003)](https://doi.org/10.1007/s001610050095) by approximating the effect of CDRX on the orientation of grains as a Laplacian diffusive process (although such model will conserve the total number of c-axes/grains)

$$\frac{\partial}{\partial t} \psi = \Lambda\nabla^2\psi $$

or

$$ \frac{\partial}{\partial t} {\boldsymbol\psi} = {\bf M_{\mathrm{CDRX}}}{\boldsymbol\psi} \quad\text{(matrix representation)}. $$

To model CDRX, add the CDRX contribution to the total fabric operator ${\bf M}$ (like in the above examples):
```python
M += Lam*sf.dndt_CDRX(nlm)
```
where `Lam` (i.e. $\Lambda$) is the CDRX rate-factor magnitude that possibly depends on temperature, stress, strain-rate, etc. [(Richards et al., 2021)](https://doi.org/10.1016/j.epsl.2020.116718).

## Regularization

[[https://raw.githubusercontent.com/nicholasmr/specfab/8afe59b8847e16761d69abcc5c8ec0327c85e61c/tests/calibrate-regularization/animation.gif|width=700px]]

As $\psi(\theta,\phi)$ becomes anisotropic due to crystal fabric processes, the coefficients $\psi_l^m$ associated with high wavenumber modes (large $l$ and $m$, and thus small-scale structure) must increase in magnitude relative to the low wavenumber coefficients (small $l$ and $m$). One way to visualize this is by the [angular power spectrum](https://en.wikipedia.org/wiki/Spherical_harmonics#Spectrum_analysis)

$$ S(l) = \frac{1}{2l + 1} \sum_{m=-l}^l \left\vert \psi_l^m \right\vert^2 \quad\text{(angular power spectrum)}$$

which grows with time; e.g. the left-hand panel in in the above animation shows how the power spectrum evolves under lattice rotation for unconfined vertical compression (the dashed line denotes the delta-function spectrum).

If the expansion series is truncated at $l=L$, then $l{\gt}L$ modes cannot evolve, and the truncated solution will reach an unphysical quasi-steady state. To prevent this, regularization must be introduced.
Specfab uses Laplacian hyper diffusion for regularization

$$ \frac{\partial}{\partial t} \psi_l^m={\nu}[l(l+1)]^{k}\psi_l^m $$

or

$$ \frac{\partial}{\partial t} {\boldsymbol \psi} = {\bf M_{\mathrm{REG}}} {\boldsymbol \psi} \quad\text{(matrix representation)} $$

that can be added to the fabric evolution operator ${\bf M}$ as follows:
```python
M += sf.dndt_REG(nlm, D)
```
This allows the growth of high wavenumber modes to be disproportionately damped (green line compared to red line in animation above).
However, `sf.dndt_REG()` is currently only calibrated for $L = 4,6,8,20$ &mdash; that is, optimal values of $\nu$ and $k$ are only available for these truncations.

As a rule of thumb, regularization affects the highest and next-highest modes $l{\geq}L-2$ and can therefore not be expected to evolve freely. 
This, in turn, means that e.g. [structure tensors](https://github.com/nicholasmr/specfab/wiki/Spectral-basis) (`a2` and `a4`) and directional [enhancement factors](https://github.com/nicholasmr/specfab/wiki/Strainrate-enhancement-factors) ( $E_{ij} $) will be affected unless $L{\geq}8$ is chosen. For further details, see `tests/calibrate-regularization`.