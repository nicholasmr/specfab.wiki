# specfab Python module demos

The below demos require `specfabpy` and the latest version of `numpy` (see main README page).
Once installed, load the packages and initialize `specfabpy` by running

```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient for many cases
```
where 
* `nlm_len=len(nlm)` is the number of complex expansion coefficients, ![f3], when the series is truncated at `l=L`
* `lm` is the list of integers (`l`,`m`) associated with each ![f3] in the expansion-coefficient array `nlm` 

### Notation
* The array of complex expansion coefficients is <br> `nlm` = ![f4]
* The second-order structure tensor (3x3 matrix) is <br> `a2` = ![f1] 
* The fourth-order structure tensor (3x3x3x3 tensor) is <br> `a4` = ![f2]

[f1]: http://chart.apis.google.com/chart?cht=tx&chl=\bf{a}^{(2)}=\langle\bf{c}^2\rangle=\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i
[f2]: http://chart.apis.google.com/chart?cht=tx&chl=\bf{a}^{(4)}=\langle\bf{c}^4\rangle=\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i
[f3]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m
[f4]: http://chart.apis.google.com/chart?cht=tx&chl=[\psi_0^0,\psi_2^{-2},\psi_2^{-1},\psi_2^{0},\psi_2^{1},\psi_2^{2},\psi_4^{-4},\cdots,\psi_4^{4},\cdots,\psi_L^{-L},\cdots,\psi_L^{L}]

## Converting between structure tensors and expansion coefficients
Converting between spectral and tensorial representations is accomplished by:
```python
nlm = np.zeros((nlm_len), dtype=np.complex64) # expansion coefficients psi_l^m (sorted 1D array)

### a2 
# a2 to nlm
a2 = np.diag([0.0,0.25,0.75]) # any second-order structure tensor (not necessarily diagonal)
nlm[:6] = sf.a2_to_nlm(a2) # get l=2 expansion coefficients
# nlm to a2 
a2 = sf.a2(nlm) 

### a4
# a4 to nlm
p = np.array([0,0,1]) # unidirectional fabric where all c-axes are aligned with the z-direction
a2 = np.einsum('i,j', p,p) # a2 if psi = deltafunc(r-p) 
a4 = np.einsum('i,j,k,l', p,p,p,p) # a4 if psi = deltafunc(r-p) 
nlm[:] = sf.a4_to_nlm(a2, a4) # get l=2,4 expansion coefficients
# nlm to a4 
a4 = sf.a4(nlm) 
```

*Note:* If you wish to determine `nlm` given a discrete dataset of c-axis orientations, use the above approach for `a4` since it contains more information about the fine-scale ODF structure, ![f3] for `l<=4`, which includes the information contained in `a2`.

## Plotting the ODF
The orientation distribution function (ODF) can be plotted for a given `nlm` by:
```python
import scipy.special as sp
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import cmasher as cmr
import cartopy.crs as ccrs

def plot_ODF(nlm, lm, ax, geo, cmap='Greys', cblabel='$\psi/N$ (ODF)', lvls=np.linspace(0.0,0.4,9), tickintvl=4, latres=60, plotAxes=False):
   
    # Discretize over S^2
    theta = np.linspace(0,   np.pi,   latres) # co-lat
    phi   = np.linspace(0, 2*np.pi, 2*latres) # lon
    phi, theta = np.meshgrid(phi, theta) # gridded 
    lon, colat = phi, theta
    lat = np.pi/2-colat
    _,nlm_len = lm.shape
    F = np.real(np.sum([ nlm[ii]*sp.sph_harm(lm[1][ii], lm[0][ii], phi,theta) for ii in np.arange(nlm_len) ], axis=0))
    F[F<0] = 0 # hide numerical/truncation errors
    
    # Plot    
    cmap = cmr.get_sub_cmap(cmap, 0.05, 1) # don't include pure white for visibility
    h = ax.contourf(np.rad2deg(lon), np.rad2deg(lat), F, transform=ccrs.PlateCarree(), levels=lvls, extend='max', cmap=cmap, nchunk=5) # "nchunk" argument must be larger than 0 for constant-ODF (isotropy) to be plotted correctly.

    # Add grid lines
    kwargs_gridlines = {'ylocs':np.arange(-90,90+30,30), 'xlocs':np.arange(0,360+45,45), 'linewidth':0.5, 'color':'black', 'alpha':0.25, 'linestyle':'-'}
    gl = ax.gridlines(crs=ccrs.PlateCarree(), **kwargs_gridlines)
    gl.xlocator = mticker.FixedLocator(np.array([-135, -90, -45, 0, 90, 45, 135, 180]))

    # Colorbar
    cb = plt.colorbar(h, ax=ax, fraction=0.075, aspect=9,  orientation='horizontal', pad=0.1, ticks=lvls[::tickintvl])   
    cb.set_label(cblabel)
    cb.ax.xaxis.set_ticks(lvls, minor=True)
    
    if plotAxes:
        ax.plot([0],[90], marker=r'$z$', ms=9, c='tab:red',   transform=geo) # z axis
        ax.plot([90],[0], marker=r'$y$', ms=9, c='tab:blue',  transform=geo) # y axis
        ax.plot([0],[0],  marker=r'$x$', ms=9, c='tab:green', transform=geo) # x axis

    return h, cb   

### Plot ODF
    
# Make synthetic ODF
a2 = np.diag([0.0,0.5,0.5]) # an arbitrary a2
nlm = np.zeros((nlm_len), dtype=np.complex64) # expansion coefficients psi_l^m (sorted 1D array)
nlm[:6] = sf.a2_to_nlm(a2) # a2 contains only information about the lowest-order harmonics l=0,2

# Setup figure
fig = plt.figure(figsize=(3,4))
inclination, rot = 45, +45 # view angle
prj, geo = ccrs.Orthographic(rot, 90-inclination), ccrs.Geodetic()
ax = plt.subplot(projection=prj)
ax.set_global() # show entire S^2

# Plot
h, cb = plot_ODF(nlm, lm, ax, geo, plotAxes=True)
fig.tight_layout()
plt.show()
```

## Bulk enhancement factors
Bulk polycrystalline enhancement factors given `a4` (or `a2`) can be calculated as follows for a linear combination of Taylor and Sachs homogenization schemes:
```python
### Make synthetic ODF
# Suppose the fabric is unidirectional with all c-axes aligned in z-direction
p = np.array([0,0,1]) # unidirectional fabric aligned with the z-direction
# ...then psi = deltafunc(r-p), and therefore (Rathmann et al., 2021)
a2 = np.einsum('i,j', p,p) # outer product
a4 = np.einsum('i,j,k,l', p,p,p,p) # outer product
# ...and the expansion coefficients are given by
nlm = np.zeros((nlm_len), dtype=np.complex64) # expansion coefficients
#nlm[:6] = sf.a2_to_nlm(a2) # using a2 only gives different behaviour
nlm[:15] = sf.a4_to_nlm(a2, a4)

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
```

## Fabric evolution: Lattice rotation
Strain-induced rotation of c-axes can be modelled given the velocity gradient tensor `ugrad`:
```python
insert code (will be done soon)
```

## Fabric evolution: DDRX
Discontinous dynamic recrystallization (DDRX) 
```python
insert code (will be done soon)
```
