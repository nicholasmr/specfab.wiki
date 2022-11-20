## ODF expansion series and notation

The grain number distribution is in orientation space is 

   ><img src="https://render.githubusercontent.com/render/math?math=\large\displaystyle \psi(\theta,\phi)=\sum_{l=0}^{L}\sum_{m=-l}^{l}\psi_{l}^{m}Y_{l}^{m}(\theta,\phi)">

The grain orientation distribution function (ODF) is the normalized number distribution 

   ><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \frac{\psi(\theta,\phi)}{N} \quad\text{where}\quad N=\int_{S^2}{\psi}d\Omega=\sqrt{4\pi}\psi_0^0">

The array of complex expansion coefficients is `nlm` =

   ><img src="https://render.githubusercontent.com/render/math?math=\large\displaystyle \bf{\psi} = \left[\psi_0^0,\psi_2^{-2},\psi_2^{-1},\psi_2^{0},\psi_2^{1},\psi_2^{2},\psi_4^{-4},\cdots,\psi_4^{4},\cdots,\psi_L^{-L},\cdots,\psi_L^{L}\right]">

The second- and fourth-order structure tensors, `a2` and `a4`, are

   ><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(2)}=\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i"> &nbsp;and&nbsp; <img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(4)}=\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i">

[psilm]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m

## Spectral and tensorial representations
Converting between spectral and tensorial representations is a linear problem in the sense that
><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(2)}\equiv\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i = \bf{f}(\psi_0^0,\psi_2^{-2},\psi_2^{-1},\psi_2^{0},\psi_2^{1},\psi_2^{2})">
and
><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \bf{a}^{(4)}\equiv\frac{1}{N}\sum_i^N\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i\otimes\bf{c}_i = \bf{g}(\psi_0^0,\psi_2^{-2},\cdots,\psi_2^{2},\psi_4^{-4},\cdots,\psi_4^{4})">
where `f` and `g` are linear in their arguments.

The below code example shows how this is done in practice using specfab:

[psilm]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case
nlm = np.zeros((nlm_len), dtype=np.complex64) # array of expansion coefficients

# a2 to nlm
a2 = np.diag([0.0,0.25,0.75]) # any second-order structure tensor (not necessarily diagonal)
nlm[:6] = sf.a2_to_nlm(a2) # l=2 expansion coefficients for corresponding ODF (a2 is normalized)
# nlm to a2 
a2 = sf.a2(nlm) 
print('a2 is: ', a2)

# a4 to nlm
p = np.array([0,0,1]) # unidirectional fabric where all c-axes are aligned with the z-direction
a4 = np.einsum('i,j,k,l', p,p,p,p) # a4 if ODF = deltafunc(r-p) 
nlm[:] = sf.a4_to_nlm(a4) # l=2,4 expansion coefficients for corresponding ODF (a4 is normalized)
# nlm to a4 
a4 = sf.a4(nlm) 
print('a4 is: ', a4)
```

### Deriving `nlm` from c-axis data (measurements)
To determine `nlm` given a discrete dataset of c-axis orientations, use the above approach for `a4` since it contains more information about the fine-scale ODF structure (i.e. expansion coefficients ![psilm] for `l<=4`, which includes the information contained in `a2`).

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
# Assumes L=<12, larger L not yet implemented.
theta = np.deg2rad(-45) 
phi   = np.deg2rad(45)
nlm_rot1 = sf.rotate_nlm(nlm, theta, 0) # first rotate around y axis in x--z plane
nlm_rot2 = sf.rotate_nlm(nlm_rot1, 0, phi) # next rotate around z axis in x--y plane 
```
`nlm` and `nlm_rot*` can now [[be plotted|Plot-ODF]]:

[[https://github.com/nicholasmr/specfab/raw/main/tests/wigner-d-rotation-test/wigner-d-rotation-test.png|width=600px]]

## Plotting

The orientation distribution function (ODF) can be plotted for a given `nlm` by:
```python
import numpy as np
from specfabpy import specfabpy as sf
lm, nlm_len = sf.init(4) # L=4 truncation is sufficient in this case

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
nlm = np.zeros((nlm_len), dtype=np.complex64) # array of expansion coefficients
nlm[:6] = sf.a2_to_nlm(a2) # a2 contains information about the lowest-order harmonics l=2 only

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

## Reduced form
Not all expansion coefficients are independent if the ODF is real, in which case 
><img src="https://render.githubusercontent.com/render/math?math=\large \displaystyle \psi_l^{-m}=(-1)^m(\psi_l^m)^*">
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
[Lcap]: http://chart.apis.google.com/chart?cht=tx&chl=L