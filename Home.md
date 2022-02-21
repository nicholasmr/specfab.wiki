# specfabpy demos

The below demos require `specfabpy` and the latest version of `numpy` (see main README page).

Once installed, load the requires packaged and initialize `specfabpy` by running

```python
import numpy as np
from specfabpy import specfabpy as sf
sf.init(8) # L=8 truncation is sufficient for most cases
```

### Notation
* The second-order structure tensor ![f1] is `a2` (3x3 matrix)
* The vector (array) of spectral expansion coefficients ![f2] is `nlm`

[f1]: http://chart.apis.google.com/chart?cht=tx&chl=\bf{a}^{(2)}=\langle\bf{c}^2\rangle
[f2]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_l^m

## Converting between structure tensors and expansion coefficients
Converting between spectral and tensorial representations is accomplished by:
```python
# a2 --> nlm
a2 = np.diag([0.25,0.25,0.75]) # any second-order structure tensor (not necessarily diagonal)
nlm = sf.a2_to_nlm(a2) # expansion coefficients psi_l^m (sorted 1D array)

# nlm --> a2 
a2 = sf.a2(nlm) 
```

## Plotting the ODF
The orientation distribution function (ODF) can be plotted for a given `nlm` by:
```python
insert code
```

## Bulk enhancement factors
Bulk polycrystalline enhancement factors can be calculated as follows:
```python
insert code
```

## Fabric evolution: Lattice rotation
Strain-induce rotation of c-axes can be modelled given the velocity gradient tensor `ugrad`:
```python
insert code
```

## Fabric evolution: DDRX
Discontinous dynamic recrystallization (DDRX) 
```python
insert code
```
