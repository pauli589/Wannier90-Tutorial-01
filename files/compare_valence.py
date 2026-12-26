from si_model import read_w90
import numpy as np
a,x=read_w90('../01_bonds')
b,y=read_w90('.')
assert np.allclose(a,b)
print('k points = %d    valence bands = %d'%(len(a),x.shape[1]))
print('max |A - B| = %.3e eV'%np.max(np.abs(x-y[:,:4])))

