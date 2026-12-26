"""From the B directory run python3 "$src"/windows.py 17 9. Energies are unshifted."""
import sys
import numpy as np
from si_model import read_w90, window_counts
k,E=read_w90('.')
n=8
top=float(sys.argv[1]) if len(sys.argv)>1 else 17.
frozen=float(sys.argv[2]) if len(sys.argv)>2 else 9.
if not np.isfinite([top,frozen]).all() or not -7 < frozen <= top:
    sys.exit('Use unshifted energies in eV with -7 < frozen <= outer')
if E.shape[1]<n:
    sys.exit('The target subspace needs at least 8 input bands')
no,nf=window_counts(E,top,frozen)
print('k points = %d    input = %d    target = %d'%(len(k),E.shape[1],n))
print('E1 min = %.4f   E8 max = %.4f   E9 min = %.4f eV'%(E[:,0].min(),E[:,7].max(),E[:,8].min()))
print('outer  [-7, %4.1f] eV : %2d to %2d    short = %d'%(top,no.min(),no.max(),(no<n).sum()))
print('frozen [-7, %4.1f] eV : %2d to %2d   excess = %d'%(frozen,nf.min(),nf.max(),(nf>n).sum()))
bad=(no<n)|(nf>n)
if bad.any():
    j=np.where(bad)[0][0]
    print('FAIL at k #%d: %d frozen, %d outer'%(j+1,nf[j],no[j]))
    sys.exit(2)
print('PASS: frozen <= 8 <= outer at all k points')
print('Check interpolation on a separate path next.')

