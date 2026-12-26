"""Interpolation for the opening shot. k coordinates are Cartesian in units of 2pi/a.
Uses the reconstructed H(R), including all WS weights and translations, from case B12.
No band matching by symmetry. Every valley is sampled independently.
"""
from pathlib import Path
import numpy as np,sys
def grid(d):
 from si_model import build,bands
 r,h=build(d)
 axes=np.array([[1,1,0],[0,1,1],[1,0,1]])
 w=r@axes
 origin=np.abs(w).max()
 # Sparse H(R) in a rectangular box of translations, in units a/2.
 A=np.zeros((2*origin+1,)*3+(8,8),complex)
 A[tuple((w+origin).T)]=h
 def calc(x,y,z):
  def basis(q):
   return np.exp(1j*np.pi*np.outer(q,np.arange(-origin,origin+1)))
  a=np.tensordot(basis(z),A,axes=(1,2))
  a=np.tensordot(basis(y),a,axes=(1,2))
  res=[]
  for xx in np.array_split(x,1+len(x)//32):
   b=np.tensordot(basis(xx),a,axes=(1,2))
   if np.max(abs(b-b.conj().swapaxes(-1,-2)))>2e-4:raise ValueError('non-Hermitian')
   res.append(np.linalg.eigvalsh(.5*(b+b.conj().swapaxes(-1,-2))))
  return np.concatenate(res)
 local=np.linspace(-.109375,.109375,29)
 main=np.linspace(.6484375,1.0234375,49)
 # Make a precise cross section through Gamma and two different X directions.
 q=np.linspace(-1.25,1.25,401)
 output={'q':q}
 data=calc(q,np.array([0.]),q)[:,0]
 output['sheets']=data
 k=np.array([0.,.5,.5])*q[:,None]
 err=abs(data[len(q)//2]-bands((r,h),k)).max()
 print('line test',err,flush=True)
 assert err<1e-9
 # Direct 3D sampling around all six X directions.
 vbm=calc([0.],[0.],[0.])[0,0,0,3]
 cb=calc([0.],[0.],[.845])[0,0,0,4]
 output.update(vbm=vbm,cb=cb,level=cb+.070)
 print('CB / VBM / difference',cb,vbm,cb-vbm,flush=True)
 for j in range(3):
  for si,sg in enumerate([1,-1]):
   ax=[local]*3
   ax[j]=main if sg==1 else -main[::-1]
   u=calc(*ax)[...,4]
   pt=tuple(xx[ix] for xx,ix in zip(ax,np.unravel_index(np.argmin(u),u.shape)))
   print(j,sg,'valley',pt,'min',u.min(),'boundary',min(min(z[0].min(),z[-1].min()) for z in (np.moveaxis(u,i,0) for i in range(3))),flush=True)
   assert all(min(z[0].min(),z[-1].min())>output['level'] for z in (np.moveaxis(u,i,0) for i in range(3)))
   output['v'+str(2*j+si)]=u
   output['start'+str(2*j+si)]=np.array([x[0] for x in ax])
   output['step'+str(2*j+si)]=np.array([x[1]-x[0] for x in ax])
 np.savez_compressed('landscape.npz',**output)
if __name__=='__main__':
 location=Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
 sys.path.insert(0,str(location/'files'))
 folder=location/'reference'
 if not folder.exists():folder=location/'live'
 grid(folder/'06_dense12')

