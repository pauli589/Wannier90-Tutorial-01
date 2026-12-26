"""Derived numerical tables for the silicon lesson. Requires NumPy only.
Run from the extracted folder with python3 tables.py my_tables
Optional second argument: use a replay directory for the interpolated bands.
The XSFs always come from the 3D reference run, not from matrix-only replay.
"""
from pathlib import Path
import sys
import numpy as np
import csv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'files'))
from si_model import read_vasp,read_w90,build,bands,window_counts,rms
def write(dst,header,rows):
    with dst.open('w',newline='',encoding='utf-8-sig') as out:
        w=csv.writer(out)
        w.writerow(header)
        w.writerows(rows)
def coord(dx):return [format(x,'.10f') for x in dx]
def profile(f,distances):
    # XSF lists the first grid coordinate fastest. Origin and spanning vectors are Cartesian Å.
    s=f.read_text().split('BEGIN_DATAGRID_3D_UNKNOWN')[1].split('END_DATAGRID')[0].strip().splitlines()
    dims=np.fromstring(s[0],sep=' ',dtype=int)
    org=np.fromstring(s[1],sep=' ')
    mat=np.array([np.fromstring(t,sep=' ') for t in s[2:5]])/(dims-1)[:,None]
    grid=np.fromstring(' '.join(s[5:]),sep=' ').reshape(tuple(dims),order='F')
    unit=np.ones(3)/np.sqrt(3)
    midpoint=np.ones(3)*(5.468298/8)
    i=(midpoint+distances[:,None]*unit-org)@np.linalg.inv(mat)
    a=np.floor(i).astype(int)
    assert (a>=1).all() and (a+2<dims).all()
    u=i-a
    # Cubic convolution in each coordinate (Catmull-Rom).
    w=np.stack([-.5*u*(1-u)**2,1.-2.5*u**2+1.5*u**3,.5*u+2*u**2-1.5*u**3,.5*u**2*(u-1)],axis=-1)
    assert np.allclose(w.sum(2),1.)
    j=a[:,:,None]+np.arange(-1,3)
    v=grid[j[:,0,:,None,None],j[:,1,None,:,None],j[:,2,None,None,:]]
    return np.einsum('li,lj,lk,lijk->l',w[:,0],w[:,1],w[:,2],v)
def main(dst,model):
    dst.mkdir(parents=True,exist_ok=False)
    ref=here/'reference'
    x=np.linspace(-4.5,4.5,601)
    prof=[profile(ref/path/f'wannier90_{no:05d}.xsf',x) for path,no in [('01_bonds',1),('02_sp3',1),('02_sp3',5)]]
    w=np.array(prof).T
    aligned=w/w.max(axis=0)
    write(dst/'bond_111.csv',['distance_from_midpoint_A','A1_raw','B1_raw','B5_raw','A1_relative','B1_relative','B5_relative'],[coord([t,*v,*u]) for t,v,u in zip(x,w,aligned)])
    print('Symmetry check for A1 along [111]',np.max(abs(aligned[:,0]-aligned[::-1,0])))
    k,E=read_w90(model/'02_sp3')
    assert k.shape==(216,3) and E.shape==(216,12)
    settings=[(15,9),(17,12),(17,9),(17,7.5)]
    counts=[]
    headers=['index_1based','k1','k2','k3']+[f'E{i+1}_eV' for i in range(12)]
    for o,f in settings:
        out,fr=window_counts(E,o,f)
        bad=(out<8)|(fr>8)
        print('outer',o,'frozen',f,'invalid points',int(bad.sum()),'first',(int(bad.argmax())+1 if bad.any() else 'none'))
        counts.extend([out,fr,(~bad).astype(int)])
        headers.extend([name+f'_{o}_{f}' for name in ('outer','frozen','pass')])
    rows=[[i+1,*coord(g),*coord(v),*[a[i] for a in counts]] for i,(g,v) in enumerate(zip(k,E))]
    write(dst/'windows_216.csv',headers,rows)
    k,v=read_vasp(model/'04_valley')
    assert len(k)==201 and np.allclose(k[:,1],np.linspace(0,.5,201))
    keep=np.logical_and.reduce([np.max(abs(k*m-np.rint(k*m)),axis=1)>2e-5 for m in (6,10,12)])
    assert keep.sum()==194
    vals=np.array([bands(build(model/folder),k)[:,4] for folder in ('02_sp3','05_dense','06_dense12')]).T
    dv=1000*(vals-v[:,4:5])
    print('E5 RMS on 194 test points [meV]',[round(float(rms(x)),6) for x in dv[keep].T])
    rows=[[i+1,*coord([2*g[1]]),int(keep[i]),*coord([v[i,4],*vals[i],*dv[i]])] for i,g in enumerate(k)]
    write(dst/'valley_201.csv',['index_1based','fraction_GX','used_in_RMS','VASP_E5_eV','B6_E5_eV','B10_E5_eV','B12_E5_eV','B6_error_meV','B10_error_meV','B12_error_meV'],rows)
    print('Saved',dst)
if __name__=='__main__':
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'my_tables'),Path(sys.argv[2]) if len(sys.argv)>2 else here/'reference')

