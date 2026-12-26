"""Silicon Wannier90 lesson. Run with Python 3.9+ and NumPy. No plotting dependency."""
from pathlib import Path
import numpy as np
from collections import defaultdict

def read_vasp(d):
    lines=(Path(d)/'EIGENVAL').read_text().splitlines()
    nel,nk,nb=map(int,lines[5].split())
    assert nel==8
    b=[x for x in lines[6:] if x.strip()]
    assert len(b)==nk*(nb+1)
    k=np.array([list(map(float,b[i*(nb+1)].split()[:3])) for i in range(nk)])
    ev=np.array([float(line.split()[1]) for j,line in enumerate(b) if j%(nb+1)]).reshape(nk,nb)
    return k,ev

def read_w90(d):
    f=Path(d)
    s=(f/'wannier90.win').read_text().lower()
    kraw=s.split('begin kpoints')[1].split('end kpoints')[0]
    k=np.fromstring(kraw,sep=' ').reshape(-1,3)
    eig=np.loadtxt(f/'wannier90.eig')
    assert np.allclose(eig[:,0],np.tile(np.arange(1,eig[:,0].max()+1),len(k)))
    assert np.allclose(eig[:,1],np.repeat(np.arange(1,len(k)+1),int(eig[:,0].max())))
    return k,eig[:,2].reshape(len(k),-1)

def build(d):
    """Read H_mn(R) with both Wigner-Seitz degeneracy and centre-dependent distance shifts."""
    d=Path(d)
    with (d/'wannier90_hr.dat').open() as file:
        next(file)
        nw,nr=int(next(file)),int(next(file))
        degen=[]
        while len(degen)<nr:
            degen+=list(map(int,next(file).split()))
        assert len(degen)==nr
        bank={}
        for i,line in enumerate(file):
            a,b,c,m,n,re,im=line.split()
            key=tuple(map(int,(a,b,c,m,n)))
            bank[key]=complex(float(re),float(im))/degen[i//(nw*nw)]
        assert len(bank)==nr*nw*nw
    effective=defaultdict(lambda:np.zeros((nw,nw),complex))
    with (d/'wannier90_wsvec.dat').open() as file:
        assert '.true.' in next(file).lower()
        for line in file:
            key=tuple(map(int,line.split()))
            a,b,c,m,n=key
            multiplicity=int(next(file))
            value=bank.pop(key)/multiplicity
            for _ in range(multiplicity):
                da,db,dc=map(int,next(file).split())
                effective[(a+da,b+db,c+dc)][m-1,n-1]+=value
        assert not bank
    return np.array(list(effective)),np.array(list(effective.values()))

def bands(model,k):
    """k in fractional reciprocal coordinates. Eigenvalues in unshifted eV."""
    R,H=model
    nw=H.shape[-1]
    answer=[]
    for group in np.array_split(np.atleast_2d(k),1+len(k)//400):
        phase=np.exp(2j*np.pi*(group@R.T))
        hk=(phase@H.reshape(len(R),-1)).reshape(-1,nw,nw)
        assert np.max(abs(hk-hk.conj().transpose(0,2,1))) < 2e-4
        answer.append(np.linalg.eigvalsh((hk+hk.conj().transpose(0,2,1))/2))
    return np.concatenate(answer)

def internal_test(d,model):
    k=np.loadtxt(Path(d)/'wannier90_band.kpt',skiprows=1)[:,:3]
    ref=np.loadtxt(Path(d)/'wannier90_band.dat')[:,1].reshape((-1,len(k))).T
    pred=bands(model,k)
    return np.max(abs(pred-ref))

def valley(model,n=4001):
    frac=np.linspace(0,1,n)
    k=frac[:,None]*[0,.5,.5]
    res=bands(model,k)
    i=res[:,4].argmin()
    return frac[i],res[i,4]-res[0,3],res[-1,4]-res[0,3]

def rms(x):
    return np.sqrt(np.mean(x*x))

def window_counts(e,outer=17.,frozen=9.,low=-7.):
    assert low < frozen <= outer
    out=((e>=low)&(e<=outer)).sum(axis=1)
    fr=((e>=low)&(e<=frozen)).sum(axis=1)
    return out,fr
