"""Run from live/ with python3 "$src"/check.py. Also works for matrix-only exercises."""
from si_model import *
import sys, re, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def load_energy():
    f=Path('00_scf/OUTCAR')
    if f.exists():
        found=None
        with f.open(errors='replace') as stream:
            for row in stream:
                name,sep,rest=row.partition(':')
                if sep and name.strip()=='E-fermi':
                    found=float(rest.split()[0])
        if found is None or not np.isfinite(found):
            raise ValueError('SCF energy missing or invalid in 00_scf/OUTCAR. Check electronic convergence and the final E-fermi line.')
        return found
    return float(Path('00_scf/EF.txt').read_text())
def off(k,m):
    return np.max(np.abs(m*k-np.rint(k*m)),axis=1)>2e-5
def evaluate():
    for d in ('01_bonds','02_sp3'):
        if not (Path(d)/'wannier90_hr.dat').is_file():
            raise FileNotFoundError('Finish both models first, missing '+d+'/wannier90_hr.dat')
    ef=load_energy()
    k,v=read_vasp('03_check')
    kg,vg=read_vasp('04_valley')
    assert len(k)==160 and len(kg)==201 and np.allclose(kg[:,1],np.linspace(0,.5,201)) and np.allclose(kg[:,1],kg[:,2]) and np.max(abs(kg[:,0]))<1.e-6
    fine=np.linspace(0,1,4001)[:,None]*[0,.5,.5]
    vbm=vg[0,3]
    print('Reference E_F = %.4f eV | VBM = %.6f eV'%(ef,vbm))
    print('Gamma-X     minimum at      gap/eV    RMS*/meV   max*/meV')
    print('VASP 201        %6.4f    %9.6f     ---        ---'%(kg[vg[:,4].argmin(),1]*2,vg[:,4].min()-vbm))
    models=[];table={}
    data=dict(k=k,ref=v,gk=kg,gref=vg,q=fine,ef=ef)
    for label,folder,N in [('A6','01_bonds',6),('B6','02_sp3',6),('B10','05_dense',10),('B12','06_dense12',12)]:
        d=Path(folder)
        if not (d/'wannier90_hr.dat').is_file():continue
        model=build(d)
        test=internal_test(d,model)
        if test>=3e-4:raise ValueError('Disagreement with Wannier90 output, check .win, _hr.dat and _wsvec.dat')
        w=bands(model,k)
        ng=w.shape[1]
        err=(w-v[:,:ng])*1000.
        stats={'bands':ng,'path_rms_valence':rms(err[:,:4]),'max_valence':abs(err[:,:4]).max(),'native_max_meV':test*1000}
        data[label]=w
        if ng>4:
            wref=bands(model,kg)
            fine_ev=bands(model,fine)
            data[label+'fine']=fine_ev
            data[label+'line']=wref
            xx=fine_ev[:,4].argmin()
            # Identical set of validation points for a fair comparison.
            keep=off(kg,6)&off(kg,10)&off(kg,12)
            dv=1000*(wref[:,4]-vg[:,4])
            dg=fine_ev[xx,4]-fine_ev[0,3]
            stats.update(gap=dg,min_frac=xx/4000,gx_nr=int(keep.sum()),gx_rms=rms(dv[keep]),gx_max=abs(dv[keep]).max(),gx_rms201=rms(dv),gx_max201=abs(dv).max(),max_first5=abs(err[:,:5]).max(),rms_first5=rms(err[:,:5]))
            print('%-8s        %6.4f    %9.6f    %6.2f    %7.2f'%(label,xx/4000,dg,stats['gx_rms'],stats['gx_max']))
            models.append((label,w,fine_ev,N))
        table[label]=stats
    print('* band 5 on %d common off-grid Gamma-X points'%int(keep.sum()))
    print('Path: 160 k records, including segment endpoints')
    for name,S in table.items():
        print('%-4s valence RMS %6.2f meV  | native check %.3f meV'%(name,S['path_rms_valence'],S['native_max_meV']))
    print('Saved bands.png, valley.png, metrics.json')
    Path('metrics.json').write_text(json.dumps(table,indent=2,default=float))
    np.savez_compressed('results.npz',**data)
    # Distances are computed for this silicon primitive basis, not a conventional cube.
    segs=[slice(i,i+40) for i in range(0,160,40)]
    cell=.5*5.468298*np.array([[1,1,0],[0,1,1],[1,0,1]])
    B=2*np.pi*np.linalg.inv(cell).T
    q=np.zeros(160)
    for h in segs:q[h]=q[max(0,h.start-1)]+np.r_[0,np.cumsum(np.linalg.norm(np.diff(k[h],axis=0)@B,axis=1))]
    t=q[[0,39,79,119,159]]
    c='#007b87';d='#c46021';dark='#14324a'
    plt.rcParams.update({'font.size':12,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':dark,'axes.labelcolor':dark,'text.color':dark,'xtick.color':dark,'ytick.color':dark})
    fig,axes=plt.subplots(1,2,figsize=(13.6,6.5),layout='constrained',sharey=True)
    for ax,(name,result,nb) in zip(axes,[('A6',data['A6'],4),(models[-1][0],models[-1][1],8)]):
        for x in t:ax.axvline(x,color='#b7c6cf',lw=.8,zorder=-2)
        ax.axhline(0.,color='#93a3b5',ls='--',lw=1)
        for i,h in enumerate(segs):
            p=ax.plot(q[h],result[h]-ef,c=c,lw=1.9)
            pp=ax.scatter(np.repeat(q[h],nb),v[h,:nb].ravel()-ef,s=10,edgecolor=d,linewidth=.8,facecolors='white',zorder=4)
        ax.set(xlim=(t[0],t[-1]),ylim=(-12.7,10.2),xticks=t,xticklabels=['L',r'$\Gamma$','X','U | K',r'$\Gamma$'])
        ax.set_title(('Four isolated valence bands' if nb==4 else 'Eight bands after disentanglement')+'   /   '+name,loc='left',fontsize=14,pad=13)
        ax.legend([pp,p[0]],['VASP','Wannier90'],loc='lower right',frameon=True,fontsize=10)
    axes[0].set_ylabel(r'$E-E_F^{\mathrm{SCF}}$  (eV)')
    fig.savefig('bands.png',dpi=190,facecolor='white')
    plt.close(fig)
    fig,axes=plt.subplots(2,1,figsize=(9,7.5),layout='constrained',sharex=True,gridspec_kw={'height_ratios':[2,1]})
    x=2*kg[:,1]
    ax=axes[0]
    ax.scatter(x,vg[:,4]-vbm,s=21,edgecolor=dark,facecolors='white',lw=.9,label='VASP  /  201 points',zorder=4)
    axes[1].axhline(0,color='#9db2c4',lw=1)
    for (name,w,fine_ev,N),col in zip(models,[d,c,'#735bc1']):
        ax.plot(2*fine[:,1],fine_ev[:,4]-vbm,color=col,lw=2.2,label=f'Wannier90  /  {N} x {N} x {N}')
        axes[1].plot(x,1000*(data[name+'line'][:,4]-vg[:,4]),color=col,lw=1.9)
    ax.set(xlim=(.66,1.005),ylim=(.53,.94))
    ax.set_title('Silicon  /  conduction band along '+r'$\Gamma\rightarrow X$',loc='left',pad=13)
    ax.legend(frameon=False,fontsize=10)
    axes[1].set(xlabel=r'Fraction of the $\Gamma \rightarrow X$ distance',ylabel='W90 - VASP  (meV)')
    ax.set_ylabel('Energy above VASP VBM  (eV)')
    fig.savefig('valley.png',dpi=190,facecolor='white')
    plt.close(fig)
if __name__=='__main__':evaluate()
