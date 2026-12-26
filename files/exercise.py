"""Run from inside 02_sp3. Compare the same 6x6x6 calculation at two frozen windows."""
from si_model import *
import subprocess as sp, re
import sys,os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def run(top):
    if not np.isfinite(top) or abs(top-round(top,1))>1e-6:
        raise ValueError('Use a frozen upper limit in eV with at most one decimal place')
    if not -7 < top <= 17:
        raise ValueError("Use a frozen upper limit above -7 eV and no greater than 17 eV")
    if abs(top-9)<1e-8:
        raise ValueError("9.0 eV is the original model. Try 7.5 for the exercise.")
    here=Path.cwd()
    if not (here/'wannier90_hr.dat').is_file() or not (here/'interface.win').is_file():raise RuntimeError('Run inside 02_sp3 after the first .win calculation.')
    k,e=read_w90(here)
    assert e.shape==(216,12)
    initial=(here/'post.win').read_text()
    assert re.search(r'(?m)^dis_froz_max\s*=\s*9\.0\s*$',initial)
    validate=window_counts(e,17,top)
    if not (np.all(validate[0]>=8) and np.all(validate[1]<=8)):
        raise ValueError('Invalid window counts. Check windows.py 17 ' + str(top))
    d=here.parent/('test_f%03d'%int(round(top*10)))
    post=re.sub('(?m)^dis_froz_max *= *[0-9.]+',f'dis_froz_max = {top:.1f}',initial)
    post='\n'.join(l for l in post.splitlines() if not l.strip().startswith('wannier_plot'))+'\n'
    d.mkdir(exist_ok=False)
    for ext in ['eig','amn','mmn']:
        nm='wannier90.'+ext
        (d/nm).symlink_to(Path('..')/here.name/nm)
    (d/'wannier90.win').write_text((here/'interface.win').read_text()+post)
    with (d/'run.log').open('w') as log:
        sp.run(['wannier90.x','wannier90'],cwd=d,stdout=log,stderr=sp.STDOUT,check=True)
    s=(d/'wannier90.wout').read_text()
    assert all(n in s for n in ['All done','Wannierisation convergence criteria satisfied','Disentanglement convergence criteria satisfied'])
    print('Reused .amn / .mmn / .eig   |   results in ../'+d.name)
    k,V=read_vasp(Path('../04_valley'))
    q=2*k[:,1]
    u=np.linspace(0,1,4001)
    f,ax=plt.subplots(figsize=(9,5.5),layout='constrained')
    ax.scatter(q,V[:,4]-V[0,3],s=16,facecolor='white',edgecolor='#203b54',lw=.8,label='direct VASP',zorder=4)
    print('model          k_min       gap (eV)')
    print('VASP          %7.4f    %11.6f'%(q[V[:,4].argmin()],V[:,4].min()-V[0,3]))
    results={'k':u}
    for name,c,folder in [('9.0','#007e83',here),(f'{top:.1f}','#c56026',d)]:
        model=build(folder)
        assert internal_test(folder,model)<3.e-4
        bands_q=bands(model,u[:,None]*[0,.5,.5])
        energy=bands_q[:,4]-bands_q[0,3]
        results[name]=energy
        at=energy.argmin()
        print('frozen %-4s   %7.4f    %11.6f'%(name,u[at],energy[at]))
        ax.plot(u,energy,lw=2.3,c=c,label='frozen max = '+name+' eV')
        ax.plot(u[at],energy[at],'o',c=c,ms=8)
    ax.set(xlim=(.65,1.005),ylim=(.50,.99),xlabel=r'Fraction of the $\Gamma \longrightarrow X$ distance',ylabel='Band 5 relative to own VBM at Gamma (eV)',title='Si   /   same input mesh, two frozen windows')
    ax.legend(frameon=False,loc='upper right')
    f.savefig(d/'exercise.png',dpi=180)
    plt.close(f)
    np.savez_compressed(d/'exercise.npz',**results)
    print('Saved exercise.png')
if __name__=='__main__':run(float(sys.argv[1]) if len(sys.argv)>1 else 7.5)
