"""Generate the three figures. Run from the repository root."""
import numpy as np
import matplotlib.pyplot as plt
from elasticity import theory, network, response, pressure

teal, rust, navy = '#00786e', '#b64a20', '#163349'
plt.rcParams.update({'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.labelcolor':navy, 'text.color':navy, 'font.size':11,
                     'axes.titleweight':'bold', 'svg.fonttype':'none',
                     'svg.hashsalt':'jam', 'axes.grid':True, 'grid.alpha':.16})


def comparisons():
    fig,ax = plt.subplots(1,2,figsize=(11,4.4),layout='constrained')
    x,y = np.loadtxt('data/shear.csv',delimiter=',',skiprows=1).T
    t = np.linspace(0,.36,120)
    ax[0].plot(t,theory(6+t,rho=6*.64/np.pi)['G'],color=teal,lw=2.5,label='Eq. 17 at φ = 0.64')
    tx,ty = np.loadtxt('data/printed_line.csv',delimiter=',',skiprows=1).T
    ax[0].plot(tx,ty,'--',color=rust,lw=1.6,label='Printed theory line')
    ax[0].scatter(x,y,color=navy,label='O’Hern et al. (digitized)',s=30)
    ax[0].set(xlabel='Excess coordination  Δz',ylabel='G  (reduced units)',
              title='Shear of harmonic spheres',xlim=(0,.37),ylim=(0,.019))
    x,y = np.loadtxt('data/emulsion.csv',delimiter=',',skiprows=1).T
    basis = pressure(x,1)
    alpha = basis@y/(basis@basis)
    t = np.linspace(0,4.6,151)
    ax[1].plot(t,pressure(t,alpha),color=rust,lw=2.5,label=f'Eq. 14 refit, α = {alpha:.2f} kPa')
    ax[1].scatter(x,y,color=navy,s=16,label='Jorjadze et al. (digitized)')
    ax[1].set(xlabel='Excess coordination  Δz',ylabel='Pressure increment  (kPa)',
              title='Compression of emulsions',xlim=(0,4.65))
    for a in ax:
        a.legend(frameon=False,loc='upper left',fontsize=10)
    return fig


def moduli():
    fig,axes = plt.subplots(2,2,figsize=(10,6.7),layout='constrained')
    dz = np.geomspace(.01,5,170)
    for model,label,color,style in [('network','Random network',navy,'-'),
                                    ('packing','Packing, zero shear offset',teal,'--'),
                                    ('full','Packing, both offsets',rust,':')]:
        vals = theory(6+dz, model=model)
        for ax,key,title in zip(axes.flat,['G','K','K_over_G','nu'],
                                 ['Shear modulus  G / S','Bulk modulus  K / S',
                                  'Bulk-to-shear ratio  K/G','Poisson ratio  ν']):
            ax.plot(dz,vals[key],style,c=color,lw=2.3,label=label)
            ax.set(title=title,xscale='log',xlabel='Δz')
            if key != 'nu':
                ax.set_yscale('log')
    axes[0,0].legend(frameon=False,fontsize=9)
    return fig


def numerical():
    fig,ax = plt.subplots(1,3,figsize=(12,3.8),layout='constrained')
    z = np.arange(6,11,.5)
    keys = ['G','K']
    for j,key in enumerate(keys):
        raw = []
        for seed in range(6):
            x,e,L = network(48,11.,seed)
            values = []
            for zi in z:
                graph = e[:round(zi*len(x)/2)]
                result = response(x,graph,L)
                scale = result[key+'A'] * (30 if key=='G' else 18)/zi
                values.append(result[key]/scale)
            raw.append(values)
        ax[j].errorbar(z,np.mean(raw,0),yerr=np.std(raw,0,ddof=1),fmt='o',ms=4,
                       color=navy,capsize=2,label='6 graphs, mean ± SD')
        ax[j].plot(z,theory(z)[key],color=teal,label='Isotropic theory')
        ax[j].set(xlabel='Mean coordination z',ylabel=key+' / S',title=['Shear','Compression'][j])
        ax[j].legend(frameon=False,fontsize=9)
    ex = response(*network())
    ax[2].hist(ex['omega'],bins=18,density=True,color=teal)
    ax[2].set(xlabel='Frequency ω',ylabel='Density (unit area)',title='Modes at z = 8')
    return fig


if __name__ == '__main__':
    for fn in (comparisons,moduli,numerical):
        fig = fn()
        fig.savefig(fn.__name__+'.svg',metadata={'Date':None})
        plt.close(fig)
