"""Small-system nonaffine elasticity in 3D. Unit masses, unstressed springs."""
import numpy as np
from scipy.linalg import qr


def ratios(K, G):
    """Isotropic 3D K/G and Poisson ratio. NaN denotes an indeterminate ratio."""
    K, G = np.broadcast_arrays(np.asarray(K, float), np.asarray(G, float))
    if np.any(K < 0) or np.any(G < 0):
        raise ValueError("Expected stable moduli")
    with np.errstate(divide='ignore', invalid='ignore'):
        return K/G, (3*K-2*G)/(6*K+2*G)


def theory(z, rho=1., kappa=1., R0=1., model="network"):
    """PRB 2011 Eq. 17 and Scientific Reports 2016, Fig. 2 and text."""
    corrections = {"network": (0., 0.), "packing": (0., .087),
                   "full": (.0218, .087)}
    g, k = corrections[model]
    dz = np.asarray(z, float) - 6
    inputs = np.asarray([rho, kappa, R0], float)
    if not np.all(np.isfinite(inputs)) or np.any(inputs <= 0):
        raise ValueError("Positive finite density, stiffness and separation required")
    if np.any(dz < 0) or not np.all(np.isfinite(dz)):
        raise ValueError("Use the rigid branch z >= 6")
    scale = rho*kappa*R0**2
    G, K = scale*(dz/30 + g), scale*(dz/18 + k)
    kg, nu = ratios(K, G)
    return dict(G=G, K=K, K_over_G=kg, nu=nu)


def pressure(dz, alpha, z0=10.6, jump_ratio=1.5):
    """Schlegel et al. Eq. 14, with Kcorr = jump_ratio * alpha."""
    x = np.asarray(dz, float)
    return alpha*(jump_ratio*x**2 + (2/3)*x**3)/z0**2


def geometry(x, edges, box):
    """One bond per pair, orthorhombic periodic minimum images."""
    x, e = np.asarray(x, float), np.asarray(edges)
    L = np.broadcast_to(np.asarray(box, float), (3,))
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError("Expected finite N by 3 coordinates")
    if np.any(L <= 0) or not np.isfinite(L).all():
        raise ValueError("Invalid box")
    if e.ndim != 2 or e.shape[1] != 2 or not len(e) or e.dtype.kind not in 'iu':
        raise ValueError("Expected integer pairs")
    if e.min() < 0 or e.max() >= len(x) or len(np.unique(np.sort(e,axis=1),axis=0)) != len(e):
        raise ValueError("Invalid or repeated bond")
    i,j = e.T
    r = x[j]-x[i]
    r -= L*np.rint(r/L)
    d = np.linalg.norm(r, axis=1)
    if np.any(d == 0) or np.any(np.isclose(abs(r), L/2, rtol=1e-12, atol=0)):
        raise ValueError("Zero length or ambiguous periodic image")
    n = r/d[:,None]
    B = np.zeros((len(e), len(x), 3))
    B[np.arange(len(e)),i] = -n
    B[np.arange(len(e)),j] = n
    return B.reshape(len(e), -1), n, d, L.prod()


def network(N=48, z=8., seed=7):
    """Random positions, periodic local candidate edges, rigid backbone by pivoted QR."""
    m = round(N*z/2)
    if N < 12 or m < 3*N-3 or m > N*(N-1)//2:
        raise ValueError("Choose N >= 12 and a feasible contact count")
    rng = np.random.default_rng(seed)
    L = N**(1/3)
    x = L*rng.random((N,3))
    pairs = np.column_stack(np.triu_indices(N, 1))
    # Restrict the dense rigidity matrix to a local candidate pool.
    v = x[pairs[:,1]]-x[pairs[:,0]]
    lengths = np.linalg.norm(v-L*np.rint(v/L),axis=1)
    pool = pairs[np.argsort(lengths)[:max(9*N,m)]]
    B = geometry(x, pool, L)[0]
    _, R, piv = qr(B.T*rng.uniform(.95,1.05,len(pool)), pivoting=True, mode='economic')
    rank = 3*N-3
    if abs(R[rank-1,rank-1]) < 1e-9:
        raise ValueError("Backbone not rigid. Try a different seed")
    order = np.r_[piv[:rank],rng.permutation(piv[rank:])]
    return x, pool[order[:m]], L


def response(x, edges, box, kappa=1., rtol=1e-10):
    """Return orientationally averaged isotropic moduli and mode-resolved terms."""
    B, n, d, V = geometry(x, edges, box)
    k = np.broadcast_to(np.asarray(kappa,float), d.shape)
    if not np.isfinite(k).all() or np.any(k <= 0) or not 0 < rtol < 1:
        raise ValueError("Invalid stiffness or cutoff")
    # Volumetric strain, three engineering shears, two traceless normal strains.
    a,b,c = n.T
    A = d[:,None]*np.column_stack([np.ones(len(d))/3, a*b, a*c, b*c,
                                   (a*a-b*b)/2, (a*a+b*b-2*c*c)/np.sqrt(12)])
    H = B.T @ (k[:,None]*B)
    Xi = -B.T @ (k[:,None]*A)
    lam, modes = np.linalg.eigh(H)
    keep = lam > rtol*lam[-1]
    if lam[0] < -rtol*lam[-1]:
        raise ArithmeticError("Unexpected negative Hessian eigenvalue")
    coupling = modes[:,keep].T @ Xi
    reduction = coupling**2 / (V*lam[keep,None])
    affine = (k[:,None]*A**2).sum(axis=0)/V
    u = modes[:,keep] @ (coupling/lam[keep,None])
    relaxed = (k[:,None]*(A+B@u)**2).sum(axis=0)/V
    G, K = relaxed[1:].mean(), relaxed[0]
    kg, nu = ratios(K,G)
    den = np.abs(B.T)**2 @ ((k*A[:,1])**2)
    den = den.reshape(-1,3).sum(1)
    num = (Xi[:,1].reshape(-1,3)**2).sum(1)
    local = 1 - np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)
    # Full ordered tensor, including diagonal strain channels.
    T = B.T @ ((k*d)[:,None]*np.einsum('mi,mj->mij',n,n).reshape(-1,9))
    return dict(z=2*len(d)/len(x), G=G, K=K, K_over_G=kg, nu=nu,
                GA=affine[1:].mean(), KA=affine[0], GNA=reduction[:,1:].sum()/5,
                KNA=reduction[:,0].sum(), omega=np.sqrt(lam[keep]),
                nullity=int((~keep).sum()), Xi=Xi, u=u, affine=affine, relaxed=relaxed,
                modal=reduction, FIS_xy=local, FIS_all=1-(T*T).sum()/(2*((k*d)**2).sum()))


def fis_check(module, x, edges, box):
    """Pass exactly the selected graph to FIS-atomistic for unit spring stiffness."""
    B,n,d,_ = geometry(x,edges,box)
    rows = [[] for _ in x]
    for (i,j),r,s in zip(edges,n*d[:,None],d):
        rows[i].append((j,r,s))
        rows[j].append((i,-r,s))
    structure = module.Structure(['X']*len(x),x,np.eye(3)*box,np.ones(3,bool))
    out = module.compute_channel(structure, rows, np.ones(len(x),bool), 'xy','distance',{})
    np.testing.assert_allclose(out['FIS'],response(x,edges,box)['FIS_xy'],atol=1e-10)
    return out['FIS']
