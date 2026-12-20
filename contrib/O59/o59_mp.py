
"""High-precision (mpmath) loss / gradient / Hessian / J_perp for MAIS-O59 part (i).  Independent of the float64 code path.
theta in position space is indexed idx(i,kind,x)=15*i+5*kind+x with kind 0=u,1=v,2=w; Fourier coords use (e0,c1,s1,c2,s2)."""
import mpmath as mp
def basis():
    Bm = mp.matrix(5,5)
    for x in range(5):
        Bm[x,0] = 1/mp.sqrt(5)
        for k in (1,2):
            Bm[x,2*k-1] = mp.sqrt(mp.mpf(2)/5)*mp.cos(2*mp.pi*k*x/5)
            Bm[x,2*k]   = mp.sqrt(mp.mpf(2)/5)*mp.sin(2*mp.pi*k*x/5)
    return Bm
def to_pos(qF):
    Bm = basis(); th=[mp.mpf(0)]*30
    for blk in range(6):
        for x in range(5):
            th[5*blk+x] = mp.fsum(Bm[x,j]*qF[5*blk+j] for j in range(5))
    return th
def to_fourier_vec(g):
    Bm = basis(); out=[mp.mpf(0)]*30
    for blk in range(6):
        for j in range(5):
            out[5*blk+j] = mp.fsum(Bm[x,j]*g[5*blk+x] for x in range(5))
    return out
def to_fourier_mat(H):
    Bm = basis(); BBm = mp.zeros(30,30)
    for blk in range(6):
        for x in range(5):
            for j in range(5): BBm[5*blk+x,5*blk+j] = Bm[x,j]
    return BBm.T*H*BBm
def loss_grad_hess_pos(th, want_hess=True):
    idx = lambda i,kind,x: 15*i+5*kind+x
    L = mp.mpf(0); g=[mp.mpf(0)]*30; H = mp.zeros(30,30) if want_hess else None
    for a in range(5):
        for b in range(5):
            t=(a+b)%5
            S=[th[idx(i,0,a)]+th[idx(i,1,b)] for i in range(2)]; G=[s*s for s in S]
            f=[G[0]*th[idx(0,2,c)]+G[1]*th[idx(1,2,c)] for c in range(5)]
            fm=max(f); ex=[mp.e**(fc-fm) for fc in f]; Zs=mp.fsum(ex); p=[e_/Zs for e_ in ex]
            L += fm+mp.log(Zs)-f[t]
            e=[p[c]-(1 if c==t else 0) for c in range(5)]
            M=[mp.fsum(e[c]*th[idx(i,2,c)] for c in range(5)) for i in range(2)]
            for i in range(2):
                g[idx(i,0,a)] += 2*S[i]*M[i]; g[idx(i,1,b)] += 2*S[i]*M[i]
                for c in range(5): g[idx(i,2,c)] += G[i]*e[c]
            if want_hess:
                # active parameters and their Jacobian columns (df_c/dparam)
                params=[]; cols=[]
                for i in range(2):
                    col=[2*S[i]*th[idx(i,2,c)] for c in range(5)]
                    params += [idx(i,0,a), idx(i,1,b)]; cols += [col, col]
                    for c in range(5):
                        params.append(idx(i,2,c)); cols.append([G[i] if cc==c else mp.mpf(0) for cc in range(5)])
                n=len(params)
                # C J
                CJ=[[p[c]*cols[k][c] - p[c]*mp.fsum(p[d]*cols[k][d] for d in range(5)) for c in range(5)] for k in range(n)]
                for k in range(n):
                    for l in range(k,n):
                        v = mp.fsum(cols[k][c]*CJ[l][c] for c in range(5))
                        H[params[k],params[l]] += v
                        if l!=k: H[params[l],params[k]] += v
                for i in range(2):
                    ua,vb = idx(i,0,a), idx(i,1,b)
                    H[ua,ua] += 2*M[i]; H[vb,vb] += 2*M[i]; H[ua,vb] += 2*M[i]; H[vb,ua] += 2*M[i]
                    for c in range(5):
                        wc = idx(i,2,c); v = 2*S[i]*e[c]
                        H[ua,wc] += v; H[wc,ua] += v; H[vb,wc] += v; H[wc,vb] += v
    L/=25; g=[x/25 for x in g]
    if want_hess: H = H/25
    return L, g, H
def loss_grad_hess_F(qF_scaled, want_hess=True):
    L,g,H = loss_grad_hess_pos(to_pos(qF_scaled), want_hess)
    return L, to_fourier_vec(g), (to_fourier_mat(H) if want_hess else None)
def householder_tangent_basis(q):
    """30x29 orthonormal basis of q^perp: columns 2..30 of the Householder reflector sending e_1 to q."""
    n=len(q); v=[q[i]-(1 if i==0 else 0) for i in range(n)]; vv=mp.fsum(x*x for x in v)
    Q = mp.zeros(n,n-1)
    for j in range(1,n):
        for i in range(n):
            Q[i,j-1] = (1 if i==j else 0) - (2*v[i]*v[j]/vv if vv!=0 else 0)
    return Q
def jperp(q, r):
    """q: list of 30 mpf (Fourier coords, any nonzero vector; it is normalised here). Returns dict(mu, residual, eigenvalues (descending), L)."""
    nq = mp.sqrt(mp.fsum(x*x for x in q)); q=[x/nq for x in q]
    L,g,H = loss_grad_hess_F([r*x for x in q])
    mu = -mp.fsum(gi*qi for gi,qi in zip(g,q))
    res = mp.sqrt(mp.fsum((gi+mu*qi)**2 for gi,qi in zip(g,q)))
    Q = householder_tangent_basis(q)
    Jm = -(r*(Q.T*H*Q) + mu*mp.eye(29))
    Jm = (Jm+Jm.T)/2
    ev = sorted(mp.eigsy(Jm, eigvals_only=True), reverse=True)
    return dict(mu=mu, residual=res, eig=ev, L=L, q=q)
def newton_stationary(q, r, iters=12, tol=None):
    """Newton for grad L(r q) + mu q = 0, |q|=1 in the full 31-dim system."""
    nq = mp.sqrt(mp.fsum(x*x for x in q)); q=[x/nq for x in q]
    L,g,H = loss_grad_hess_F([r*x for x in q]); mu = -mp.fsum(gi*qi for gi,qi in zip(g,q))
    for it in range(iters):
        K = mp.zeros(31,31); F = mp.zeros(31,1)
        for i in range(30):
            for j in range(30): K[i,j] = r*H[i,j] + (mu if i==j else 0)
            K[i,30] = q[i]; K[30,i] = q[i]; F[i] = -(g[i]+mu*q[i])
        F[30] = -(mp.fsum(x*x for x in q)-1)/2
        d = mp.lu_solve(K, F)
        q=[q[i]+d[i] for i in range(30)]; mu += d[30]
        L,g,H = loss_grad_hess_F([r*x for x in q])
        res = mp.sqrt(mp.fsum((gi+mu*qi)**2 for gi,qi in zip(g,q)))
        if tol is not None and res<tol: break
    nq = mp.sqrt(mp.fsum(x*x for x in q)); q=[x/nq for x in q]
    return q, mu, res
