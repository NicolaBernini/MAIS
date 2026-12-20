
"""Core routines for MAIS-O59 part (i): C_5, two quadratic neurons, cross-entropy, lambda=0.
Coordinates: theta = (u1,v1,w1,u2,v2,w2) in R^30; Fourier coords use the orthonormal basis (e0,c1,s1,c2,s2)."""
import numpy as np
a = np.arange(5)
B = np.stack([np.ones(5)/np.sqrt(5),
              np.sqrt(2/5)*np.cos(2*np.pi*a/5), np.sqrt(2/5)*np.sin(2*np.pi*a/5),
              np.sqrt(2/5)*np.cos(4*np.pi*a/5), np.sqrt(2/5)*np.sin(4*np.pi*a/5)], axis=1)
BB = np.kron(np.eye(6), B)
LAB = [f"{k}{i}.{b}" for i in (1,2) for k in 'uvw' for b in ('e0','c1','s1','c2','s2')]
TGT = (a[:,None]+a[None,:])%5
ONEH = np.eye(5)[TGT]
def unpack(th):
    T = th.reshape(2,3,5); return T[:,0,:], T[:,1,:], T[:,2,:]
def forward(th):
    U,V,W = unpack(th)
    S = U[:,:,None] + V[:,None,:]
    g = S**2
    f = np.einsum('iab,ic->abc', g, W)
    m = f.max(axis=2, keepdims=True)
    lse = m[...,0] + np.log(np.exp(f-m).sum(axis=2))
    p = np.exp(f - lse[...,None])
    L = np.mean(lse - np.take_along_axis(f, TGT[...,None], axis=2)[...,0])
    return L, S, g, f, p
def loss(th): return forward(th)[0]
def grad(th):
    L,S,g,f,p = forward(th); U,V,W = unpack(th)
    E = p - ONEH
    dW = np.einsum('iab,abc->ic', g, E)/25
    M = np.einsum('abc,ic->iab', E, W)
    dU = 2*np.einsum('iab,iab->ia', S, M)/25
    dV = 2*np.einsum('iab,iab->ib', S, M)/25
    return np.stack([dU,dV,dW],axis=1).reshape(30)
def hess(th):
    L,S,g,f,p = forward(th); U,V,W = unpack(th)
    E = p - ONEH
    J = np.zeros((5,5,5,2,3,5))
    for i in range(2):
        for x in range(5):
            J[x,:,:,i,0,x] = 2*S[i,x,:,None]*W[i][None,:]
            J[:,x,:,i,1,x] = 2*S[i,:,x,None]*W[i][None,:]
            J[:,:,x,i,2,x] = g[i]
    J = J.reshape(25,5,30); P = p.reshape(25,5)
    C = np.einsum('nc,cd->ncd', P, np.eye(5)) - np.einsum('nc,nd->ncd', P, P)
    H = np.einsum('ncp,ncd,ndq->pq', J, C, J)/25
    M = np.einsum('abc,ic->iab', E, W)
    H2 = np.zeros((2,3,5,2,3,5))
    for i in range(2):
        for x in range(5):
            H2[i,0,x,i,0,x] += 2*M[i,x,:].sum()
            H2[i,1,x,i,1,x] += 2*M[i,:,x].sum()
            for y in range(5):
                H2[i,0,x,i,1,y] += 2*M[i,x,y]; H2[i,1,y,i,0,x] += 2*M[i,x,y]
                t = 2*np.dot(S[i,x,:],E[x,:,y]); H2[i,0,x,i,2,y] += t; H2[i,2,y,i,0,x] += t
                t = 2*np.dot(S[i,:,x],E[:,x,y]); H2[i,1,x,i,2,y] += t; H2[i,2,y,i,1,x] += t
    return H + H2.reshape(30,30)/25
def lossF(qF): return loss(BB@qF)
def gradF(qF): return BB.T@grad(BB@qF)
def hessF(qF): return BB.T@hess(BB@qF)@BB
def margins(th):
    f = forward(th)[3]
    corr = np.take_along_axis(f, TGT[...,None], axis=2)[...,0]
    fo = np.where(ONEH>0, -np.inf, f).max(axis=2)
    return corr-fo
def gauge_vectors_F():
    """4 orthonormal gauge directions in Fourier coords: w_i.e0 ; (u_i.e0 - v_i.e0)/sqrt2."""
    G=np.zeros((4,30))
    for i in range(2):
        G[2*i, 15*i+10] = 1.0
        G[2*i+1, 15*i+0] = 1/np.sqrt(2); G[2*i+1, 15*i+5] = -1/np.sqrt(2)
    return G
def Jperp(qF, r):
    """Linearisation of X_r(q)=P_{q^perp}(-grad L_0(r q)) on T_q S^29 at a stationary q (Fourier coords).
    Returns (29x29 symmetric matrix in an orthonormal tangent basis, tangent basis Q (30x29), mu, stationarity residual)."""
    q = qF/np.linalg.norm(qF)
    g = gradF(r*q); H = hessF(r*q)
    mu = -g@q
    res = np.linalg.norm(g + mu*q)
    # orthonormal basis of q^perp
    A = np.eye(30) - np.outer(q,q)
    Uu,s,Vt = np.linalg.svd(A); Q = Uu[:,:29]
    Jm = -(r*Q.T@H@Q + mu*np.eye(29))
    return Jm, Q, mu, res
def energy_fractions(qF):
    """per neuron: fraction of centred energy on [rho1] and [rho2]; neuron squared norms."""
    T = qF.reshape(2,3,5)
    out=[]
    for i in range(2):
        e1 = (T[i,:,1:3]**2).sum(); e2 = (T[i,:,3:5]**2).sum()
        out.append((e1/(e1+e2) if e1+e2>0 else np.nan, e2/(e1+e2) if e1+e2>0 else np.nan, (T[i]**2).sum()))
    return out
