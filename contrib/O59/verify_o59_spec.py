#!/usr/bin/env python3
"""Independent check of the MAIS-O59 part (i) verification spec (work on a MAIS problem, MAIS-O59).

Depends only on mpmath.  Nothing here uses a hand-derived gradient or Hessian: both are obtained from the
loss L_0 exactly as written in MAIS-A5 (Definition "Training ensemble"), by central differences in
90-digit arithmetic (step 1e-20, truncation error ~1e-38 relative to the derivatives' scale).

usage:  python verify_o59_spec.py [o59_spec_points.json]
"""
import json, sys, mpmath as mp
mp.mp.dps = 90
STEP = mp.mpf(10)**-20

def basis():
    B = mp.matrix(5, 5)
    for x in range(5):
        B[x, 0] = 1/mp.sqrt(5)
        for k in (1, 2):
            B[x, 2*k-1] = mp.sqrt(mp.mpf(2)/5)*mp.cos(2*mp.pi*k*x/5)
            B[x, 2*k] = mp.sqrt(mp.mpf(2)/5)*mp.sin(2*mp.pi*k*x/5)
    return B
B = basis()

def loss_fourier(qF):
    """L_0 at the parameter whose Fourier coordinates are qF (list of 30)."""
    th = [mp.fsum(B[x, j]*qF[5*blk+j] for j in range(5)) for blk in range(6) for x in range(5)]
    u = [th[0:5], th[15:20]]; v = [th[5:10], th[20:25]]; w = [th[10:15], th[25:30]]
    tot = mp.mpf(0)
    for a in range(5):
        for b in range(5):
            f = [sum((u[i][a]+v[i][b])**2*w[i][c] for i in range(2)) for c in range(5)]
            m = max(f)
            tot += m + mp.log(mp.fsum(mp.e**(fc-m) for fc in f)) - f[(a+b) % 5]
    return tot/25

def grad_fd(x):
    g = []
    for i in range(30):
        xp = list(x); xm = list(x); xp[i] += STEP; xm[i] -= STEP
        g.append((loss_fourier(xp)-loss_fourier(xm))/(2*STEP))
    return g

def hess_fd(x):
    H = mp.zeros(30, 30); L0 = loss_fourier(x)
    Lp = []; Lm = []
    for i in range(30):
        xp = list(x); xm = list(x); xp[i] += STEP; xm[i] -= STEP
        Lp.append(loss_fourier(xp)); Lm.append(loss_fourier(xm))
        H[i, i] = (Lp[i]-2*L0+Lm[i])/STEP**2
    for i in range(30):
        for j in range(i+1, 30):
            xpp = list(x); xmm = list(x)
            xpp[i] += STEP; xpp[j] += STEP; xmm[i] -= STEP; xmm[j] -= STEP
            # (L(+,+) - L(+,0) - L(0,+) + 2L0 - L(-,0) - L(0,-) + L(-,-)) / (2 h^2)
            H[i, j] = H[j, i] = (loss_fourier(xpp)-Lp[i]-Lp[j]+2*L0-Lm[i]-Lm[j]+loss_fourier(xmm))/(2*STEP**2)
    return H

def tangent_basis(q):
    v = [q[i]-(1 if i == 0 else 0) for i in range(30)]; vv = mp.fsum(t*t for t in v)
    Q = mp.zeros(30, 29)
    for j in range(1, 30):
        for i in range(30):
            Q[i, j-1] = (1 if i == j else 0) - 2*v[i]*v[j]/vv
    return Q

def check(pt):
    r = mp.mpf(pt['r']); q = [mp.mpf(s) for s in pt['q0']]
    n = mp.sqrt(mp.fsum(t*t for t in q)); q = [t/n for t in q]
    x = [r*t for t in q]
    g = grad_fd(x); H = hess_fd(x)
    mu = -mp.fsum(a*b for a, b in zip(g, q))
    res = mp.sqrt(mp.fsum((a+mu*b)**2 for a, b in zip(g, q)))
    Q = tangent_basis(q)
    J = -(r*(Q.T*H*Q) + mu*mp.eye(29)); J = (J+J.T)/2
    ev = sorted(mp.eigsy(J, eigvals_only=True), reverse=True)
    dmax = max(abs(a-mp.mpf(b)) for a, b in zip(ev, pt['eig']))
    rel = max(abs(a-mp.mpf(b))/abs(mp.mpf(b)) for a, b in zip(ev, pt['eig']))
    gauge = sum(1 for e in ev if abs(e+mu) < mp.mpf(10)**-30)
    resc = sum(1 for e in ev if abs(e+2*mu) < mp.mpf(10)**-15)   # exact at the stationary point; q0 is its 17-digit rounding
    npos = sum(1 for e in ev if e > 0)
    ok = dmax < mp.mpf(10)**-24 and abs(mu-mp.mpf(pt['mu'])) < mp.mpf(10)**-24 and npos == pt['n_positive'] and gauge >= 4 and resc >= 2
    print("%-16s r=%-3g mu=%s  |mu-spec|=%s  residual=%s  max|eig-spec|=%s  max rel=%s  #positive=%d  #eig equal to -mu: %d  #eig equal to -2mu: %d  %s" % (
        pt['id'], pt['r'], mp.nstr(mu, 20), mp.nstr(abs(mu-mp.mpf(pt['mu'])), 3), mp.nstr(res, 3), mp.nstr(dmax, 3), mp.nstr(rel, 3), npos, gauge, resc, 'PASS' if ok else 'FAIL'))
    return ok

if __name__ == '__main__':
    spec = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'o59_spec_points.json'))
    results = [check(pt) for pt in spec['points']]
    print('ALL PASS' if all(results) else 'SOME FAILED')
    sys.exit(0 if all(results) else 1)
