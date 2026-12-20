"""C5 two-neuron certificate. Python 3, pip install mpmath==1.3.0
Run: python c5_certificate.py > c5_enclosures.txt
Optional: --matrices c5_matrices.txt also dumps the interval proof matrices.
No external data. All decisions use interval arithmetic or exact rationals.
Point linear algebra ONLY proposes centers, preconditioners and test bases.

Proof outline
-------------
Write G for the active gradient rows and H for the weighted margin Hessian
minus 3 gamma I. The Jacobian in (q,gamma,lambda) order has block rows
(H,-3q,G^T), (G,-1,0), (0,0,1^T). The bound L<1 proves both R and every
Jacobian invertible. beta+L*r<r makes id-R F a contraction into the box.
Euler's identity at the fixed point gives 3 gamma = 3 gamma ||q||^2.
Each constant shift of w or opposite constant shift of u,v annihilates
every gradient, so stationarity forces q orthogonal to all four shifts.
These directions remain in the system and H acts on them by -3 gamma.

For the max problem in (q,t) with t<=m_k(q), active gradients (G,-1)
and the sphere normal (q,0) are independent: G has full row rank and
q=G^T lambda/(3 gamma), sum lambda=1. A feasible first-order direction
(d,s) with s>=0 satisfies Gd>=s and q.d=0. Taking the positive weighted
sum forces s=0 and Gd=0. Thus the critical cone is exactly ker G times
{0}. H is the q block of the Lagrangian Hessian for sphere multiplier
3 gamma/2 and the other blocks vanish. The certified strict negativity
on this cone proves strict local maximality by the second-order test.
The KKT uniqueness radius is not asserted to be an optimality radius.
"""
import sys
import argparse
from fractions import Fraction
import mpmath
from mpmath import mp, iv

mp.prec = 340
iv.prec = 400
I = iv.mpf
zero, one = I(0), I(1)
sym = I([-1, 1])
r = one / 10**32
u = """0.01433439125499595505742703716712161608647
0.2630804228560827049209608256482810848886
-0.3112624585366044689567664197482535956053
-0.0183841747669987000569327958389734659313
0.005252335458166291697216248234600429343162""".split()
w = """0 -0.02252809987748889109124139863484059576303
-0.3877695697998352261792863227133472385066
0.1121534687291564116177951886869264497327
-0.05670548096829267788593926411612571207923""".split()
g0 = '0.0008403462295029875171700182106432002861366'
A = [(0,2,0),(0,2,1),(0,3,0),(0,3,4),(1,1,1),(1,3,3),
     (1,4,2),(1,4,3),(2,0,0),(2,0,1),(2,4,2),(3,0,0),
     (3,0,4),(3,1,3),(4,1,2),(4,1,3),(4,2,2),(4,4,4)]
C = range(5)
allk = [(a,b,c) for a in C for b in C for c in C if (a+b)%5 != c]
inactive = [k for k in allk if k not in A]
labels = [f'{v}.{t}' for v in ('u1','v1','w1','u2','v2','w2')
          for t in ('e0','c1','s1','c2','s2')] + ['gamma'] + ['lambda'+str(k) for k in A]

def neg(s):
    return s[1:] if s.startswith('-') else '-'+s

def decimal(s):
    f = Fraction(s)
    return I(f.numerator) / f.denominator

def rational(t):
    sign, man, exp, bits = t
    if bits < 0:
        raise ArithmeticError('nonfinite endpoint')
    return Fraction((-1 if sign else 1)*int(man)) * Fraction(2)**int(exp)

def ends(x):
    return tuple(map(rational, x._mpi_))

def fmt(x, digits=42):
    # Print outward, even for negative numbers. Never round through float.
    lo, hi = ends(x)
    if not lo and not hi:
        return '[0, 0]'
    v = max(abs(lo),abs(hi))
    e = len(str(v.numerator))-len(str(v.denominator))
    if v < Fraction(10)**e:
        e -= 1
    p = digits-1-e
    factor = Fraction(10)**p
    def show(n):
        s = str(abs(n)).zfill(digits)
        if -5 <= e < digits-1:
            s = s.zfill(p+1)
            s = s[:-p]+'.'+s[-p:]
        else:
            s = s[0]+'.'+s[1:]+'e'+str(len(s)-1-p)
        return ('-' if n<0 else '')+s
    return '['+show((lo*factor)//1)+', '+show(-((-hi*factor)//1))+']'

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def positive(x, name):
    check(x > 0, name+' must be strictly positive, got '+fmt(x,60))

def maximum(xs):
    xs = list(xs)
    return I([max(x.a for x in xs), max(x.b for x in xs)])

def minimum(xs):
    return -maximum(-x for x in xs)

def norm(v):
    return maximum(abs(x) for x in v)

def inf(M):
    return maximum(sum(map(abs,row),zero) for row in M)

def dot(v,w):
    return sum((x*y for x,y in zip(v,w)),zero)

def tr(M):
    return [list(row) for row in zip(*M)]

def mul(M,N):
    Nt = tr(N)
    return [[dot(row,col) for col in Nt] for row in M]

def defect(M):
    return [[I(int(i==j))-v for j,v in enumerate(row)] for i,row in enumerate(M)]

def mid(x):
    return mp.make_mpf(x.mid._mpi_[0])

def point(M):
    return mp.matrix([[mid(x) for x in row] for row in M])

def lift(M):
    return [[I(M[i,j]) for j in range(M.cols)] for i in range(M.rows)]

def dump(name,M):
    if matrices:
        print(name,len(M),len(M[0]),file=matrices)
        for i,row in enumerate(M):
            for j,x in enumerate(row):
                print(i,j,fmt(x,80),file=matrices)

# Algebraic Fourier table. sin(2*pi/5), sin(4*pi/5) are both positive.
h = iv.sqrt(I(5))
t = iv.sqrt(I(2)/5)
c1,c2 = (h-1)/4, -(h+1)/4
s1,s2 = iv.sqrt(10+2*h)/4, iv.sqrt(10-2*h)/4
co,si = [one,c1,c2,c2,c1], [zero,s1,s2,-s2,-s1]
F = [[one/h,t*co[a],t*si[a],t*co[2*a%5],t*si[2*a%5]] for a in C]
forms = {(a,b,c):(F[a]+F[b],[x-y for x,y in zip(F[(a+b)%5], F[c])])
         for a,b,c in allk}

def evaluate(q,k,grad=False):
    # m = sum x^2 y, x = l.(u,v), y = z.w
    l,z = forms[k]
    val, row = zero,[]
    for i in (0,15):
        x,y = dot(l,q[i:i+10]),dot(z,q[i+10:i+15])
        val += x*x*y
        if grad:
            row.extend(2*x*y*a for a in l)
            row.extend(x*x*b for b in z)
    return val,row

def system(X, jac=True):
    q,g,lam = X[:30],X[30],X[31:]
    vals,G = zip(*(evaluate(q,k,True) for k in A))
    G = list(G)
    GT = tr(G)
    f = [dot(row,lam)-3*g*qi for row,qi in zip(GT,q)]
    f += [v-g for v in vals] + [sum(lam,zero)-1]
    if not jac:
        return f
    H = [[zero]*30 for _ in range(30)]
    for i in range(30):
        H[i][i] = -3*g
    for k,mult in zip(A,lam):
        l,z = forms[k]
        for i in (0,15):
            xx = 2*mult*dot(z,q[i+10:i+15])
            xy = 2*mult*dot(l,q[i:i+10])
            for j,a in enumerate(l):
                for b in range(j,10):
                    H[i+j][i+b] += xx*a*l[b]
                for b in C:
                    H[i+j][i+10+b] += xy*a*z[b]
    for i in range(30):
        for j in range(i):
            H[i][j] = H[j][i]
    J = [row+[-3*gq]+col for row,gq,col in zip(H,q,GT)]
    J += [row+[-one]+[zero]*18 for row in G] + [[zero]*31+[one]*18]
    return f,J,G,H

def kkt():
    check(len(A)==len(set(A))==18 and len(inactive)==82,'bad active set')
    u2 = [neg(v) if i in (0,1,3) else v for i,v in enumerate(u)]
    w2 = [neg(v) if i in (2,4) else v for i,v in enumerate(w)]
    strings = u+u+w+u2+u2+w2+[g0]
    q = list(map(decimal,strings[:30]))
    G0 = point([evaluate(q,k,True)[1] for k in A])
    guess = mp.lu_solve(G0*G0.T, G0*(3*mp.mpf(g0)*mp.matrix(list(map(mid,q)))))
    strings += [mp.nstr(x,60) for x in guess]
    x = list(map(decimal,strings))
    X = [v+sym*r for v in x]
    print('Closed infinity box, radius 1e-32 in every coordinate. Exact centers and outer bounds')
    for name,s,b in zip(labels,strings,X):
        print(name,s,fmt(b,48))
    positive(X[30],'gamma on box')
    f,J0,_,_ = system(x)
    fx,J,G,H = system(X)
    R = lift(point(J0)**-1)
    E = defect(mul(R,J))
    L = inf(E)
    step = [dot(row,f) for row in R]
    beta = norm(step)
    K = [v-d+dot(row,[sym*r]*49) for v,d,row in zip(x,step,E)]
    for title,M in [('Fourier',F),('J_center',J0),('R',R),('J_box',J),('I-RJ_box',E)]:
        dump(title,M)
    print('coordinate | F(center) | F(box) | R F(center) | K(box)')
    for args in zip(labels,f,fx,step,K):
        print(args[0],*(fmt(v,65 if j==3 else 18) for j,v in enumerate(args[1:])))
    print('||F(center)||_inf',fmt(norm(f)))
    print('beta = ||R F(center)||_inf',fmt(beta))
    print('L = ||I-R J(box)||_inf',fmt(L))
    print('beta + L*r',fmt(beta+L*r))
    print('r - (beta + L*r)',fmt(r-(beta+L*r)))
    positive(one-L,'Jacobian Neumann gap 1-L')
    positive(r-(beta+L*r),'strict Krawczyk inclusion gap')
    print('bound for ||J^-1||_inf via ||R||/(1-L)',fmt(inf(R)/(one-L)))
    # T = id - R F contracts on the original box. A posteriori error at
    # any point y in it is <= ||R F(y)||/(1-L), using the SAME R and L.
    y = [I(mid(v)) for v in K]
    positive(r-norm([a-b for a,b in zip(y,x)]),'refinement center clearance')
    fy = system(y,False)
    err = norm([dot(row,fy) for row in R])/(one-L)
    Y = [v+sym*err for v in y]
    positive(r-norm([a-b for a,b in zip(Y,x)]),'refined box clearance')
    print('Refinement error bound',fmt(err))
    for name,v in zip(labels,Y):
        print('root',name,fmt(v,78))
    print('root norm squared',fmt(dot(Y[:30],Y[:30]),78))
    print('PASS 1. Unique root in original box, J nonsingular throughout.')
    return X,Y,G,H

def feasibility(X,Y):
    print('Active triple | lambda(box) | m(box) | m(box)-gamma(box)')
    for k,mult in zip(A,X[31:]):
        v = evaluate(X,k)[0]
        print(k,fmt(mult),fmt(v),fmt(v-X[30],15))
    print('min lambda(box)',fmt(minimum(X[31:])))
    print('min lambda(root)',fmt(minimum(Y[31:]),72))
    positive(minimum(X[31:]),'minimum multiplier')
    gaps = []
    print('Inactive triple | m(box) | m(box)-gamma(box)')
    for k in inactive:
        v = evaluate(X,k)[0]
        gaps.append(v-X[30])
        print(k,fmt(v),fmt(gaps[-1]))
    print('min inactive gap(box)',fmt(minimum(gaps)))
    print('min inactive gap(root)',fmt(minimum(evaluate(Y,k)[0]-Y[30] for k in inactive),72))
    positive(minimum(gaps),'minimum inactive gap')
    print('min gap(box) - 0.00148',fmt(minimum(gaps)-decimal('0.00148')))
    print('PASS 2. Positive multipliers and strict inactivity throughout original box.')

def curvature(X,Y,G,H):
    # At the root: G^T lambda=3 gamma q, sum lambda=1. Hence the tangent
    # condition plus equal derivatives is equivalent to G d=0.
    S = [[x/(3*X[30]) for x in row] for row in H]
    gp = point(G)
    U = mp.eigsy(gp.T*gp)[1][:,:12]
    B = U.T*point(S)*U
    d,V = mp.eigsy((B+B.T)/2)
    P = lift(U*V)
    D = sorted([I(x) for x in d])
    # Verify M=[G;P^T] is invertible. Let Z be its last 12 inverse
    # columns. Then G Z=0, P^T Z=I and rank(G)=18, so Z spans ker G.
    M = G+tr(P)
    W = lift(point(M)**-1)
    E = defect(mul(W,M))
    rho = inf(E)
    print('rho = ||I-W M||_inf',fmt(rho))
    positive(one-rho,'bordered gradient matrix Neumann gap')
    print('rank G = 18, kernel dimension = 12')
    # Z - W_last = (I-WM) Z. This bound applies to each entry.
    Wlast = [row[18:] for row in W]
    eta = rho*inf(Wlast)/(one-rho)
    print('bound for ||Z-W_last||_inf',fmt(eta))
    Z = [[x+sym*eta for x in row] for row in Wlast]
    T = mul(tr(Z),Z)
    N = mul(tr(Z),mul(S,Z))
    diff = [[v-D[i] if i==j else v for j,v in enumerate(row)]
            for i,row in enumerate(N)]
    alpha,eps = inf(defect(T)),inf(diff)
    print('alpha = ||I-Z^T Z||_inf',fmt(alpha))
    print('eps = ||Z^T S Z-diag(D)||_inf',fmt(eps))
    positive(one-alpha,'Gram matrix lower bound')
    # Symmetric matrices: spectral norm <= infinity norm. For unit y,
    # |y^T N y / (y^T T y) - y^T diag(D) y| <= delta. Courant-Fischer
    # therefore gives ordered eigenvalue enclosures, including repeats.
    delta = (eps+alpha*norm(D))/(one-alpha)
    print('uniform Rayleigh quotient error bound',fmt(delta))
    for title,m in [('G_box',G),('H_box',H),('S_box',S),('P',P),('M',M),
                    ('W',W),('I-WM',E),('Z',Z),('T',T),('N',N),('N-diag(D)',diff)]:
        dump(title,m)
    print('Descending index | test diagonal | normalized eigenvalue | unscaled eigenvalue')
    bounds = []
    for i,di in enumerate(reversed(D),1):
        ev = di+sym*delta
        bounds.append(ev)
        print(i,fmt(di,40),fmt(ev,34),fmt(ev*(3*X[30]),34))
    positive(-maximum(bounds),'negative definiteness clearance')
    # Two independent translations per neuron: w.e0 and (u.e0-v.e0).
    # All have zero margin derivatives and Hessian action identically.
    positive(-one-bounds[4],'separation of four translation eigenvalues')
    print('Four largest eigenvalues exactly [-1, -1] after normalization.')
    # For each neuron the orbit (exp(t)u,exp(t)v,exp(-2t)w) preserves
    # all margins. Its velocity d=(u,v,-2w) belongs to ker G. Along
    # the orbit the three gradient blocks scale by exp(-t),exp(-t),
    # exp(2t), so differentiating and using stationarity gives
    # (sum lambda_k Hess m_k)d = -3 gamma d. The two velocities have
    # disjoint supports. The following checks isolate their multiplicity.
    for i in (0,15):
        direction = Y[i:i+10]+[-2*v for v in Y[i+10:i+15]]
        size = dot(direction,direction)
        print('squared norm of scaling direction',1+i//15,fmt(size,60))
        positive(size,'nonzero scaling direction')
    positive(-I(2)-bounds[6],'separation of two scaling eigenvalues')
    print('Fifth and sixth eigenvalues exactly [-2, -2] after normalization.')
    print('Unscaled maximum at root',fmt(-3*Y[30],72))
    print('PASS 3. Negative definite restriction, dimension 12.')

def energy(X,Y):
    for i in (0,15):
        for box,Q in [('original box',X),('root',Y)]:
            def power(pair):
                return sum((Q[i+j+k]*Q[i+j+k] for j in (0,5,10) for k in pair),zero)
            low,high = power((1,2)),power((3,4))
            positive(low+high,'centered energy')
            digits = 44 if box=='original box' else 72
            print('neuron',1+i//15,box)
            print('  class 1',fmt(low,digits))
            print('  class 2',fmt(high,digits))
            print('  centered total',fmt(low+high,digits))
            print('  fraction',fmt(low/(low+high),digits))
    print('PASS 4. Centered energy fractions enclosed independently.')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matrices',type=argparse.FileType('w',encoding='ascii'))
    matrices = parser.parse_args().matrices
    print('Python',sys.version.split()[0],'mpmath',mpmath.__version__,'iv bits',iv.prec,'mp proposal bits',mp.prec)
    print('All interval endpoints printed outward. Matrix indices start at zero.')
    stage = 1
    try:
        X,Y,G,H = kkt()
        stage = 2
        feasibility(X,Y)
        stage = 3
        curvature(X,Y,G,H)
        stage = 4
        energy(X,Y)
    except Exception as exc:
        print('NOT CERTIFIED, step',stage,type(exc).__name__,str(exc))
        raise
    finally:
        if matrices:
            matrices.close()
    print('CERTIFIED strict local maximiser (49-coordinate infinity box radius 1e-32).')

