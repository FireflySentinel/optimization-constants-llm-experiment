"""22a: certificate for the fixed rational field. python-flint 0.9.0."""
from math import comb, lcm
from functools import cache
from flint import fmpq, fmpq_mpoly_ctx, fmpz_mat, arb, arb_mat, ctx
from pressure_data import d, g, ycoef

if not __debug__:
    raise RuntimeError("assertions must be enabled")

def series(x, coeff):
    a, b = 1, 2*x-1
    ans = 0
    for v in coeff:
        ans += a*v
        a, b = b, 2*(2*x-1)*b-a
    return ans

u, w = fmpq_mpoly_ctx.get(['u','w']).gens()
r, t = u**2, 1-w
h, q = r*(1-r), u*(1-r)
G = series(u, g)/d
Y = series(u, [series(w, row) for row in ycoef])/d
p = (1-r)*(1+w)**2/4+r+h*Y
lam = 1-(1-u)**23*(1+23*u)/250
B = p-t*p.derivative(1)/2
U = lam*((2-3*r)*p+q*p.derivative(0)/4)+q*p*lam.derivative(0)/2
L = (1-2*r)*G+q*G.derivative(0)
X = G*t*U+lam*L*w*B
K = G**2*p-X**2-4*h*w*(lam*B)**2
E = (1+u)*(K/(1-u))
assert (1-u)*E == (1+u)*K
W = u**6*(1-u)**2*(1+u)*lam

def power(f):
    terms = f.to_dict()
    m = lcm(*(int(a.denominator) for a in terms.values()))
    n, k = map(int, f.degrees())
    a = fmpz_mat(n+1,k+1)
    for (i,j), v in terms.items():
        a[int(i),int(j)] = int(v*m)
    return a, m

@cache
def conversion(n):
    z = lcm(*(comb(n,i) for i in range(n+1)))
    return fmpz_mat([[comb(i,j)*(z//comb(n,j)) for j in range(n+1)] for i in range(n+1)])

def bern(f):
    a, _ = power(f)
    return conversion(a.nrows()-1)*a*conversion(a.ncols()-1).transpose()

@cache
def halves(n):
    a = [[comb(i,j) << (n-i) for j in range(n+1)] for i in range(n+1)]
    return fmpz_mat(a), fmpz_mat([row[::-1] for row in a[::-1]])

def children(a):
    for l in halves(a.nrows()-1):
        b = l*a
        for m in halves(a.ncols()-1):
            yield b*m.transpose()

def positive(a):
    if min(a.entries()) > 0:
        return
    assert min(a[i,j] for i in (0,a.nrows()-1) for j in (0,a.ncols()-1)) > 0
    if a.ncols() == 1:
        for l in halves(a.nrows()-1):
            positive(l*a)
    else:
        for b in children(a):
            positive(b)

def separate(b, a):
    if min(b.entries()) > 0 or min(a.entries()) > 0 or max(a.entries()) < 0:
        return
    for b1, a1 in zip(children(b),children(a)):
        separate(b1,a1)

def crossings(a):
    c = a.entries()
    if min(c)>0 or max(c)<0:
        return 0
    if c[0]>0 and c[-1]<0 and all(x!=0 for x in c) and sum(x*y<0 for x,y in zip(c,c[1:]))==1:
        return 1
    assert c[0]*c[-1] != 0
    return sum(crossings(l*a) for l in halves(a.nrows()-1))

def geometry():
    for f in (G,p,E):
        positive(bern(f))
    separate(bern(B),bern(U))
    assert crossings(bern(U.subs({1:0}))) == 1

# Convert from the integer power basis to the basis T_i(2u-1) T_j(2w-1).
def shifted(n):
    return fmpz_mat([[(2 if i else 1)*comb(2*j,j+i)*4**(n-j)
                      for j in range(n+1)] for i in range(n+1)])

def coefficients(f):
    a,z = power(f)
    n,k = a.nrows()-1,a.ncols()-1
    return arb_mat(shifted(n)*a*shifted(k).transpose())/(z*4**(n+k))

@cache
def cosines(n):
    return [arb.cos_pi_fmpq(fmpq(i,2*n)) for i in range(4*n)]

def table(n,m):
    a = cosines(n)
    return arb_mat([[a[(2*i+1)*j % (4*n)] for j in range(m)] for i in range(n)])

def values(c,n,m):
    return table(n,c.nrows())*c*table(m,c.ncols()).transpose()

def taper(i,n):
    if i == 0:
        return arb(1)
    if 2*i <= n:
        return arb(2)
    t = arb(2*i-n)/n
    return 2*(1-t)**4*(1+4*t+10*t**2+20*t**3)

def auxiliary(ec,n,m):
    f = values(ec,2*n,2*m)
    for i in range(2*n):
        for j in range(2*m):
            assert f[i,j]>0
            f[i,j] = 1/f[i,j].root(4)
    a = table(2*n,n).transpose()*f*table(2*m,m)
    z = 10**14
    x, y = [taper(i,n) for i in range(n)], [taper(j,m) for j in range(m)]
    def integer(i,j):
        v = a[i,j]*x[i]*y[j]*z/(4*n*m)
        k = (v+arb(1)/2).floor().unique_fmpz()
        assert k is not None
        return k
    return arb_mat([[integer(i,j) for j in range(m)] for i in range(n)])/z

def weights(n,height):
    # ∫ T_j(2u-1) du or ∫ T_j(2s²-1) ds.
    moment = [arb(1)]
    for j in range(1,n):
        k = 2*j if height else j
        moment.append(arb(0) if k%2 else arb(2)/(1-k*k))
    a = cosines(n)
    return [sum(moment[j]*a[(2*i+1)*j % (4*n)] for j in range(0,n,1 if height else 2))/n
            for i in range(n)]

def volume():
    j = [arb.pi()/4,arb(1)/3]
    while len(j)<=4+G.degrees()[0]:
        k = len(j)
        j.append((k-1)*j[k-2]/(k+2))
    return 8*arb.pi()*sum(v*j[4+int(i)] for (i,_),v in G.terms())

def lower(n=144,m=88):
    ec = coefficients(E)
    pc = auxiliary(ec,n,m)
    nu = 2*(ec.nrows()-1)+6*(n-1)+int(W.degrees()[0])+1
    nw = 2*(ec.ncols()-1)+6*(m-1)+2
    f, pval = values(ec,nu,nw), values(pc,nu,nw)
    v = table(nu,int(W.degrees()[0])+1)*coefficients(W)
    b = weights(nu,False)
    c = [(1-cosines(nw)[2*j+1])*a/2 for j,a in enumerate(weights(nw,True))]
    total = arb(0)
    for i in range(nu):
        part = arb(0)
        for j,a in enumerate(c):
            pp = pval[i,j]**2
            x = f[i,j]*pp
            part += a*x*(3-x*pp)
        total += b[i]*v[i,0]*part
    return 8*arb.pi()*total

def proof():
    ctx.prec = 144
    geometry()
    V, H = volume(), lower()
    print("V",V)
    print("H >=",H)
    vmax, hmin = fmpq(2618868429967,10**12), fmpq(471316243586,10**12)
    assert 0<V<vmax and H>hmin
    assert 12*vmax**4 < fmpq(8568893,10**6)**4*hmin**3
    print("C_22a < 8.568893")

if __name__ == '__main__':
    proof()

