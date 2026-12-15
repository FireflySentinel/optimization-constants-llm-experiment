"""Definite integrals and Bernstein coefficients for the lower bound on Landau's constant. Requires python-flint 0.9.0."""
from functools import lru_cache
from math import comb, factorial
from flint import arb, acb, ctx

ctx.prec = 100
if not __debug__:
    raise RuntimeError("assertions must be enabled")


def a(x):
    return x if isinstance(x, arb) else arb(str(x))


r, R, M, D = map(a, (0.92, 1.0324, 1.033, 0.033))
K = r*r/120
pi = arb.pi()


def profile(b, u):
    d = (b*b + r*r - 2*r*b*u.cos()).sqrt()
    H = d*(1-d.log())
    return -H.log()-K*(1/H**2-1)


@lru_cache(None)
def moments(b0, j, left, right):
    """∫_{-left}^right of (Q_b, ∂_b Q_b), each multiplied by 1, cos(ju), sin(ju)."""
    b = a(b0)/10000
    width = ((b*b+r*r-1)/(2*b*r)).acos()
    def end(e):
        t = a(e)/10000
        if t < width:
            return t
        assert t > width
        return width
    def integrand(u, analytic, i, k):
        c = u.cos()
        d2 = b*b+r*r-2*r*b*c
        d = d2.sqrt(analytic=analytic)
        L = 1-d.log(analytic=analytic)
        H = d*L
        q = -(H.log(analytic=analytic)+K*(1/H**2-1))
        dq = -(1-1/L)*(1-2*K/H**2)*(b-r*c)/d2
        return (q, dq)[i] * (1, (j*u).cos(), (j*u).sin())[k]
    return tuple(tuple(acb.integral(lambda u,f: integrand(u,f,i,k), -end(left), end(right),
                                    abs_tol=a('1e-18')).real
                       for k in range(3)) for i in range(2))


class P:
    """Bivariate polynomial in the power basis. Each coefficient may be a real interval."""
    def __init__(self, v):
        self.c = v if isinstance(v, dict) else {(0,0): a(v)}

    def __neg__(self):
        return P({i: -x for i,x in self.c.items()})

    def __add__(self, y):
        c = self.c.copy()
        for i,x in pol(y).c.items():
            c[i] = c.get(i,0)+x
        return P(c)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-pol(y))

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        c = {}
        b = pol(y).c
        for (i,j),x in self.c.items():
            for (k,l),z in b.items():
                e = i+k, j+l
                c[e] = c.get(e,0)+x*z
        return P(c)

    __rmul__ = __mul__

    def __truediv__(self, y):
        return self*(1/a(y))

    def __pow__(self, n):
        if n == 0:
            return P(1)
        if n == 1:
            return self
        u = self**(n//2)
        return u*u if n%2 == 0 else self*u*u

    def bern(self):
        nx = max(i for i,j in self.c)
        ny = max(j for i,j in self.c)
        b = [[self.c.get((i,j),arb(0)) for j in range(ny+1)] for i in range(nx+1)]
        for n in (ny,nx):
            b = [[sum(col[i]*comb(k,i)/comb(n,i) for i in range(k+1))
                  for col in b] for k in range(n+1)]
        vals = [x for row in b for x in row]
        assert all(v.is_finite() for v in vals)
        return vals


def pol(v):
    return v if isinstance(v,P) else P(v)


X, Y = P({(1,0):arb(1)}), P({(0,1):arb(1)})


def trig(p):
    """sin and cos in the power basis. The remainder is an interval on the constant term."""
    p = pol(p)
    b = p.bern()
    center = (min(x.lower() for x in b)+max(x.upper() for x in b))/2
    radius = max(abs(x-center).upper() for x in b)
    err = arb(0,radius**9/factorial(9))
    s, c = P(err), P(err)
    t = P(1)
    for k in range(9):
        u = center+pi*k/2
        s += t*u.sin()
        c += t*u.cos()
        t = t*(p-center)/(k+1)
    return s,c


def positive(p, label):
    vals = pol(p).bern()
    assert all(v > 0 for v in vals), label
    print(label, min(v.lower() for v in vals).str(7))


def cone(h, theta):
    s = a(.244)-h*a(.56)
    u,v = trig(theta)
    z0 = R+s*u-(s*v)**2/(2*R)
    eta = v*a(.9)*(1+s*u/R)
    # If Δ=1.033-m and |d|≤.033-Δ, then ηΔ≥M-z0-(1-η)D.
    lower = (M-z0-(1-eta)*D)*(2-eta)
    return z0, eta, lower


def pair():
    def bound(h,t,j):
        _,_,delta = cone(h,t-h)
        if j == 1:
            sn = trig(h)[0]
            return (a(3.928)+sn*a(3.787))*delta+sn*a(1.1003)-a(.346)
        cs = trig(2*h)[1]
        return (a(3.928)+cs*a(3.414))*delta+cs*a(.9704)-a(1.1091)
    h = X*a(.19)
    positive(bound(h,0,2), 'ends, second-order weight')
    h = a(.19)+X*a(.13)
    positive(bound(h,(h-a(.19))/a(.55),1), 'ends, first-order weight')


def arc(j,phase,b0,b,left,endpoints,cut,C,fixed=False):
    """Lower bound. Angles are given as phases; fixed moduli and cuts are given multiplied by 10^4."""
    sn,cs = trig(phase)
    diff = b-a(b0)/10000
    def tangent(e):
        vals = moments(b0,j,left,e)
        v,w = [u[0]+cs*u[1]-sn*u[2] for u in vals]
        return v+w*diff
    low,high = endpoints
    result = tangent(low)
    if low != high:
        l,u = a(low)/10000, a(high)/10000
        result += (tangent(high)-result)*(cut-l)/(u-l)
        result -= (cut-l)*(u-cut)*(j*profile(arb(1),l)/2)
    return result - (D**2 if fixed else diff**2)*a(C)/2


def two(h,t,d,alpha,offset,pends,vends,zbase,zC=7.7,near=False):
    theta = t-h
    z0,eta,_ = cone(h,theta)
    b = z0+eta*d
    m = b-d if near else M
    p = arc(2,-2*h-a(alpha),10330,m+d,11000,pends,t/2+offset,7.7,True)
    q = arc(2,-2*h+a(alpha),10330,m-d,11000,(11000,11000),None,2.7,True)
    v = arc(2,-2*theta+a(alpha),zbase,b,11000,vends,t/2-offset,zC,near)
    return p+q+v-a(2.254)


def one(h,theta,d,pends,vends,zbase):
    t = theta+h
    z0,eta,_ = cone(h,theta)
    b = z0+eta*d
    p = arc(1,-h-pi/2,10330,M+d,11000,pends,t/2+a(.06),4.6,True)
    q = arc(1,-h-pi/2,10330,M-d,11000,(8200,8200),None,4.6,True)
    v = arc(1,-theta+pi/2,zbase,b,7500,vends,t/2-a(.06),3.1)
    return p+q+v-a(1.491)


def coefficients():
    # Upper bounds for the moduli of the coefficients of the inverse map and its powers
    for n, s, lim in ((3,.75,4), (4,.85,5), (5,.85,6)):
        s = a(s)
        assert -2*(1-s*s).log()/s**n < lim
    c = [0, a(1)/2, 0, a(1)/24, a(1)/16, a(.04), a(.042)]
    power = [1,0,0,0,0,0,0]
    E = [arb(0), arb(0), arb(0)]
    for k in range(1,5):
        power = [sum(c[i]*power[n-i] for i in range(n+1)) for n in range(7)]
        for n in range(k+2,7):
            for j in (1,2):
                # 60 times the diagonal excess
                w = 60-2*n*n+abs(30-n*(n+j))
                if n-j >= k+2:
                    w += abs(30-n*(n-j))
                E[j] += max(w,0)*r**(2*n)*power[n]**2/(60*k)
    x = r*r/4
    u = 1-x
    base = -u.log()-K*(1/u**2-1)
    S = x/u-(x*(1+x)/u**3+2*x/u**2)/30
    assert S > 0
    assert E[1] < a(.003745) and E[2] < a(.003209)
    assert 2*pi*(base+E[1]) < a(1.491)
    assert 2*pi*(base+r*r/8+r*r*S/12+E[2]) < a(2.254)
    top = 2/(1-r*r)
    assert top.log()-K*(top**2-1) > profile(arb(1),arb(0))


def elementary():
    assert R+(R-1)*(1/a(.26).cos()-1)/2 < M
    assert (a(1.038)-r)**2 > (M-r)**2+D**2
    assert a(1.1).cos() < r/2
    assert profile(arb(1),arb(0)) < a(1.185)
    assert moments(10000,1,11000,11000)[0][0] < a(.642)
    Hmin = (1-r)*(1-(1-r).log())
    assert 2*K/Hmin**2 < a(.18)
    assert (1-1/(1-a(.121).log()))*(1-2*K/Hmin**2) > a(.55)
    for u, lower in ((.08,-18.1),(.09,-9.45),(.10,-4.60),(.11,-1.75),(.121,0)):
        d = a(u)
        L = 1-d.log()
        H = d*L
        assert (1-2*K*(1+2*(L-1)**2)/H**2)/H**2 > a(lower)
    for u,v in ((.044,.09),(.063,.10),(.079,.11)):
        assert 1+r*r-2*r*a(u).cos() > a(v)**2
    for right,t in ((1300,a(.13)),(11000,pi/2-a(.35))):
        u,v,w = moments(10380,1,11000,right)[0]
        assert 2*(u+v*t.cos()+w*t.sin()) > a(1.491)
    for j, b, e in ((1,.55017,1.8937),(2,.48521,1.7074)):
        (m,n,_),(dm,dn,_) = moments(10330,j,11000,11000)
        assert m > a(.57398) and n > a(b)
        assert -dm > a(1.96408) and -dn > a(e)
    assert a(1.1003)*a(.32).sin() > a(.346)


def geometry():
    pair()
    # Near the ends. In both regions z≤1.066, and m≤z-d is used.
    h = X*a(.19)
    t = Y*(a(.115)+h*a(.72))
    z,eta,_ = cone(h,t-h)
    positive(M+D-z-eta*D, 'A1 modulus')
    for d in (-D,D):
        positive(two(h,t,d,0,0,(0,1260),(0,1260),10330,near=True), 'A1')
    h = a(.19)+X*a(.13)
    t0 = (h-a(.19))/a(.55)
    t = t0+Y*(a(.115)+h*a(.72)-t0)
    z,eta,_ = cone(h,t-h)
    positive(M+D-z-eta*D, 'A2 modulus')
    for d in (-D,D):
        positive(two(h,t,d,0,0,(0,1730),(0,1730),10330,near=True), 'A2')

    # Middle angles, second-order weight
    h = X*a(.32)
    t0 = a(.115)+h*a(.72)
    t = t0+Y*(a(.35)-t0)
    for d in (-D,D):
        positive(two(h,t,d,0,0,(575,1750),(575,1750),10470), 'B1')
    t = a(.35)+Y*(a(.20)+h)
    for d in (-D,D):
        positive(two(h,t,d,.12,a(.04),(2150,4750),(1350,3950),10830), 'B2')
    h = X*a(.16)
    t = a(.55)+h+Y*a(.30)
    z,eta,_ = cone(h,t-h)
    positive(z-eta*D-a(1.041), 'B3 modulus')
    for d in (-D,D):
        positive(two(h,t,d,.22,a(.06),(3350,5650),(2150,4450),11950,5), 'B3')
    h = a(.16)+X*a(.16)
    t = a(.55)+h+Y*a(.30)
    for d in (-D,D):
        positive(two(h,t,d,.25,a(.06),(4150,6450),(2950,5250),11000), 'B4')

    # Near the bisector, first-order weight. The angle interval of the polynomials slightly exceeds π/2.
    h = X*a(.32)
    theta = a(.85)+Y*a(.721)
    z,eta,_ = cone(h,theta)
    positive(z-eta*D-a(1.041), 'C modulus')
    theta = a(.85)+Y*a(.25)
    h = X*a(.16)
    for d in (-D,D):
        positive(one(h,theta,d,(4850,6900),(3650,5700),12130), 'C1')
    h = a(.16)+X*a(.16)
    for d in (-D,D):
        positive(one(h,theta,d,(5650,7700),(4450,6500),11250), 'C2')
    theta = a(1.10)+Y*a(.471)
    h = X*a(.32)
    for d in (-D,D):
        positive(one(h,theta,d,(6100,10060),(4900,8860),11800), 'C3')


if __name__ == '__main__':
    coefficients()
    elementary()
    geometry()
    print('all strict inequalities hold')

