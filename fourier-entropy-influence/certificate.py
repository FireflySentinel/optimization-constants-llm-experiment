"""Integer interval certificate for C_mon > 6.52185116767. Python 3.10+."""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import prod
from typing import NamedTuple

BITS = 224
M = 1 << BITS
TERMS = 80
assert 9*M < 4*(2*TERMS+1)*3**(2*TERMS+1)


def ceil(a, b):
    return -((-a)//b)


class I(NamedTuple):
    lo: int
    hi: int

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        if isinstance(other, int):
            other = exact(other)
        if not isinstance(other, I):
            return NotImplemented
        return I(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.lo*other, self.hi*other
            return I(min(a,b), max(a,b))
        if not isinstance(other, I):
            return NotImplemented
        a, b = self
        c, d = other
        t = (a*c, a*d, b*c, b*d)
        return I(min(t)//M, ceil(max(t), M))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            assert other > 0
            return I(self.lo//other, ceil(self.hi, other))
        assert other.lo > 0
        return self * I(M*M//other.hi, ceil(M*M, other.lo))

    def __rtruediv__(self, other):
        return exact(other) / self

    def __abs__(self):
        return I(max(0, self.lo, -self.hi), max(-self.lo, self.hi))

    def __pow__(self, k):
        assert k >= 1
        if k == 1:
            return self
        if k % 2:
            return self * self**(k-1)
        a, b = abs(self**(k//2))
        return I(a*a//M, ceil(b*b,M))

    def __str__(self):
        def decimal(n):
            return ('-' if n<0 else '')+str(abs(n)//10**15)+'.'+str(abs(n)%10**15).zfill(15)
        return '['+decimal(self.lo*10**15//M)+', '+decimal(ceil(self.hi*10**15,M))+']'


def exact(n):
    return I(n*M,n*M)


def rat(s):
    f = Fraction(s)
    return exact(f.numerator)/f.denominator


Z = exact(0)
q = exact(1)/256
C = rat('6.52185116767')
bottom, middle, top = map(rat, ('.000402','.00044','.000455'))
B = I(bottom.lo,top.hi)
B0 = I(0,top.hi)


def ln_unit(a,b):
    assert 0 < b <= a <= 2*b
    u, v = a-b, a+b
    x = M*u//v
    w = 0
    for j in range(TERMS):
        w += 2*x//(2*j+1)
        x = x*(u*u)//(v*v)
    return I(w,w+4*TERMS+1)


ln2 = ln_unit(2,1)
iv = 1/ln2


@cache
def log_at(n):
    assert n > 0
    t = n.bit_length()-1
    return ln_unit(n,1<<t)/ln2 + (t-BITS)


def lg(x):
    return I(log_at(x.lo).lo,log_at(x.hi).hi)


def h(x):
    if x == Z:
        return Z
    return -2*x**2*lg(abs(x))


class J(NamedTuple):
    # c + a*b + e(b)*b^2, with e(b) enclosed by e on B.
    c: I
    a: I = Z
    e: I = Z

    def value(self, b=B):
        return self.c + b*(self.a + b*self.e)

    def __add__(x,y):
        if isinstance(y,J):
            return J(x.c+y.c,x.a+y.a,x.e+y.e)
        return J(x.c+y,x.a,x.e)

    __radd__ = __add__

    def __neg__(x):
        return J(-x.c,-x.a,-x.e)

    def __sub__(x,y):
        return x+(-y)

    def __rsub__(x,y):
        return -x+y

    def __mul__(x,y):
        if not isinstance(y,J):
            return J(x.c*y,x.a*y,x.e*y)
        return J(x.c*y.c,x.c*y.a+y.c*x.a,
                 x.c*y.e+y.c*x.e+(x.a+B*x.e)*(y.a+B*y.e))

    __rmul__ = __mul__

    def __pow__(x,k):
        assert k == 2
        return J(x.c**2,2*x.c*x.a,2*x.c*x.e+(x.a+B*x.e)**2)


zero, one, var = J(Z), J(exact(1)), J(Z,exact(1))


@cache
def logj(x):
    v = x.value(B0)
    assert v.lo > 0
    return J(lg(x.c),x.a*iv/x.c,iv*(x.e/x.c-(x.a+B*x.e)**2/(2*v**2)))


@cache
def hj(x):
    t = x.a + B*x.e
    if x.c == Z:
        if abs(t).lo > 0:
            ent = h(t)
        else:
            z = abs(t).hi
            assert z <= M//2
            ent = I(0,h(I(z,z)).hi)
        return J(Z,Z,ent-2*t**2*lg(B))
    hp = -2*x.c*(2*lg(abs(x.c))+iv)
    return J(h(x.c),hp*x.a,hp*x.e+(-2*lg(abs(x.value(B0)))-3*iv)*t**2)


def geometry():
    rows = [7<<(3*i) for i in range(3)]
    cols = [73<<j for j in range(3)]
    lines = [sum(1<<(3*i+(s*i+j)%3) for i in range(3))
             for s in (-1,1) for j in range(3)]
    w = [int(any(x&p==p for p in rows+cols))-int(any(x&p==0 for p in lines))
         for x in range(512)]
    assert Counter(w) == {-1:247,0:18,1:247}
    low = [511^(rows[i//3]|cols[i%3]) for i in range(9)]
    high = [x|(1<<i) for i,x in enumerate(low)]
    assert set(low+high) == {x for x in range(512) if w[x]==0}
    assert all((x^y).bit_count()!=1 for i,x in enumerate(low)
               for j,y in enumerate(high) if i!=j)
    signs = [[1 if x&(1<<j) else -1 for j in range(9)] for x in low]
    for i in range(9):
        k = 1<<i
        for s in range(512):
            if not s&k:
                a,b = w[s],w[s+k]
                w[s],w[s+k] = a+b,b-a
    assert all(x%2==0 for x in w) and all(w[1<<j]==114 for j in range(9))
    return [x//2 for x in w],signs


L, signs = geometry()
axes = (1,2,3,6)
corners = (4,5,7,8)


def shapes(cells):
    def char(i,s):
        return prod(signs[i][j] for j in range(9) if j!=i and s&(1<<j))
    E = [sum(char(i,s) for i in cells if not s&(1<<i)) for s in range(512)]
    D = [sum(char(i,s) for i in cells if s&(1<<i)) for s in range(512)]
    return E,D


E,D = shapes(range(9))
Ec,Dc = shapes(corners)


class Base(NamedTuple):
    m: I                 # marked influence in R_j
    p: I                 # marked influence in W_j
    fr: I                # H - C*(I-1) in R_j
    fw: I                # H - C*(I-1) in W_j
    core: tuple


def base(j):
    m = fr = Z
    for _ in range(j+1):
        k = [q*(l+m*d) for l,d in zip(L,D)]
        p = q*(57+m)
        fw = sum(map(h,k),Z)+144*q-C*266*q+9*q*(fr-h(m)-16*m**2)
        data = Base(m,p,fr,fw,tuple(map(J,k)))
        m,fr = p**4,(1+p+p**2+p**3)*fw
    assert rat('.0024').hi < data.m.lo and data.m.hi < rat('.0025').lo
    return data


A, F = base(16), base(17)
assert (A.p**4) == F.m
assert (rat('.0025')*(3*iv+2*lg(exact(21)))*30).hi < M


@cache
def edge(x,i):
    z = [x[j]*signs[i][j] for j in range(9) if j!=i]
    Q = prod((1+t for t in z),start=J(q))
    e = 16-sum((logj(1+t)+((1+t)*logj(1+t)+(1-t)*logj(1-t))*rat('1/2')
                for t in z),zero)
    return Q,e


def core(k,x):
    f = list(k)
    v = [1-t**2 for t in x]
    w = [one]*512
    for i,t in enumerate(x):
        if t == zero:
            continue
        mask = 1<<i
        for s in range(512):
            if not s&mask:
                f[s] += f[s+mask]*t
                w[s+mask] = w[s]*v[i]
    u = f[0]
    piv = [f[1<<i] for i in range(9)]
    mass = 1-u**2
    psi = mass*(logj(mass)+C)-sum((a*t for a,t in zip(piv,v)),zero)*C
    for (c,t),n in Counter(zip(f[1:],w[1:])).items():
        psi += t*(hj(c)-c**2*logj(t))*n
    return u,piv,psi


def plain(b,x,e):
    assert abs(x.value()).hi < rat('.001').lo
    return J(b.fr-C*(1-b.m)-h(b.m))-x**2*rat('1/30')+e*(1-b.m**2)


def simple(b,x):
    u,piv,psi = core(b.core,x)
    for i,t in enumerate(x):
        Q,e = edge(x,i)
        psi += Q*plain(b,t,e)
    return u,piv,psi


def private(z,a,psi,x,e):
    v = 1-x**2
    g = 1-z**2
    return psi-g*logj(g)-v*(hj(a)-a**2*logj(v))-(g-v*a)*C+(g-v*a**2)*e


class State(NamedTuple):
    u: J
    deriv: I
    psi: J


@cache
def corner_gate():
    z,piv,psi = simple(A,(zero,)+(var,)*8)
    dz = sum(piv[1:],zero)
    psi += piv[0]*(A.fw*(1+A.p+A.p**2))
    mark = piv[0]*A.p**3
    # At b=0 this mark is exactly F.m by definition.
    assert piv[0].c == A.p
    shift = J(Z,mark.a,mark.e)
    k = tuple(f+(z*c+shift*d)*q for f,c,d in zip(F.core,Ec,Dc))
    return z,mark,psi,dz,k


def arm(x,extra):
    z,a,h0,dz,k = corner_gate()
    vec = (x,)+tuple(var if i in axes else zero for i in range(1,9))
    u,piv,psi = core(k,vec)
    du = sum((piv[i] for i in axes),zero)
    for i,t in enumerate(vec):
        Q,e = edge(vec,i)
        if i in corners:
            psi += Q*private(z,a,h0,zero,e)
            du += Q*dz
        else:
            psi += Q*plain(F,t,e)
    mark = piv[0]
    for j in range(3):
        y = extra if j==0 else None
        vec = (u,)+tuple(y.u if y and i in axes else zero for i in range(1,9))
        u,piv,h1 = simple(F,vec)
        psi = h1+piv[0]*psi
        mark = piv[0]*mark
        du = piv[0]*du
        if y:
            t = sum((piv[i] for i in axes),zero)
            du += t*y.deriv
            psi += t*y.psi
    return u,mark,psi,du


def joint(prev,extra=None):
    x = prev.u
    z,a,h0,dz = arm(x,extra)
    t = z-x*a
    k = tuple((t*e+a*d+l)*q for e,d,l in zip(E,D,L))
    u,piv,psi = core(k,(x,)*9)
    total = sum(piv,zero)
    Q,e = edge((x,)*9,0)
    psi += Q*private(z,a,h0,x,e)*9+total*prev.psi
    return State(u,total.value()*prev.deriv+9*Q.value()*dz.value(),psi)


def expand(prev,n):
    v = (prev.u,)*n+(zero,)*(9-n)
    u,piv,psi = simple(A,v)
    t = sum(piv[:n],zero)
    return State(u,t.value()*prev.deriv,psi+t*prev.psi)


def bound(name,st,l,h):
    u,w,g = st
    assert u.c==Z
    a = u.a+B*u.e
    print(name, 'M/b', a, 'derivative', w)
    print('Psi coefficients',g.c,g.a,g.e)
    assert (l*a).lo >= bottom.hi and (h*a).hi <= top.lo
    assert w.hi <= a.lo and (w/a).lo >= rat('.9999').hi
    k = g.e+4*a*(a-1)
    assert k.hi < 0
    for b in (l,h):
        lower = g.c+b*(g.a+b*k)
        print('endpoint',b,lower)
        assert lower.lo > rat('.000000001').hi


def check():
    raw = State(zero,Z,zero)
    y = raw
    for _ in range(8):
        y = joint(y)
    s = raw
    for _ in range(7):
        s = joint(s,y)
    def last(n):
        f = expand(s,n)
        for _ in range(3):
            f = expand(f,9)
        return f
    bound('low',last(9),bottom,middle)
    bound('high',last(8),middle,top)
    v = (zero,)+tuple(var if i in axes else -var for i in range(1,9))
    _,_,final = simple(A,v)
    print('balanced closing gate',final.value())
    assert final.value().lo > 0
    print('C_mon > 6.52185116767')


if __name__ == '__main__':
    check()
