"""Fixed enclosures for PROOF.md. Run python3 bounds.py with python-flint 0.9.0."""
from functools import lru_cache
from flint import arb as R, acb as Z, arb_poly, acb_poly, ctx

ctx.prec = 160
ctx.threads = 1
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

pi = R.pi()
I = Z(0, 1)
s3 = R(3).sqrt()
sigma = 1 / (1+s3).sqrt()
C = 3 + 2*s3
b = (1+s3)/2
ell = 2*b.acosh()
kappa = 2*pi/ell
alpha = ((1+b)/(1+C)).sqrt().acos()
de = (2*sigma/(1-sigma**2)*(pi/12).sin()).asinh()
gamma = (sigma.atanh()-de).tanh().asin()
rm = (C.acosh()/4).tanh()
mu = 2*rm/(1+rm**2)
A = (R(1)/3).gamma()*(R(11)/12).gamma()*sigma/(R(1)/4).gamma()

t = R(3)/400
d = (1+2*(1-9*t*t/4).sqrt())/3
aa = (1-d)/(d*t*t)
bb = (1-d*d-t*t)/(d*t*t)
norm_L = R('1.008')
assert aa < R('0.7501') and R(1)/2 < bb < R('0.501')
assert 1 + t/d + aa*t*t < norm_L

def show(name, *values):
    print(name, *(v.str(15) for v in values))

def reflection(w):
    return -I/sigma + (sigma**(-2)-1)/(w.conjugate()-I/sigma)

poles = [reflection((ell/2+I*gamma).exp())*(ell/2).exp(),
         reflection((ell-I*gamma).exp())*(ell/2).exp()]
us = [abs(w).log() for w in poles]
vs = [-w.arg() for w in poles]
show("A, t, d, alpha_t, beta_t", A, t, d, aa, bb)
show("sigma, sin(alpha), r_m, mu", sigma, alpha.sin(), rm, mu)
show("ell, kappa", ell, kappa)

# Signed integrals of log|z| d arg z on geodesic sides.
def side(a, b, p):
    def phi(w):
        return (w-a)/(w+a.conjugate())
    u = phi(b)
    w = phi(p)*u.conjugate()/abs(u)
    q = (w-rm)/(1-rm*w)
    delta = rm/8
    val = R(0)
    for j in range(8):
        x = (2*j-7)*delta
        a1 = delta/(x-q)
        a2 = -delta*q.conjugate()/(1-x*q.conjugate())
        assert abs(a1) < R(1)/2 and abs(a2) < R(1)/2
        c = abs((x-q)/(1-x*q.conjugate())).log()
        assert abs(c) < 2
        real, deriv = [c], []
        x1, x2 = a1, a2
        for n in range(1, 65):
            real.append((x1-x2).real/n)
            deriv.append((x1-x2).imag)
            x1 *= -a1
            x2 *= -a2
        poly = (arb_poly(real)*arb_poly(deriv)).coeffs()
        val += sum(2*poly[i]/(i+1) for i in range(0, len(poly), 2))
    return val/(2*pi)

def bot(n):
    return (ell*n-I*alpha).exp()

def top(n):
    return (ell*(2*n+1)/2+I*alpha).exp()

def strip_area(p):
    return sum(side(bot(n),bot(n+1),p)+side(top(n),top(n-1),p)
               for n in range(-5,6))

assert 11*ell/2-us[1] > R('7.8')
assert R(0) < us[0] < us[1]
assert alpha < vs[0] < vs[1] < pi/2
assert C.acosh() < R('2.56')
L0 = R('7.8')
assert 2*vs[0].cos()/(1-2*(-L0).exp()) < R('0.64')
assert 2*vs[0].cos()/alpha.cos()/(1-(-2*L0).exp()) < R('1.1')
tail = 4*R('0.65')*R('1.1')*R('2.56')/(2*pi)*(-2*L0).exp()/(1-(-2*ell).exp())
assert tail < R('2.1e-7')
rhombus = [bot(0),bot(1),top(1),top(0)]
WD = sum(side(rhombus[j-1],rhombus[j],poles[1]) for j in range(4))
W1, W2 = [strip_area(p) for p in poles]
W = 6*(W1+W2-WD + 2*tail + R('1e-12'))
show("W1, W2, WD (polynomials)", W1, W2, WD)
show("strip tail, W upper", tail, W)

# Local expansion of the developing map at a vertex.
radius = R('0.56375')
assert radius < rm
q = sigma**12
ee = R(1).exp()
high = ee*(6*q/(1-q)**2+3*q/(2*(1-q)))
assert high < R('0.05') and 2/(3*s3-2*high) < R('0.393')
q = rm**12
T0 = R('0.393')*ee*q**2*(6*(2-q)/(1-q)**2+R('1.5')/(1-q))
T1 = R('0.393')*ee*q**2*(6*(4-3*q+q**2)/(1-q)**3+R('1.5')*(2-q)/(1-q)**2)
a1 = -(1-3*rm**2)/(13-15*rm**2)
err1 = -a1*T0 + 12*(1-rm**2)*T1/(13-15*rm**2)
assert T0 < R('0.000016') and err1 < R('0.000031')
assert abs(a1)+T0+err1 < R('0.0057')
assert 2*(T0+err1)+2*R('0.0057')**2/(1-R('0.0057')) < R('0.000161')
show("a1, T0, T1, err1", a1, T0, T1, err1)

# Endpoint angles in units of pi/12. The third column is measured
# in the parent chart, hence the shift in vertex() below.
def bilateral(data):
    return data + [(-hi,-lo,-k,-eps) for lo,hi,k,eps in data]

p_data = bilateral([(3,5,3,-1), (5,9,1,1), (9,11,-1,-1)])
q_data = bilateral([(1,7,1,1)])
vertices = [
    ('P', sigma, 0, p_data),
    ('Q', alpha.sin(), 0, q_data),
    ('E5', sigma, 5, [(-6,-2,-1,-1), (-2,0,1,1), (0,4,3,-1)]),
    ('E7', sigma, 7, [(-4,-2,3,-1), (-2,2,1,1), (2,4,-1,-1)]),
    ('E9', sigma, 9, [(-4,0,-1,-1), (0,2,1,1), (2,6,3,-1)]),
    ('E11', sigma, 11, [(0,6,-1,-1)]),
    ('Q5', alpha.sin(), 5, [(-4,2,1,1)]),
    ('Q7', alpha.sin(), 7, [(0,6,1,1)]),
]

roots = [(I*pi*j/12).exp() for j in range(24)]

def mean_arc(n, lo, hi):
    if n == 0:
        return Z(R(hi-lo)/24)
    return (roots[(hi*n)%24]-roots[(lo*n)%24])/(2*pi*I*n)

def moment(poly, u):
    return sum(z/(u+n) for n,z in enumerate(poly))

def mode_energy(m, plus, minus):
    if m == 0:
        g = arb_poly([z.real for z in plus])
        return moment((g*g).coeffs(), 2)
    # Remove x^(m-1) first. L multiplies x^(m-1) log x.
    L = 2*m*plus[m-1] if m <= len(plus) else Z(0)
    H = [a*(n+m+1)/(n-m+1)+b.conjugate() if n != m-1 else Z(0)
         for n,(a,b) in enumerate(zip(plus,minus))]
    sq = (arb_poly([z.real for z in H])**2+arb_poly([z.imag for z in H])**2).coeffs()
    i1 = moment(H, m+1) - L/(2*m)**2
    i2 = (moment(sq, 2)
          - 2*(L.conjugate()*sum(z/(n+m+1)**2 for n,z in enumerate(H))).real
          + 2*abs(L)**2/(2*m)**3)
    return (i2-2*m*abs(i1)**2)/2

def vertex(name, parent, j, data):
    p = Z(parent)
    if j:
        z = parent*roots[(-j)%24]
        p = (mu-z)/(1-mu*z)
    e1 = a1*(radius/rm)**12*(1 if j else -1)
    nmax = 240 if name == 'P' else 64
    assert ((radius/abs(p))**(nmax+1)/(abs(p)-radius)
            +radius**(nmax+1)/(1-radius)) < R('1e-6')
    G = [(p**(-n-1)-p.conjugate()**(n+1))*radius**n for n in range(nmax+1)]

    @lru_cache(None)
    def coefficients(n):
        char = H = D = Z(0)
        for lo,hi,k,eps in data:
            arc = mean_arc(n,lo,hi)
            h = roots[(4*(k-j))%24]*arc
            char += arc
            H += h
            D += eps*h
        return char, H, I*D/d-t*bb*H/2

    # Integral of |G|^2 and the directional term on the marked angles.
    g2 = (acb_poly(G)**2).coeffs()
    i0 = sum((a*b.conjugate()*coefficients(n-k)[0]).real/(n+k+2)
             for n,a in enumerate(G) for k,b in enumerate(G))
    i1 = sum((c*(coefficients(n-2)[1]/(n+2)
                 +e1*(coefficients(n-14)[1]-coefficients(n+10)[1])/(n+14))).real
             for n,c in enumerate(g2))
    X0 = radius**2*(i0+i1)/2

    def polar(m):
        F = [Z(0)]*(nmax+13)
        for n,g in enumerate(G):
            u = n-3-m
            F[n] += (g*coefficients(u)[2]
                     +t*(aa-bb/2)*g.conjugate()*coefficients(-n-1-m)[0])
            F[n+12] += e1*g*(coefficients(u-12)[2]-coefficients(u+12)[2])
        return F

    E0 = radius**2*sum(mode_energy(m,polar(m),polar(-m)) for m in range(97))
    mult = 6 if j else 3
    show(name+" (with multiplicity), X0, E0", mult*X0, mult*E0)
    return mult*X0, mult*E0

X0, E0 = map(sum, zip(*(vertex(*v) for v in vertices)))
show("X0, E0", X0, E0)

# Two linear conditions for d_1, d_2 and the reciprocal of the series.
p0 = R('0.00434')
assert 1/(2*(de/2).tanh()*R('1.44').cos()) < 17
assert (-kappa*R('1.44')).exp() < p0
m0 = ((alpha.sin()/(ell/4).sinh()).atan()-pi/3).tan()
a = kappa*gamma
fc = 1/(s3*A*2*gamma.cos())
r0 = p0*a.exp()
assert 17*p0**3/(1-p0) < R('1.41e-6')
assert 17*r0**3/(1-r0) < R('1.79e-5')
rhs1 = -m0/(2*ell) + R('0 +/- 0.00000141')
rhs2 = (fc-1/ell)/2 + R('0 +/- 0.0000179')
d2 = (rhs2+rhs1*a.sinh())/((2*a).cosh()-m0*a.sinh())
d1 = rhs1+m0*d2
show("d1, d2", d1, d2)
Y = arb_poly([d2,-d1,R(0),d1,d2])*ell
Ynorm = 2*ell*(abs(d1)+abs(d2))
Znorm = 34*ell*p0**3/(1-p0)
assert Ynorm+Znorm < R('0.047')
errorN = ell*(Znorm/(1-Ynorm-Znorm)**2+Ynorm**6/(1-Ynorm))
show("reciprocal error",errorN)
assert errorN < R('8.6e-6')
def fourier(n):
    return ell*sum(((-Y)**k)[n+2*k] for k in range(6)) + R('0 +/- 0.0000086')
def kernel(n,v):
    x = n*kappa
    return ((x-v.tan())*(-x*v).exp()+(x+v.tan())*(-x*(pi-v)).exp())/(1-(-2*pi*x).exp())

c1,c2 = fourier(1),fourier(2)
show("c1, c2",c1,c2)
qlow = R(0)
for u,v in zip(us,vs):
    r = (-kappa*v).exp()
    tailL = R("2.01")*kappa*r**3*(3-2*r)/(1-r)**2
    assert 3*kappa > v.tan() and (1+(-3*kappa*pi).exp())*2/(1-(-6*kappa*pi).exp()) < R('2.01')
    q12 = s3/2*sum(c*((-1)**n-(-pi*n*kappa).exp())*kernel(n,v)*(kappa*n*u).sin()
                   for n,c in [(1,c1),(2,c2)])
    show("u, v, q12, tail L", u, v, q12, tailL)
    qlow += q12-s3/2*R('0.004')*tailL
show("q lower",qlow)

assert ell*Znorm+ell*R('0.047')**2/(1-R('0.047')) < R('0.004')
assert R('0.03814') < c1 < R('0.03818')
assert R('0.00095') < c2 < R('0.00102')
assert qlow > R('0.00045706')
assert W < R('0.500746')
eg = R('1e-6')*radius*R(21).sqrt()
es = R('0.000161')
err_x = (W.sqrt()*2+eg)*eg + es*(W.sqrt()+eg)**2/2
err_b = (1/d+t*bb/2)*(es*(W.sqrt()+eg)+eg) + t*(aa-bb/2)*eg
assert err_x < R('0.00006') and err_b < R('0.00014')
show("errors X, b",err_x,err_b)
Xlower = X0-R('0.00006')
Eterm = (E0-2*R('0.00014')*E0.sqrt())/norm_L
coef = R('0.7501')*W-Xlower/2-Eterm
logk = -6*t*R('0.00045706')/d+t*t*coef
show("X lower, E term, coefficient", Xlower,Eterm,coef)
show("log k upper, B upper",logk,A*logk.exp())
assert X0 > R('0.21767')
assert R('0.086738') < E0 < R('0.086739')
assert A < R('0.471861654')
coarse = R('0.7501')*R('0.500746')-R('0.21761')/2-(
    R('0.086738')-2*R('0.00014')*R('0.295'))/norm_L
assert coarse < R('0.180837')
assert -6*t*R('0.00045706')+t*t*R('0.180837') < -R('0.000010395')
assert R('0.471861654')/(1+R('0.000010395')) < R('0.47185675')
print("B < 0.47185675")
