"""Rational certificate for the torus construction with a one-row memory."""
from fractions import Fraction as Q
from math import isqrt, lcm

n = 24576
j0, j1 = 9068, 10342
pieces, step = 18, 12
q = pieces * step
a = Q(n, 4*j0)
B = Q(n, 2*j1)
g = B - 2*a
T = q * B / n
L, R = -Q(1, 2), Q(5, 6)
lo, hi = -Q(1, 3), Q(2, 3)
lam = Q(58051804, 10**8)
aux = Q(580518065, 10**9)
unit = step * 10**15
first = n//2 + j1
last = 4*n//3
knots = [i*T/pieces for i in range(pieces+1)]
kappa = Q(9,2000)
r = Q(j0,n)


def need(ok):
    if not ok:
        raise ArithmeticError("comparison failed")


def geometry():
    need(Q(2,3) < a < Q(7,10))
    need(-Q(17,100) < g < -Q(4,25))
    need(0 < T < Q(11,1000))
    need(Q(23,20) < B*(1-3*T) < B < Q(6,5))
    need(Q(9,25) < r == 1/(2*(B-g)) < Q(37,100))
    need(Q(3,16)/(B-g) < Q(9,64))
    need(0 < j0 < j1 and first+q < last)
    need(Q(5,8*n*n)+Q(1,5000*4*n) <= Q(3,20)*(aux-lam))
    need(-Q(4,5)/18+Q(17,100)*Q(2,5)**3 < -Q(1,32))
    need(Q(3,4)*9*B**2*(Q(1,32)-Q(1,200))/lam > 6*lam*B/16)


def edges(x, b):
    z = b*x
    A = max(g*x, z-Q(1,2)) + lo
    U = A + 1 + min(0, (b-g)*x)
    D = -2*A
    E = D - 2*min(Q(1,2), max(0, (b-g)*x))
    need(L < A < U < R and L < E <= D < R)
    return A, U, D, E


def coeffs(x, b):
    A, U, D, E = edges(x, b)
    points = min(r,U), A, r, min(r,E)
    charge = (r-A)/4 + max(Q(0),r-E)/2 + Q(9,64)
    return points, charge


def coords():
    den = lcm(3, B.denominator, g.denominator)

    def locate(x, d):
        t = n*(x-L)*d
        need(t.denominator == 1)
        return divmod(t.numerator, d)

    rows = []
    c0 = 1 / (8*n*den**2*aux)
    for i in range(first+1):
        x = L+Q(i,n)
        base = tuple(locate(v,den) for v in edges(x,B))
        points, charge = coeffs(x,B)
        inner = tuple(locate(g*v+lo,den**2) for v in points)
        c1 = kappa*x/(8*lam*g*n*den**4*aux)
        t,u,v,y = points
        c2 = unit*kappa**2/aux*(x*(t*t-u*u-v*v+y*y)/(24*lam)
                                 - charge*x*x - abs(x)/100)
        d = lcm(c0.denominator, c1.denominator, c2.denominator)
        rows.append((base, inner, int(c0*d), int(c1*d), int(c2*d), d))
    return den, rows


def primitives(w):
    sums = [0]
    sums2 = [0]
    sums3 = [0]
    for u, v in zip(w, w[1:]):
        sums3.append(sums3[-1]+4*sums2[-1]+6*sums[-1]+3*u+v)
        sums2.append(sums2[-1]+3*sums[-1]+2*u+v)
        sums.append(sums[-1]+u+v)

    def at(x):
        i, t = divmod(n*(x-L), 1)
        need(0 <= i < last)
        delta = w[i+1]-w[i]
        p = sums[i]+2*w[i]*t+delta*t**2
        h = sums2[i]+3*sums[i]*t+3*w[i]*t**2+delta*t**3
        j = sums3[i]+4*sums2[i]*t+6*sums[i]*t**2+4*w[i]*t**3+delta*t**4
        return p/(2*n*unit), h/(6*n**2*unit), j/(24*n**3*unit)

    return sums, at


def mark_values(w, at, rate):
    """Exact integral for each mark, split at the moving affine endpoints."""
    def average(x, y):
        px, hx, _ = at(x)
        if x == y:
            return px
        return (at(y)[1]-hx)/(y-x)

    def correction(x,y,b):
        ps, kx = coeffs(x,b)
        qs, ky = coeffs(y,b)
        d2,d3,d4 = ((y**j-x**j)/j for j in (2,3,4))
        def line(p,q):
            m = (q-p)/(y-x)
            return m, p-m*x
        def moment(p,q):
            m, c = line(p,q)
            v = g*p+lo
            if m:
                _,hx,jx = at(v)
                _,hy,jy = at(g*q+lo)
                s = g*m
                mass = (y*hy-x*hx)/s-(jy-jx)/s**2
            else:
                mass = d2*at(v)[0]
            poly = m*m*d4+2*m*c*d3+c*c*d2
            return (mass/g+kappa*poly/6)/(2*lam)
        t,u,v,z = map(moment,ps,qs)
        m, c = line(kx,ky)
        return kappa*(t-u-v+z)/2-kappa**2*(m*d4+c*d3+abs(d2)/100)

    area = (sum(w[first+i]+w[first+i+1] for i in range(q))
            * B / (2*n*unit))

    def value(t):
        b = B*(1-3*t)
        cut = (hi-r)/b
        xs = (lo,-cut,Q(0),cut/2,1/(2*(b-g)),1/(2*b))
        mass = hi + (area-Q(1,2)-T)/b
        for x, y in zip(xs, xs[1:]):
            need(x < y)
            A, U, D, E = map(average, edges(x,b), edges(y,b))
            mass += ((y-x)*(2*(U-A)+D-E)/4+correction(x,y,b))/rate
        return 3*mass/4

    return [value(t) for t in knots]


def witness():
    den, rows = coords()

    def extend(w, h):
        for u, v in zip(h,h[1:]):
            need((v-u) % step == 0)
            w.extend(u + i*((v-u)//step) for i in range(1,step+1))
        w.extend([unit]*(last+1-len(w)))
        return w

    w = extend([0]*(first+1), [0]*pieces+[unit])
    for turn in range(57):
        sums, at = primitives(w)

        def primitive(i, t, d):
            return d*d*sums[i]+2*d*t*w[i]+t*t*(w[i+1]-w[i])

        ordinary = []
        for base, inner, c0, c1, c2, d in rows:
            A, U, D, E = (primitive(i,t,den) for i,t in base)
            p, q1, s, v = (primitive(i,t,den**2) for i,t in inner)
            ordinary.append((c0*(2*(U-A)+D-E)+c1*(p-q1-s+v)+c2)//d)
        if turn == 56:
            need(all(v>=u for v,u in zip(ordinary,w)))
            return w
        ordinary[-1] -= ordinary[-1] % step
        vals = mark_values(w, at, aux)
        h = [ordinary[-1]]+[step*(v*unit//(aux*step)) for v in vals[1:-1]]+[unit]
        w = extend(ordinary, h)


def band(w, left, right, low, high):
    i = (n*(Q(left,1000)-L))//1
    j = -((-n*(Q(right,1000)-L))//1)
    need(min(w[i:j+1])*100 >= low*unit)
    need(max(w[i:j+1])*100 <= high*unit)


def logarithm(x):
    z = (x-1)/(x+1)
    need(0 < z < 1)
    lower = sum(2*z**(2*i+1)/(2*i+1) for i in range(24))
    return lower, lower + 2*z**49/(49*(1-z**2))


if __name__ == "__main__":
    geometry()
    w = witness()
    need(len(w) == last+1)
    need(min(w)*20 >= 3*unit and max(w) <= unit)
    need(n*max(abs(v-u) for u,v in zip(w,w[1:])) <= Q(11,10)*unit)
    need(5*min(w[n//2+n//4:]) >= 4*unit)
    band(w,-402,-243,15,42)
    band(w,-296,-264,34,39)
    band(w,-402,-386,15,27)
    h = w[first:first+q+1:step]
    need(16*pieces*max(v-u for u,v in zip(h,h[1:])) <= T*unit)
    vals = mark_values(w, primitives(w)[1], lam)
    need(all(y*unit >= lam*v for y,v in zip(vals,h)))
    print("floor(10^12 G(T)) =", vals[-1]*10**12//1)
    print("lambda =", lam)
    square = 8 * logarithm(1/lam)[1] / logarithm(Q(2))[0]
    need(square < Q(2505333822, 10**9)**2)
    print("floor(10^9 C_bound) <=", isqrt(square*10**18//1))
