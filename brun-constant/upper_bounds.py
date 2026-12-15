"""Rational arithmetic for the upper bound on Brun's constant. x stands for (d+e)/z and y for 1/u."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt


class Poly(dict):
    """Finite polynomial, keyed by (degree in x, degree in y)."""
    def __add__(self, other):
        result = Poly(self)
        for k, v in poly(other).items():
            result[k] = result.get(k, 0) + v
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = Poly()
        for (i, j), v in self.items():
            for (k, l), w in poly(other).items():
                index = (i + k, j + l)
                result[index] = result.get(index, 0) + v * w
        return result

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * (Q(1) / other)

    def __pow__(self, n):
        return self * (self ** (n - 1)) if n else poly(1)


def poly(v):
    return v if isinstance(v, Poly) else Poly({(0, 0): Q(v)})


def moment(p):
    """Integrate against x exp(-2x) dx; a factor y^j is then integrated over u from U to infinity."""
    total = Q(0)
    for (i, j), coef in p.items():
        if j == 1:
            raise ValueError("not integrable")
        scale = 1 if j == 0 else 1 / ((j - 1) * U**(j - 1))
        total += coef * Q(factorial(i + 1), 2**(i + 2)) * scale
    return total


def prime_moment(p):
    def b(i):
        val = Q("2.84")
        if i:
            for k in range(i + 1):
                val *= k + Q(1, 3)
        return val

    def m(j):
        return sum(comb(j, i) * b(i) * b(j-i) for i in range(j + 1))

    if any(j != 0 for i, j in p):
        raise ValueError("moments are taken in x only here")
    return sum(coef * m(i) for (i, j), coef in p.items())


def show(name, val):
    print(name, (val * 10**16).__ceil__(), "× 10^(-16)")


x = Poly({(1, 0): Q(1)})
y = Poly({(0, 1): Q(1)})
U = Q("44.939")
h = Q(".35")
t = Q(".25")
D = Q(8, 35)
a = Q(".58")
delta = Q(5, 16)
C = Q("1.320324")
eps = Q(".0037")
F0 = 16 * (C / delta)**2


def exp_integral(j):
    s = Q(10) / U
    return 10 / U**j * (1 / (1 + j*s) + j*s*s / (1 + j*s)**2)


pole = 8*C*(1/U - Q("1.98")/(2*U**2)
            - h/2 * (U+h-Q("1.98"))/(U+h)**3
            + eps * exp_integral(2) + Q(".11")*(1+eps)*exp_integral(3))
show("main term", pole)

# first factor of the zero sum
l0, l1 = Q("38.50"), Q("38.51")
M = Q(5150)
c1 = Q("4.04")
first = (D**2 * (1/(8*l0) - c1/(8*l1**2)
                 - (1-2*c1/l0)/(2*(l1+4)**2))
         + (16*D/M + 64/M**2) * (Q(".5") - c1/l1)/l0**2
         + (D/(2*M)+8/M**2)*Q("6.72")/l0**3) / (2*a)
show("first factor", first)

# second factor of the zero sum
B = Q(".4")
P = x**2*(1 + (6*x-12)*y)
Pd = ((x+B)**2-x**2)*(1+6*x/U) + (x+B)**2*(6*B/U)
Pr = (x+B)**2*(1-Q("9.6")/(U+h)+6*x/U)
Pmax = (x+B)**2*(1+6*x/U)
G = Q(".5") + (x-Q("3.47"))*y
Gr = Q(".5") - Q("3.47")/(U+h)+x/U
H = Q(".08")+x/4
J = Q(".05")+Q(".225")*x+x**2/16
fac = D**2 * t**4 * (1+eps)**2 * Q("1.008")
bulk = fac * moment(y**2 * P * G * (H-3*y)**2)
shift = fac * 4/U**2 * moment(Pd*(Q(".5")+x/U)*H**2)
ramp = fac / U**2 * moment(Pr*Gr*(Q("1.2")/h+Q(".015")+x/4))
arch = fac * Q(".012") * moment(Pmax * (
    (24/h**3 + 4*(Q(".56")+x/2)**2*Q("1.2")/h)/U**3 + 2*J**2/U**2))
arithmetic = (Q(".36")*(1+eps)**2*t**4*Q("1.52")*Q(".0000034")/U
              * prime_moment(Pmax*(1+3*H)))
trivial = Q(".022") * (1+eps)**2 * t**4 / U**2 * 4 * 20 / 12880
for name, val in zip(("J1", "J2", "J3", "J4", "J5", "J6"),
                     (bulk, shift, ramp, arch, arithmetic, trivial)):
    show(name, val)
second = bulk + shift + ramp + arch + arithmetic + trivial
show("second factor", second)
rad = (8*delta*F0)**2 * first * second
zeros = Q(isqrt((rad*10**32).__floor__()) + 1, 10**16)
show("zeros", zeros)
upper = Q("1.841589") + pole + zeros
show("total", upper)
if not (pole < Q(".229230133") and first < Q(".000121213")
        and second < Q(".000000507964") and zeros < Q(".005602881")
        and upper < Q("2.076423")):
    raise ArithmeticError("rational bound not met")
