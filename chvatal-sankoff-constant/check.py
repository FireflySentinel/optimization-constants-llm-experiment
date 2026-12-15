"""Exact rational check of the bounds in Section 6 of PROOF.md.

Every quantity is a Python Fraction; the logarithms are enclosed by the
truncated series and remainder bound stated in Section 6.  Decimals printed
below are truncated toward zero.

Run:  python3 -I -B check.py   (Python 3, standard library only, well under a second)
"""
from fractions import Fraction as Fr
from math import floor, ceil

z = Fr(223, 625)
lam = Fr(8116075413730513074, 2**64)
r = z * z / (lam * (1 - z))
q = z / r
vs = q / (1 + z)
theta = q * (q - (1 - q) * sum(vs**j for j in range(1, 7)))
H = 1 / (1 - r) - theta / (1 - z)


def dec(x, n=20):
    s = "-" if x < 0 else ""
    x = abs(x)
    i = x.numerator * 10**n // x.denominator
    return s + str(i // 10**n) + "." + str(i % 10**n).zfill(n)


def check(cond, what):
    if not cond:
        raise SystemExit("FAILED: " + what)
    print("ok   " + what)


print("r     =", dec(r))
print("q     =", dec(q))
print("theta =", dec(theta))
print("H     =", dec(H))
check(Fr("0.44985") < r < Fr("0.44987"), "0.44985 < r < 0.44987")
check(Fr("0.79313") < q < Fr("0.79314"), "0.79313 < q < 0.79314")
check(Fr("0.40741") < theta < Fr("0.40742"), "0.40741 < theta < 0.40742")
check(z < r < Fr(1, 2) and 2 * z < 1, "z < r < 1/2 and 2z < 1")
# sum_t Q_t = (1/(1-r) - theta/(1-rq))/H, and rq = z
check(r * q == z and (1 / (1 - r) - theta / (1 - r * q)) / H == 1, "Q is a probability distribution")


def P(t):
    return Fr(1, 2 ** (t + 1))


def Q(t):
    return r**t * (1 - theta * q**t) / H


def g(t):
    return P(t) / Q(t)


def f(t):
    return g(t) - 1


# g_{t+1}/g_t = (1 - x)/(2r(1 - qx)) with x = theta q^t decreasing in t, and
# x -> (1 - x)/(1 - qx) is decreasing since q < 1; so g_{t+1}/g_t increases.
check(0 < theta < 1 and 0 < q < 1, "0 < theta < 1 and 0 < q < 1")
gb = [("0.999", "1"), ("0.972", "0.973"), ("0.983", "0.984"), ("1.020", "1.021")]
for t, (lo, hi) in enumerate(gb):
    print("g_%d   =" % t, dec(g(t)))
    check(Fr(lo) < g(t) < Fr(hi), "%s < g_%d < %s" % (lo, t, hi))

# (11): Z(m) = sum_{a>=0} z^a f_{m+a}; first 15 terms, remainder in [0, R_m]
ratio = z / (2 * r)
check(ratio < 1, "z/(2r) < 1")
Zs = {}
for m in range(3):
    S = sum(z**a * f(m + a) for a in range(15))
    R = H / (2 * (2 * r) ** m * (1 - theta)) * ratio**15 / (1 - ratio)
    Zs[m] = (S, S + R)
    print("Z(%d) in [%s, %s]" % (m, dec(S), dec(S + R)))
check(Fr("-0.009") < Zs[0][0] and Zs[0][1] < 0, "-0.009 < Z(0) < 0")
check(Fr("-0.023") < Zs[1][0] and Zs[1][1] < 0, "-0.023 < Z(1) < 0")
check(Zs[2][0] > 0, "Z(2) > 0")

# (12): B_0(m) - C_0(m) >= 0 for m = 0..7, with the table of Section 6
c = {0: Fr(9, 1000), 1: Fr(23, 1000)}


def B0(m):
    return sum((r ** (i + 1) - z ** (i + 1)) / (r - z) * f(m + i) for i in range(15))


def C0(m):
    return sum(vs**j * z ** (-min(j, m)) * c.get(max(m - j, 0), 0) for j in range(1, 7))


rowB = [16, 54, 171, 347, 574, 848, 1171, 1543]
rowC = [13, 35, 92, 146, 227, 335, 446, 445]
for m in range(8):
    b, cc = floor(1000 * B0(m)), ceil(1000 * C0(m))
    print("m = %d: floor(1000 B_0) = %d, ceil(1000 C_0) = %d" % (m, b, cc))
    check(b == rowB[m] and cc == rowC[m] and b >= cc, "table column m = %d, B_0(%d) >= C_0(%d)" % (m, m, m))


def log_encl(x):
    v = (x - 1) / (x + 1)
    T = 2 * sum(v ** (2 * j + 1) / (2 * j + 1) for j in range(26))
    e = 2 * abs(v) ** 53 / (53 * (1 - v * v))
    return T - e, T + e


L2z = log_encl(2 * z)
Llam = log_encl(lam)
LHr = log_encl(H / (4 * r))
S30 = sum(theta**d / (d * (2 - q**d)) for d in range(1, 31))
rem = theta**31 / (31 * (1 - theta))
Dlo, Dhi = LHr[0] + S30, LHr[1] + S30 + rem
print("Delta in [%s, %s]" % (dec(Dlo, 22), dec(Dhi, 22)))
check(Fr("0.00110129491822") < Dlo and Dhi < Fr("0.00110129491828"), "0.00110129491822 < Delta < 0.00110129491828")

# both numerator and log(lambda) are negative
nlo, nhi = 2 * L2z[0] + Dlo / 2**26, 2 * L2z[1] + Dhi / 2**26
check(nhi < 0 and Llam[1] < 0, "2 log(2z) + 2^-26 Delta < 0 and log(lambda) < 0")
Ulo, Uhi = nhi / Llam[0], nlo / Llam[1]
olo, ohi = 2 * L2z[1] / Llam[0], 2 * L2z[0] / Llam[1]
print("2 log(2z)/log(lambda)                  in [%s, %s]" % (dec(olo, 22), dec(ohi, 22)))
print("(2 log(2z) + 2^-26 Delta)/log(lambda)  in [%s, %s]" % (dec(Ulo, 22), dec(Uhi, 22)))
check(Fr("0.82196291938286844") < Ulo and Uhi < Fr("0.82196291938286845"),
      "0.82196291938286844 < (2 log(2z) + 2^-26 Delta)/log(lambda) < 0.82196291938286845")
print("gamma_2 < 0.82196291938286845")
