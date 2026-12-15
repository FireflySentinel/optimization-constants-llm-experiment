"""Exact arithmetic for the square lattice. Run python3 -B check_bound.py [archive.zip cert.json]."""

from fractions import Fraction as Q
from sys import argv
from strip_data import S, G, SZ, tr, pairing, ceildiv, load_j, load_d

if not __debug__:
    raise RuntimeError("Enable assertions.")
assert 1 <= len(argv) <= 3
X = Q(7006564951765643774, 1 << 64)
Y = Q(100000, 262937)
T = Y/X
TARGET = Q(2632845, 10**6)
Z = 1/TARGET
REL = Q(2, 10**6)
PHI = Q(71010506477427281, S)
SUP = Q(128, 125)
RHO = Q(21, 100)
S2 = S*S

# All vectors are unnormalised, in units of 1/S. Scalars outside the input
# lists and the table propagation in strip_data.py have their actual values.
U, Ix, Fx, Vx, Kx = load_j(argv[1] if len(argv) > 1 else None)
Iy = load_d(argv[2] if len(argv) > 2 else None)
F = [None]+[p[0] for p in Fx[1:]]
FH = [None]+[p[1] for p in Fx[1:]]
V, VH = ({i: v[j] for i, v in Vx.items()} for j in (0, 1))
K, KH = ({i: v[j] for i, v in Kx.items()} for j in (0, 1))
I = [None]+[Q(p[0], S) for p in Ix[1:]]
IH = [None]+[Q(p[1], S) for p in Ix[1:]]
IY = [None]+[Q(p[1], S) for p in Iy[1:]]


def dot(a, b):
    return Q(pairing(a, b), S2)


def vsum(seq):
    return [sum(col) for col in zip(*seq)]


def up(c, v):
    return [ceildiv(a*c.numerator, c.denominator) for a in v]


def show(label, a):
    # Floors for display only.
    n = (a*10**14).__floor__()
    print(f"{label:28s} {n//10**14}.{n%10**14:014d}")


def old_family():
    v, vh, y, yh = map(lambda d: vsum(d.values()), (V, VH, K, KH))
    assert all(10*j <= 9*a for j, a in zip(yh, U))
    assert all(b <= RHO*a for a, b in zip(v, VH[17]))
    res_lo = [a-PHI*(u-k) for a, u, k in zip(v, U, y)]
    res_hi = [a-PHI*(u-k) for a, u, k in zip(vh, U, yh)]
    assert min(res_lo) > 0
    assert all(a <= SUP*(u-k) for a, u, k in zip(vh, U, yh))
    assert all(a <= SUP*u for a, u in zip(vsum(F[7:]), U))
    start_lo = sum(I[1:])+sum(dot(V[i], vsum(F[18-i:])) for i in V)
    start_hi = sum(IH[1:])+sum(dot(VH[i], vsum(FH[18-i:])) for i in V)
    Llo = sum(dot(K[d], vsum(F[18-d:])) for d in K)
    Lhi = sum(dot(KH[d], vsum(FH[18-d:])) for d in K)
    score = Q(71707670591217509, S) + PHI*Q(385991980983321, S)
    assert start_lo + PHI*Llo >= score
    corr = dot(res_lo, [max(0, PHI*u-a) for u, a in zip(U, vsum(FH[7:]))])
    ceiling = start_hi+PHI*Lhi+dot(res_hi, [SUP*u-a for u, a in zip(U, vsum(F[7:]))])
    show("original lower", score)
    show("resolvent correction", corr)
    show("original family upper", ceiling)
    assert score > Q("1.00042271165502") and corr > Q("0.00007287347451")
    assert score + corr > Q("1.00049558")
    assert ceiling < Q("1.000507")
    return score+corr, ceiling


P0, P1 = old_family()


def finite(v, k, h):
    # Lower tables survive at hX via padding on the two sides of the triple.
    # Successive powers are rounded down.
    assert 0 < h <= 1
    c = (h*S).__floor__()
    multipliers = [S]
    for j in range(k*(20*k+41+2*G)):
        multipliers.append(multipliers[-1]*c//S)
    return [a*multipliers[k*(20*k+43+i//G+i%G)]//S for i, a in enumerate(v)]


def one_column(h, lam):
    z = X*h
    assert 2*z**3/(1-z) >= lam
    small = finite(F[2], 2, h)
    assert all(small[i] >= lam*FH[1][i] for i in range(0, SZ, G))
    B = X*(1+X)/(1-X)
    L = z*(1+2*(z+z*z+z**3))

    def short(a, b):
        return z**(1+b)*sum(z**(1+abs(s)) for s in range(-3, a))

    two = 2*sum(short(a, b)*short(b, a) for a in range(1, 4) for b in range(1, 4))
    assert z*z*L*L+two >= lam*B


def intervals(g, z):
    # On one side of the old incoming end. Index a-1 is the gap a.
    debits = [0]*(G+1)
    total = 0
    powers = [z**j for j in range(G+2)]
    for a in range(2, G):
        for b in range(1, G+1-a):
            w = (g[(b-1)*G+a-1]*powers[b+1]).__floor__()
            total += w
            for r in range(a-1, a+b+1):
                debits[r] += w
    assert all(debits[r] <= g[(r-1)*G] for r in range(1, G+1))
    return Q(2*total, S)


def multipliers(h, lam):
    one_column(h, lam)
    tables = [None]+[finite(F[i], i, h) for i in range(1, 18)]
    w = [0, lam, lam**2]+[intervals(tables[k], X*h) for k in range(3, 11)]
    w.append(intervals(vsum(tables[11:]), X*h))
    assert min(w[1:]) > 0
    return w, tables


def extra_at_X(w):
    g = w[1]*dot(V[17], F[7])
    for k in range(1, 11):
        v = [max(0, PHI*u-x) for u, x in zip(U, vsum(FH[7:7+k]))]
        g += 2*w[k]*dot(V[17], v)
    tail = [max(0, PHI*u-x) for u, x in zip(U, vsum(FH[7:17]))]
    middle = w[11]*dot(V[17], tail)
    show("end refills lower", g)
    show("internal refills lower", middle)
    assert g > Q("0.00012273310807") and middle > Q("0.00000114523118")
    return g+middle


def extra_finite(h, w, tables):
    v = finite(V[17], 17, h)
    return (w[1]*dot(v, tables[7])
            +2*sum(w[k]*dot(v, vsum(tables[7+k:])) for k in range(1, 11))
            +w[11]*dot(v, tables[17]))


H = Q(39999, 40000)
assert X*H < Z < X
weights, _ = multipliers(H, Q(13, 80))
R = Q(12, 25)
assert 2*sum(weights[1:11])+weights[11] <= R
D0 = extra_at_X(weights)
show("new part lower", D0)
assert D0 > Q("0.00012387")


# Integer enclosures for natural logarithms, scaled by L.
L = 1 << 70
TERMS = 24


def reduced(a, b):
    assert b <= a <= 2*b and b > 0
    n, d = a-b, a+b
    zl, zh = n*L//d, ceildiv(n*L, d)
    ul, uh = zl, zh
    ll, lh = 0, 0
    for j in range(1, 2*TERMS, 2):
        ll += 2*ul//j
        lh += ceildiv(2*uh, j)
        ul = ul*zl*zl//(L*L)
        uh = ceildiv(uh*zh*zh, L*L)
    return ll, lh+ceildiv(3*L, 3**(2*TERMS+1))


L2, H2 = reduced(2, 1)


def logs(a, b):
    assert a > 0 and b > 0
    if a < b:
        l, h = logs(b, a)
        return -h, -l
    k = a.bit_length()-b.bit_length()
    if a < (b << k):
        k -= 1
    l, h = reduced(a, b << k)
    return l+k*L2, h+k*H2


def lnlo(q):
    return Q(logs(q.numerator, q.denominator)[0], L)


def lnhi(q):
    return Q(logs(q.numerator, q.denominator)[1], L)


DT = lnlo(T)
DT17 = IY[17]/T**51-I[17]
DT20 = IY[20]/T**60-sum(dot(V[i], F[20-i]) for i in V)
assert min(DT, DT17, DT20) > 0


def mark_v(f, q, r, width, multiplier):
    # The arguments for one component are q and multiplier*r, with q upper,
    # r lower. The clipped tangent remainder is always nonnegative.
    n, d = multiplier.numerator, multiplier.denominator
    ans = 0
    for m, a, b in zip(f, tr(q), tr(r)):
        assert b > 0
        if d*a > n*b:
            high = logs(d*a, n*b)[1]
            ans += 2*m*(d*a*high-(d*a-n*b)*L)
    return 3*width*dot(f, q)+Q(ans, d*L*S2)/DT


def endpoint_marks(cover):
    c = 16
    ans = c*DT20/DT
    for i in V:
        q = up(SUP*(2+cover*(RHO+int(i == 17))), U)
        if i >= 12:
            q = vsum([q]+FH[18-i:7])
        ans += mark_v(VH[i], q, F[20-i], i, Q(c*(2 if i <= 13 else 1)))
    return ans


def tail_marks():
    c = Q(1, 10)
    ans = 0
    for j in range(1, 7):
        q = vsum([VH[i] for i in range(18-j, 18)])
        ans += c*DT17/DT+mark_v(FH[j], q, F[17-j], j, c)
    return ans


def marks():
    from wall import walls, W, Z as z0
    assert W == 10 and z0 > X
    through, same = walls()
    assert through < Q("1.384062") and same < Q("2.431205")
    # Concatenate complementary strips without overlapping a column.
    lower = [Q(1)]
    for j in range(1, W):
        lower.append(sum(I[i]*lower[j-i] for i in range(1, j+1)))
    mass2 = Q(2*sum(u*u for u in U), S2)
    rows = Q(max(sum(U[j:j+G]) for j in range(0, SZ, G)), S)
    ans = []
    for d in range(1, W+1):
        if d <= 3:
            z = [Q(3, 5), Q(9, 20), Q(101, 250)][d-1]
            minor = [Q(1)]
            for i in range(d):
                degree = 2+int(i > 0)+int(i+1 < d)
                a = 1-2*z+(degree-1)*z*z
                assert 0 < a <= 1
                minor.append(a*minor[-1]-(z*z*minor[-2] if i else 0))
            assert z > X and min(minor) > 0
            B = z*(1-z*z)*z**(d-1)/minor[-1]
            A = z*(1-z*z)*minor[-2]/minor[-1]
        else:
            z = z0
            B, A = through/lower[W-d], same
        E = mass2*B**3+4*rows**2*A*A*B
        m = dot(K[d], U)
        mh = dot(KH[d], U)
        assert E > mh >= m > 0
        ans.append(mh*lnhi(E/m)/lnlo(z/X))
    return sum(ans[:3]), sum(ans[3:])


assert all(IY[j] >= IH[j] >= I[j] > 0 for j in range(1, 18))
MI = sum(IH[j]*lnhi(IY[j]/I[j]) for j in range(1, 18))/DT
ME = tail_marks()
MKs, MKl = marks()
MV = endpoint_marks(0)
MVa = endpoint_marks(R)
NP = MI+ME+MV+SUP**2*(MKs+MKl)
NA = MI+ME+MVa+SUP**2*(1+RHO*R)*(MKs+MKl)
for name, val in [('I', MI), ('E', ME), ('K1..3', MKs), ('K4..10', MKl),
                  ('V', MV), ('V with refills', MVa), ('P', NP), ('P with refills', NA)]:
    show('marked '+name, val)
assert NP < Q("23.081") and NA < Q("24.7")
absolute = P0+D0-(1-Z/X)*NA
show("absolute test", absolute)
assert absolute > Q("1.00001179")
assert Q("1.00049558")+Q("0.00012387")-(1-Z/X)*Q("24.7") > 1

# The root comparison applies to the *exact* old family for every fugacity.
d = Q(3, 25000)
a = 1-d
B1 = lambda z: z*(1+z)/(1-z)
drop = (B1(X)-B1(a*X)
        +sum(I[j]*(1-a**(3*j)) for j in range(2, 18))
        +(P0-sum(IH[1:]))*(1-a**54))
assert P0 > sum(IH[1:]) and P1-drop < Q("0.999984")
h = Q("0.999879")
assert a-REL*X >= h
wr, tab = multipliers(h, Q("0.16"))
gain = extra_finite(h, wr, tab)
show("root test upper", P1-drop)
show("uniform gain at root", gain)
show("cost of root shift", REL*X*NP)
assert gain > Q("0.00001885") > Q("0.00001754") > REL*X*NP
print("PASS", TARGET, REL)

