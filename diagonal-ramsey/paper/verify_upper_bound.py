"""Exact rational check of the recursion in Section 5 of the paper
(upper bound for diagonal Ramsey numbers). Uses only the Python standard library.

log_hi: the rational upper bound for the logarithm; div_hi: the upper bound for D_p(r);
initial: the initial pair bound; advance: one change of the weight;
cut: the exponent bound at density p; seed: the choice of r in the initial pair bound;
triangle: the recursion H(J, s, x, n); outer, inner: the two off-diagonal bounds;
diagonal: the recursion at density 1/2 and the final exponent.
"""
from fractions import Fraction as Q

INNER = (Q(".72"), Q(".525"))
OUTER = (Q("1.066"), Q(".32002"))
scale = 10**15


def check(ok):
    if not ok:
        raise ArithmeticError("inequality fails")


def down(t):
    return Q((t * scale) // 1, scale)


def up(t):
    return -down(-t)


def log_hi(t):
    """Upper bound for log(t) from the atanh series, with all roundings upward."""
    check(t > 0)
    if t < Q(1, 4):
        return log_hi(2 * t) + log_hi(Q(1, 2))
    if t > 4:
        return log_hi(t / 2) + log_hi(Q(2))
    v = (t - 1) / (t + 1)
    check(isinstance(v, Q) and abs(v) <= Q(3, 5))
    u = -((-v * scale) // 1)
    power = u
    total = 1
    for j in range(1, 81, 2):
        total -= (-2 * power) // j
        power = -((-power * u * u) // (scale * scale))
    return Q(total, scale)


def div_hi(p, r):
    check(0 < p < 1 and 0 <= r < 1)
    v = p + (1 - p) * r
    return v * log_hi(v / p) + (1 - v) * log_hi(1 - r)


def initial(p, s, r, red, intercept):
    check(0 < s < 1 and 0 < r < 1)
    L = log_hi(1 / (1 - s)) + s * (1 - r) / r
    w = down((red - log_hi(1 / p)) / L)
    C = up(div_hi(p, r) + w * (log_hi(1 / s) - (1 - s) * (1 - r)))
    check(L > 0 and w > 0 and C > 0)
    return w, red, intercept, C


def advance(p, state, x, graph):
    w, A, b, C = state
    alpha, theta = graph
    h = (1 - x) / x
    L = log_hi(1 / (1 - x))
    M = log_hi(1 / x)
    z = h * (A - log_hi(1 / p) - w * L)
    u = z / (1 - p)
    if u <= 0:
        r = Q(0)
    else:
        v = p * (1680 * u + 40 * u**3)
        r = down(v / (v + 1680 - 840 * u + 180 * u**2 - 20 * u**3 + u**4))
    D = div_hi(p, r)
    den = M - theta - r * h * (alpha - L)
    check(den > 0)
    delta = down((C - D - w * M + r * z) / den)
    check(delta > 0)
    wn = w + delta
    An = A + delta * alpha
    Cn = C + delta * theta
    zn = h * (An - log_hi(1 / p) - wn * L)
    check(Cn >= D + wn * M - r * zn)
    check(r * zn <= wn * (1 - x) * (1 - r))
    return wn, up(An), b, up(Cn)


def cut(state):
    w, A, b, C = state
    return up(A / (1 + w)), up((b + C) / (1 + w))



def seed(p, s, red):
    L = log_hi(1 / (1 - s))
    target = (1 - s) * (red - log_hi(1 / p)) / (1 - p)
    u = Q(1)
    for _ in range(5):
        Z = log_hi(1 + u / p)
        B = s + L * u
        u = down(u - (Z * B - target) / (L * Z + B / (p + u)))
    return down(u / (1 + u))


def triangle(line, s, X, m):
    check(0 < s < X < 1)
    nodes = []
    for i in range(1, m + 1):
        x = s + (X - s) * i / m
        p = 1 - x
        state = initial(p, s, seed(p, s, line[0]), *line)
        for y, H in nodes:
            state = advance(p, state, y, H)
        nodes.append((x, cut(state)))
    return nodes[-1][1]


def outer():
    x = Q(".345")
    alpha, theta = triangle(INNER, Q(".195"), x, 48)
    check(alpha <= OUTER[1] and max(theta, log_hi(1 / x)) <= OUTER[0])
    return alpha, theta

def inner():
    a, b = INNER
    cap = Q(".26")
    check(OUTER[0] - OUTER[1] > a - b)
    check(OUTER[0] * (1 - cap) + OUTER[1] * (1 + cap) <= a * (1 - cap) + b * (1 + cap))
    y = Q(0)
    count = 0
    while y < cap:
        v = Q(".37") * y
        u = Q(".2") * y
        A, B = triangle(OUTER, Q(".348") + u, Q(".5") + v, 24)
        C, D = triangle(OUTER, Q(".348") - u, Q(".5") - v, 24)
        check(A - B >= a - b)
        check(A * (1 - y) + B * (1 + y) <= a * (1 - y) + b * (1 + y))
        E = a - b + C - D
        yn = min(cap, down((a + b - C - D) / E)) if E > 0 else cap
        check(yn > y)
        check(C + D + E * y <= a + b and C + D + E * yn <= a + b)
        y = yn
        count += 1
    return count

def diagonal():
    H = {}
    for i in range(174, 251):
        p = 1 - Q(i, 500)
        e = p - Q(1, 2)
        s = Q(".348") + Q(".65") * e
        state = initial(p, s, seed(p, s, OUTER[0]), *OUTER)
        for j in range(174, i):
            x = Q(j, 500)
            if x >= s + Q(".001"):
                state = advance(p, state, x, H[j])
        H[i] = cut(state)
    F = sum(H[250])
    return state, F


if __name__ == "__main__":
    check(2 * Q(3, 5)**81 / (81 * (1 - Q(3, 5)**2)) < Q(1, scale))
    print("I to O: (alpha, theta) =", outer())
    print("O to I: number of intervals =", inner())
    state, F = diagonal()
    check(F < -log_hi(1 / Q("3.4271")))
    print("diagonal: (w, A, b, C) =", state)
    print("exponent =", F, "=", float(F))
