"""Exact rational check of the fixed recursion in Section 7 of the paper
(upper bound for diagonal Ramsey numbers). Uses only the Python standard library."""

from fractions import Fraction as Q


def check(condition):
    if not condition:
        raise ArithmeticError("inequality fails")


a = Q("1.062857803645")
B = Q("1.38648027") - a
half = Q(1, 2)
gamma = Q("0.6195")
scale = 10**15


def up(t):
    return Q(-((-t * scale) // 1), scale)


def down(t):
    return Q((t * scale) // 1, scale)


def log_hi(t):
    """Upper bound for log(t), with error strictly less than 3 / scale."""
    u = (t - 1) / (t + 1)
    check(isinstance(u, Q) and abs(u) <= Q(3, 5))
    power = u
    value = Q(0)
    for j in range(40):
        value += 2 * power / (2 * j + 1)
        power *= u * u
    return down(value) + Q(2, scale)


def divergence(p, r):
    check(0 < p < 1 and 0 < r < 1)
    v = p + (1 - p) * r
    return v * log_hi(v / p) + (1 - v) * log_hi(1 - r)


def density(p):
    q = Q(".38") + Q(".48") * (p - half)
    r = Q(".365") + Q(".95") * (p - half)
    check(0 < q < 1 and 0 < r < 1)
    v = (a - log_hi(1 / p)) / (log_hi(1 / (1 - q)) + q * (1 - r) / r)
    c = divergence(p, r) + v * (log_hi(1 / q) - (1 - q) * (1 - r))
    check(v > 0 and c > 0)
    return up(a / (1 + v)), up((B + c) / (1 + v))


def symmetric_bound():
    q, r, d = Q(".38"), Q(".365"), Q(".3434")
    u = 1 - r
    L = log_hi(1 / (1 - q)) + q * u / r
    M = log_hi(1 / q) - (1 - q) * u
    v = (a - log_hi(Q(2))) / L
    D = divergence(half, r)
    D1 = u * log_hi(1 + 2 * r / u) - 2 * r
    f = a + B + D - 2 * gamma + (M - 2 * gamma) * v
    df = -a + B + D + M * v - d * (D1 + 2 * (M - 2 * gamma) / L)
    check(abs(df) < Q(".000019") and f < -Q(".000201"))
    check(L > Q("1.13901") and M / L > Q(".50301"))
    check(Q(".8") * a + Q("1.2") * B < 2 * gamma)
    check(log_hi(Q(100, 43)) < a)
    low, high = Q(".43"), Q(".57")
    h = Q(".503")
    check(r * r / (r + u * low) < h)
    check(2 * gamma * d / Q("1.139") + (half + d - high) *
          (r * r / (r + u * low) - h) - 2 * low * (h - r)
          - 4 * u * r * low**2 / (2 * u * low + r) < 0)


def bound():
    w, q = Q(3, 8), Q(".345")
    L = log_hi(Q(2))
    r = q / ((a - L) / w - log_hi(1 / (1 - q)) + q)
    A, b = a, B
    c = up(divergence(half, r) + w * (log_hi(1 / q) - (1 - q) * (1 - r)))
    check(c > 0)
    for j in range(350, 491):
        x = Q(j, 1000)
        alpha, theta = density(1 - x)
        K, T = gamma + w * alpha, w * theta
        h = (1 - x) / x
        P = L + w * log_hi(1 / (1 - x))
        z = h * (A - P)
        r = down(z - z**3 / 3)
        J = divergence(half, r) + w * log_hi(1 / x)
        den = c - T + r * h * (A - K)
        check(den > 0)
        lam = (c - J + r * z) / den
        check(0 < lam < 1)
        A1 = (1 - lam) * A + lam * K
        b1 = (1 - lam) * b + lam * gamma
        c1 = (1 - lam) * c + lam * T
        z1 = h * (A1 - P)
        check(c1 == J - r * z1 and r * z1 <= w * (1 - r) * (1 - x))
        A, b, c = up(A1), up(b1), up(c1)
    value = (A + b + c) / (1 + w)
    check(value < Q("1.235922") < log_hi(Q("3.44156")) - Q(3, scale))
    return A, b, c, value


if __name__ == "__main__":
    check(2 * Q(3, 5)**81 / (81 * (1 - Q(3, 5)**2)) < Q(1, scale))
    symmetric_bound()
    print(*bound(), sep="\n")
