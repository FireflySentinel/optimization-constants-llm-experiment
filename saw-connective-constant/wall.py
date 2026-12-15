"""Two scalar wall bounds. Positive row operators on the fixed 10-column strip."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache

W = 10
Z = Fraction(39, 100)
BASE = 100**W
UNIT = 10**90
O, H = W, W+1
EMPTY = (-1,)*(W+2)


@lru_cache(None)
def local(s, i):
    # The active slots i, H carry first the down/left, then the up/right edges.
    a, b = s[i], s[H]
    if a == H:
        return ()
    state = list(s)
    state[i] = state[H] = -1
    u = i if a < 0 else a
    v = H if b < 0 else b
    state[u], state[v] = v, u
    join = (tuple(state), 39)
    if a >= 0 and b >= 0:
        return (join,)
    straight = (s, 100 if a < 0 and b < 0 else 39)
    return (straight, join)


def row(vec, insert=False):
    if insert:
        vec = {s[:W]+(H, O): n for s, n in vec.items()}
    for i in range(W):
        out = defaultdict(int)
        for s, n in vec.items():
            for t, value in local(s, i):
                out[t] += n*value
        vec = out
    return vec


def divide(n):
    return (n+BASE-1)//BASE


def plus_row(a, vec):
    # Owing to the projection off EMPTY, this works for either terminal count.
    out = dict(a)
    for s, n in row(vec).items():
        if s != EMPTY and s[H] < 0:
            out[s] = out.get(s, 0)+divide(n)
    return out


def majorant(a):
    # An explicit polynomial vector. Only the final order inequality is used.
    v = {}
    for k in range(1, 2*W*W+1):
        v = plus_row(a, v)
        if k == W*W:
            first = v
    assert first.keys() <= v.keys()
    u = {s: 2*n-first.get(s, 0) for s, n in v.items()}
    assert min(u.values()) > 0
    assert all(u.get(s, 0) >= n for s, n in plus_row(a, u).items())
    return u


def reverse(s):
    assert s[H] < 0
    return tuple(W-1-j if 0 <= j < W else j
                 for j in s[:W][::-1]+s[W:])


def group(vec):
    g = defaultdict(list)
    for s, n in vec.items():
        g[tuple(i for i in range(W) if s[i] >= 0)].append((s, n))
    return g


def glue(v, w):
    # Follow the trail from the first terminal. It must use every vertical slot.
    g = group(w)
    total = 0
    for active, rows in group(v).items():
        for s, n in rows:
            assert s[O] >= 0
            for t, m in g[active]:
                assert (s[H] >= 0) != (t[O] >= 0) and t[H] < 0
                cur = s[O]
                layer = 0
                for _ in active:
                    if cur >= W:
                        break
                    cur = (s if layer else t)[cur]
                    layer ^= 1
                else:
                    assert cur >= W
                    total += n*m
    return Fraction(total, UNIT**2)


@lru_cache(None)
def walls():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    caps = majorant({s: divide(n) for s, n in row({EMPTY: UNIT}).items()
                      if s[H] < 0 and s != EMPTY})
    caps[EMPTY] = UNIT
    turn = row(caps, True)
    edge = {s: divide(n) for s, n in turn.items() if s[H] < 0}
    same = {s: divide(n) for s, n in turn.items() if s[H] >= 0}
    many = majorant(edge)
    other = {reverse(s): n for s, n in edge.items()}
    B = glue(same, caps)+2*glue(many, other)
    A = Z+2*glue(many, edge)
    return B, A


if __name__ == '__main__':
    for label, q in zip(("through", "return"), walls()):
        print(label, (q*10**12).__ceil__(), "/ 10^12")

