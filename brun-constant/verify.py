"""Verify the lower bound for Brun's constant from the published block counts. All divisions round down."""
import io
import lzma
import sys
import zipfile
from math import prod

TABLE = "verification/certificates/chaffin-twin-blocks.txt.xz"
K = 10**25
NICELY = 1831808063432 * (K // 10**12)
SW = 1834700669441 * (K // 10**12)
PT = 1840503 * (K // 10**6)
COUNTS = {10**16: 10304195697298, 2 * 10**16: 19831847025792,
          10**17: 90948839353159, 10**18: 808675888577436,
          4 * 10**18: 3023463123235320, 10**19: 7237518093734545}
SUMS = {10**16: 100030975748840936049471331988,
        10**17: 8845932851606583870445087810664,
        10**18: 787856580445094973890123224025552,
        10**19: 70616429955273062262709840557248156}
PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
P = prod(p - 2 for p in PRIMES)
Q = 6 * prod(PRIMES)
E = 3**len(PRIMES)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def decimal(x):
    return f"{x // K}.{x % K:025d}"


class Segment:
    """Uses the full sum of primes over [A,10A]; adds reciprocals only over [C,10A]."""
    def __init__(self, A, C):
        self.A, self.C = A, C
        self.T = C + 9 * A // 2
        self.t = self.T**2
        self.endpoint = self.spaced = 0
        self.joint = (-K * (SUMS[10 * A] - SUMS[A])) // self.t

    def add(self, a, b, n, W):
        require(self.A <= a < b <= 10 * self.A and not a < self.C < b, "cutoff inside a block")
        if a < self.C:
            self.joint += K * (2 * n * P * a + W) // (P * self.t)
            return
        self.endpoint += 2 * K * n // b
        self.spaced += K * (2 * n * P * b + W) // (P * b * b)
        r = max(a, min(b, self.T))
        u = r * r
        self.joint += K * (2 * n * P * r * (self.t + u) + W * abs(self.t - u)) // (P * u * self.t)


def report(name, prefix, *parts):
    values = [prefix + sum(getattr(s, col) for s in parts)
              for col in ("endpoint", "spaced", "joint")]
    print(name, *(decimal(x) for x in values))
    return values[2]


def check(lines):
    first = Segment(10**16, 2 * 10**16)
    second = Segment(10**17, 10**17)
    third = Segment(10**18, 10**18)
    tail = Segment(10**18, 4 * 10**18)
    parts = {10**16: (first,), 10**17: (second,), 10**18: (third, tail)}
    A = 10**16
    count = stop = rows = lo = hi = 0
    for line in lines:
        tag, word, start, width, number = line.split()
        require((tag, word) == (b"twin_A007508:", b"block"), "line format")
        a, h, n = int(start), int(width), int(number)
        b = a + h
        require(a == stop and h > 0 and h % 2 == 0 and n >= 0, "blocks")
        stop = b
        count += n
        if b in COUNTS:
            require(count == COUNTS[b], f"cumulative twin prime count at {b}")
        if a < 10**16:
            require(b <= 10**16, "block straddles 10^16")
            continue
        rows += 1
        lo += 2 * n * a
        hi += 2 * n * b
        W = Q * max(n - E, 0)**2
        for s in parts[A]:
            s.add(a, b, n, W)
        if b == 10 * A:
            S = SUMS[b] - SUMS[A]
            require(lo <= S <= hi and S % 12 == 0, "sum of primes")
            print("segment start, blocks, sum of primes", A, rows, S)
            for s in parts[A]:
                print("cutoff, right end, spacing, joint", s.C, s.endpoint, s.spaced, s.joint)
            A = b
            rows = lo = hi = 0
    require(stop == A == 10**19, "end of table")
    main = report("Sorenson–Webster", SW, second, third)
    old = report("Platt–Trudgian", PT, tail)
    separate = report("Nicely", NICELY, first, second, third)
    require(main > 184180169665638 * (K // 10**14), "main lower bound")
    require(old > 184179421215379 * (K // 10**14), "Platt–Trudgian prefix lower bound")
    require(separate > 184180163217468 * (K // 10**14), "Nicely prefix lower bound")


if __name__ == "__main__":
    source = sys.argv[1] if len(sys.argv) == 2 else io.BytesIO(sys.stdin.buffer.read())
    with zipfile.ZipFile(source) as archive, archive.open(TABLE) as raw:
        with lzma.open(raw, "rb") as table:
            check(table)
