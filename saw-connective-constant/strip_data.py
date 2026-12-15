"""Read the two public strip enclosures and propagate their integer endpoints."""

import io
import json
import re
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

if not __debug__:
    raise RuntimeError("Enable assertions.")

J_URL = "https://zenodo.org/api/records/25169303/files/saw-three-crossing-seams-v3.zip/content"
D_URL = ("https://raw.githubusercontent.com/math-optimization-problems/"
         "c38a-connective-constant/19738a21e918d8fcfc4a297410e9de1b97db4e6d/"
         "cert_c38a_span20.json")
S = 1 << 56
G = 48
SZ = G*G
TRANSPOSE = [j*G+i for i in range(G) for j in range(G)]


def readfile(file, url):
    if file:
        return Path(file).read_bytes()
    with urlopen(url) as page:
        return page.read()


def ceildiv(a, b):
    return -(-a // b)


def tr(u):
    assert len(u) == SZ
    return [u[j] for j in TRANSPOSE]


def pairing(u, v):
    assert len(u) == SZ
    return 2*sum(a*b for a, b in zip(u, tr(v)))


def bounds(lo, hi):
    assert len(lo) == len(hi)
    assert all(0 <= a <= b for a, b in zip(lo, hi))
    return lo, hi


def minus(a, b):
    assert len(a[0]) == len(b[0])
    return bounds([max(0, i-j) for i, j in zip(a[0], b[1])],
                  [i-j for i, j in zip(a[1], b[0])])


def times(a, u):
    return bounds([a[0]*v//S for v in u[0]], [ceildiv(a[1]*v, S) for v in u[1]])


def section(s, name):
    return s.split('def '+name+' ', 1)[1].split('\ndef ', 1)[0]


def tables(s, name):
    vectors = [list(map(int, z.split()))
               for z in re.findall(r'table48% "([^"]+)"', section(s, name))]
    assert all(len(v) == SZ for v in vectors)
    return vectors


def scalar_irreducibles(B):
    # B[0] unused. All scales have been converted exactly to 2^56.
    I = [None]
    for n in range(1, len(B)):
        lo, hi = B[n]
        for j in range(1, n):
            lo -= ceildiv(I[j][1]*B[n-j][1], S)
            hi -= I[j][0]*B[n-j][0]//S
        assert 0 < lo <= hi
        I.append((lo, hi))
    return I


def load_j(file=None):
    with ZipFile(io.BytesIO(readfile(file, J_URL))) as z:
        s = z.read('lean/SawBound/Tables.lean').decode()
        raw = z.read('lean/SawBound/RawImages.lean').decode()
        U = list(map(int, z.read('certificate/trial48.txt').split()))
        assert [U] == tables(s, "U") and min(U) > 0
    bs = re.findall(r'⟨(\d+),(\d+)⟩', section(s, 'rawB'))
    assert bs[0] == bs[-1] == ('0','0') and len(bs) == 19
    B = [None]+[(int(l)//2, ceildiv(int(h), 2)) for l, h in bs[1:18]]
    I = scalar_irreducibles(B)
    C = [None]
    F = [None]
    cs = tables(s, "rawC")
    assert len(cs) == 34
    for n in range(1, 18):
        v = bounds([u//2 for u in cs[2*n-2]], [ceildiv(u, 2) for u in cs[2*n-1]])
        C.append(v)
        for j in range(1, n):
            v = minus(v, times(I[j], C[n-j]))
        F.append(v)
    assert [x for box in F[1:] for x in box] == tables(s, "freeF")

    # Index 0 denotes U, 1..10 denote K_d U, 11..21 denote V_7..V_17.
    # At the operands just computed the published images are for A, not T.
    vec = tables(s, "vec")
    assert len(vec) == 42
    operands = [(U, U)]+list(zip(vec[::2], vec[1::2]))
    images = {}
    for j in range(22):
        im = tables(raw, 'imageA'+str(j))
        assert len(im) == 2*((10 if j <= 10 else 21)-j)
        for d, sides in enumerate(zip(im[::2], im[1::2]), 1):
            images[j, d] = bounds(*sides)
    assert len(images) == 110

    def transfer(d, j, v):
        assert operands[j] == v
        out = images.pop((j, d))
        for k in range(1, d):
            weight = (pairing(v[0], F[k][0])//S, ceildiv(pairing(v[1], F[k][1]), S))
            out = minus(out, times(weight, C[d-k]))
        return out

    V = {}
    for i in range(7, 18):
        v = F[i]
        for j in range(7, i):
            v = minus(v, transfer(i-j, j+4, V[j]))
        assert v == operands[i+4]
        V[i] = v
    Y = {}
    for d in range(1, 11):
        v = transfer(d, 0, (U, U))
        for j in range(1, d):
            v = minus(v, transfer(d-j, j, Y[j]))
        assert v == operands[d]
        Y[d] = v
    assert not images
    return U, I, F, V, Y


def load_d(file=None):
    j = json.loads(readfile(file, D_URL))
    assert j["exact_parameters"]["x_rational"] == "100000/262937"
    data = j['B_s_exact_int_scale_2p52']
    B = [None]+[tuple(16*b for b in data[str(i)]) for i in range(1, 21)]
    assert all(0 < a <= b for a, b in B[1:])
    return scalar_irreducibles(B)

