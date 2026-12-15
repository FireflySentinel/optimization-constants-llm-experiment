"""Exact verification for the upper bound 12.994 on the Stanley-Wilf limit of 1324.

Checks, in integer and rational arithmetic only, the coefficient conditions of
Lemma 7.1 of the accompanying paper: the signs of the coefficients of the
polynomials A = K L - P_0 and B = K R - P_1, the positivity of all 67
coefficients of U_j and V_j (j = 0, 1), the inequality K^6 > 1 + w_j, the sign
of Brignall's cubic at u = 1/(M - 2), and M^10 K^12 < (6497/500)^11.
Run: python3 verify.py   (prints OK)
"""
from fractions import Fraction as Q
x,y,K,M = Q(4,5),Q(8,9),Q(59341,25000),Q(59514,10000)
w = [(x*y)**-5,x**-5]
h = [[999975640,1465971472,2336696032,3823189408,4283204224,5402197504,4704849920],
     [728444651,1167037446,1861731016,3236104768,3116497280,4718533120,4363542528]]
P = [[1004969951,11095318091,55816953797,169097470777,343506826694,491690298302,
      508044661786,377056791490,196737066763,68580152295,14356551537,1366088469],
     [1002773605,11053316583,55458427515,167314543313,337665351890,479215589382,
      488927495478,358977002626,185446942265,64126343971,13337280735,1262624669]]

def scale(c,f):
    return [c*t for t in f]

def add(*fs):
    assert len(set(map(len,fs))) == 1
    return list(map(sum,zip(*fs)))

def mul(f,g):
    v = [0]*(len(f)+len(g)-1)
    for i,c in enumerate(f):
        for j,d in enumerate(g):
            v[i+j] += c*d
    return v

def pw(f,n):
    v = [1]
    for i in range(n):
        v = mul(f,v)
    return v

def H(s,A,B):
    return add(*(scale(c,mul(pw(A,6-i),pw(B,i))) for i,c in enumerate(h[s])))

L = scale(10**9,pw([1,1],11))
R = mul([420000000,10**9],pw([1,1],10))
A = add(scale(K,L),scale(-1,P[0]))
B = add(scale(K,R),scale(-1,P[1]))
assert min(A)>0 and B[0]<0 and B[-1]>A[-1]
for s in (0,1):
    assert min(h[s])>0 and min(P[s])>0 and K**6>1+w[s]
    U = add(pw(P[s],6),scale(-1,pw(L,6)),scale(-w[s],pw(R,6)))
    V = add(H(s,A,B),scale(-1,H(0,L,R)),scale(-w[s],H(1,L,scale(1/K,B))))
    assert len(U)==len(V)==67 and min(U)>0 and min(V)>0

u = 1/(M-2)
assert 4*x*(x*x-9*x*y+27*y*y)*u**3+12*x*(6*y-x)*u**2+3*(4*x-3*y)*u < 4
assert M**10*K**12 < Q(6497,500)**11
print("OK")
