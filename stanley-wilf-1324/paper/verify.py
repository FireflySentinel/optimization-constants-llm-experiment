"""Exact verification of the rational inequalities used in the paper
"The growth rate of 1324-avoiding permutations is between 32/3 and 12.994".

Only integer and rational arithmetic (fractions.Fraction) is used.

check_upper() verifies Lemma 8.1 (a)-(f): the signs of the coefficients of
A = K L - P_0 and B = K R - P_1, the positivity of all 67 coefficients of U_j
and V_j^* (j = 0, 1), K^6 > 1 + w_j, m_0 < M with r_0 = 53/125, and
M^10 K^12 < (6497/500)^11.

check_lower() verifies the comparisons used for the lower bound 32/3: the
parameters z = 3/32, theta = 704/625, t_0 = 66/625, v = 269/100 (the facts
used in Proposition 10.3 and Lemma 11.4), the constants and inequalities of
Lemma 13.1, the interval bounds of Lemma 14.5 together with the bound on H^*
used in the proof of Proposition 14.6, and Lemma 15.1.

Run: python3 verify.py   (prints OK)
"""
from fractions import Fraction as Q


def check_upper():
    x,y,K,M = Q(4,5),Q(8,9),Q(59341,25000),Q(59514,10000)
    w = [(x*y)**-5,x**-5]
    h = [[999975640,1465971472,2336696032,3823189408,4283204224,5402197504,4704849920],
         [728444651,1167037446,1861731016,3236104768,3116497280,4718533120,4363542528]]
    P = [[1004969951,11095318091,55816953797,169097470777,343506826694,491690298302,508044661786,377056791490,196737066763,68580152295,14356551537,1366088469],
         [1002773605,11053316583,55458427515,167314543313,337665351890,479215589382,488927495478,358977002626,185446942265,64126343971,13337280735,1262624669]]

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

    r = Q(53,125)
    assert 2+x+3*r+r*r/y+x*y/r == Q(354852037,59625000) < M
    assert M**10*K**12 < Q(6497,500)**11


def check_lower():
    rho=Q(4,27)
    p=Q(309,1000)
    h=lambda s: 1-rho*(1+s)**2/s
    b=lambda s: rho*(1+s)/s
    e=1-rho*(1+p)**2
    lam=h(p)/(rho*(1+h(p)/e)**2)
    D=(1-p*p)*(1+h(p)/e)/e
    s0=rho*D/(1-rho*D)
    H=h(s0)/rho
    def P(W):
        return W*W-(H+b(s0)*Q(27,16))*W+H
    assert 0<s0<Q(1,3)
    assert P(1+b(s0)*Q(6026,10000))<0<P(1+b(s0)*Q(6027,10000))
    v0=Q(1,2)
    u=lam*rho
    c=h(v0)+u*b(v0)*D
    def F(g):
        return g*g-c*g+u*h(v0)
    g0,g1=Q(14652,100000),Q(14654,100000)
    assert 0<g0<g1<c/2 and F(g0)>0>F(g1)
    hp,bp=Q(4,9),-Q(16,27)
    gd=(u*hp-(hp+u*bp*D)*g0)/(c-2*g1)
    assert 0<gd<Q(145,10000)
    Sl=(v0-b(v0)*Q(6027,10000))/(h(v0)-g0)
    Su=(v0-b(v0)*Q(6026,10000))/(h(v0)-g1)
    Sd=(1-bp*Q(6027,10000)-(hp-gd)*Sl)/(h(v0)-g1)
    V=v0+g1*Su
    Vd=1+gd*Su+g1*Sd
    assert 0<Sl<Su and 0<Sd
    assert 5*V/9+Vd/6 < Q(33,50)
    z=Q(3,32)
    q=Q(3,25)
    theta=Q(704,625)
    v=Q(269,100)
    assert z*theta==q*(1-q)
    assert Q(1,10)*Q(9,10)<z<Q(1,4)
    assert (1-1/theta)/theta<z*Q(10,9)<Q(1,4)
    assert z*theta**2<v**-2*(1-v**-2) and 0<q<v**-2<Q(1,2)
    r=1/(1-q)
    a=r/v
    B=1/(1-v*q)
    beta=1/((1-r*q)*B)
    c=(r-1)/(1-a)
    eta=Q(1,20)
    assert 0<beta<lam<1 and 0<a<Q(43,100)
    assert beta*(r-1)*(1-a)*a**2/(1+c*(1-a**2))<eta*(1-lam)
    assert beta*(r-1)*(2-a)*a**3/(1+c*(1-a**2))<eta*(1-lam)
    assert (z*B/rho)**50*(1+c*(1-eta))**17>1
    assert 1/z==Q(32,3)

    # exact values stated in the paper
    assert B == Q(2500, 1693) and 1/(1-r*q) == Q(22, 19)
    assert a == Q(1250, 2959) and beta == Q(18623, 23750) and c == Q(807, 3418)
    assert z*B/rho == Q(50625, 54176) and 1+c*(1-eta) == Q(83693, 68360)
    assert z*theta**2 == Q(46464, 390625) and v**-2 == Q(10000, 72361)
    assert z > Q(9, 100) and Q(10, 9)*z == Q(5, 48)
    assert (1-1/theta)/theta == Q(49375, 495616) < Q(5, 48)
    # H <= 17/12 < (729/589)^2 and 1/(1 - rho(1 + 2 rho)) = 729/589
    assert H <= Q(17, 12) < Q(729, 589)**2 and 1/(1-rho*(1+2*rho)) == Q(729, 589)
    assert gd < Q(145, 10000)


check_upper()
check_lower()
print("OK")
