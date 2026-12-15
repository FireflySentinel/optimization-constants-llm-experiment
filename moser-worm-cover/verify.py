"""Exact verification of both arguments in PROOF.md, Python 3.10 or later."""

from fractions import Fraction as F
from collections import Counter

import chords
import direct
from direct import Fan, require, triangle
from direct_data import parameters, directions, commands


def slope(n):
    r = F(n, 10**24)
    return 2*r/(1-r*r)


def verify():
    alpha, beta, X, minus, plus = (F(n,d) for n,d in parameters)
    require(alpha == slope(369935572053982755159273))
    require(beta == slope(56499927566924380440651))
    require(X == F(180127033,359790000))
    require(minus == F(998646336333913070409,10**21))
    require(plus == F(9987233678537167165811,10**22))
    caps = (minus,plus)
    t,e = (minus+plus)/2,(plus-minus)/2
    require(0 < beta < alpha and 0 < alpha*e < beta*t)
    require((alpha+beta)/2 < X*minus)
    low,high = (X*c/(alpha+beta) for c in caps)
    z = X*e/beta
    require((1+alpha**2)*high**2 > (1+alpha**2)*low**2 >
            (1+beta**2)*(low+z)**2 > (1+beta**2)*(high-z)**2 > 0)
    area = X**2*(t**2-alpha*e**2/beta)/(alpha+beta)
    require(area == (low*(X*t+alpha*z)+high*(X*t-alpha*z))/2)
    lower = F(257574723012771029951990,10**24)
    upper = F(257574723012772,10**15)
    previous = F(1720714251240234139260802645419051384191,
                 6674491945858000000000000000000000000000)
    require(lower < area < lower + F(1,10**24) < upper < previous <
            F(6586486847528767067,25548294529600000000))

    fan = Fan(directions)
    require((len(directions),fan.nr,fan.nl) == (123,62,58))
    require(Counter(cmd[0] for cmd in commands) == dict(A=2337,R=422,Q=607,L=3367))
    triangles = [triangle(alpha,s*beta,X) for s in (-1,1)]
    angular = []
    n = direct.prove(fan,triangles,caps,commands,angular)
    require(n == 3367)
    print(f"OK  direct prefix inequalities on {n} leaves")
    m = chords.prove(alpha,beta,X,caps,angular)
    require(m == n)
    print(f"OK  height inequalities on {m} leaves")
    print(f"area = {area}")
    print("0.257574723012771029951990 < area < 0.257574723012771029951991")


if __name__ == "__main__":
    verify()
