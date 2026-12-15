# A lower bound for the no-three-in-line constant (Tao 98a)

14 December 2026

## 1　Result and the theorem used

Let $F(n)$ be the largest number of points that can be chosen from $\{1,\ldots,n\}^2$ with no three on a line. For [Tao's table, 98a](https://teorth.github.io/optimizationproblems/constants/98a.html),

$$
\boxed{\displaystyle C_{98}=\liminf_{n\to\infty}\frac{F(n)}n
\ \ge\ \frac{2312118711540664051}{1474560000000000000}
\ >\ 1.5680058536.}
$$

In particular $F(n)\ge\lceil1.5680058536n\rceil$ for every sufficiently large integer $n$. This is a computer-assisted lower bound. The fraction strictly exceeds the [claim for the table of order 96](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/refinement.md), $963379857023021/614400000000000$. Below we need only the integer data of that table and its recomputable integer certificate. The appendix proves the passage from the certificate to the continuous inequality.

Work on the shifted grid $\{0,\ldots,n-1\}^2$. We use [Prellberg, A discrete wavefront construction for the no-three-in-line problem, Theorem 2](https://arxiv.org/pdf/2612.12629v1#page=2). Assign to each point $i$ a nonnegative mass $m_i$, discard the points of mass zero, and fix a total order $\prec$ in advance. Write

```math
A_\ell=\sum_{i\in\ell}m_i,\qquad
R_p=\sum_{\substack{i\prec j\prec p\\i,j,p\text{ collinear}}}m_im_j.
```

If $\max m_i=O(1/n)$, and there is a fixed $0<\varepsilon<1/4$ such that for all sufficiently large $n$ every line has $A_\ell\le 2-\varepsilon$ and every retained point has $R_p\le(1-2\varepsilon)\log n$, the theorem gives a random set with no three collinear points whose expected size is $\sum_i m_i-o(n)$. Below we verify both uniform estimates.

The core of the construction is to keep one rectangle until the end. Inside the rectangle, the four coordinate parity classes form six half-boards, one for each pair of classes. Every lattice point makes a single common choice, so it is selected or rejected alike in all three half-boards containing it. Every primitive lattice line uses only one half-board. We use this fact to compute the costs of the two passes separately, keeping in particular the cross terms between the parts of a line inside and outside the rectangle.

## 2　Masses and order

Let $k=96$, $D=64$, $U=10^5$, $\lambda=100000073/10^8$. Write $p=((i+1/2)/n,(j+1/2)/n)$ for the position in the unit square of the lattice point $(i,j)$. Each height below, divided by $n$, is the mass of the lattice point.

The only external data is the pinned version of [v96.dat](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/v96.dat). Its first integer is $k$, followed by the $k^2$ height integers $h_{ij}$ and the $(k+1)^2$ time integers $T_{ij}$, each listed with the first index outer and the second inner, indices starting from zero. Let $\rho=h_{ij}/U$ on the open cell $(i,i+1)\times(j,j+1)$, in the coordinates $(kx,ky)$. Let $\rho=0$ on all cell boundaries and outside the square. Taking the grid values $T_{ij}$ as vertex values, cut each cell into two halves along the diagonal from lower left to upper right, and interpolate affinely on each triangle to obtain $\tau$. Both tables are symmetric under exchanging the coordinates, and no triangle has constant time. The height integers sum to $1445069063$, and their maximum is $795012$.

In the square take the open rectangle $P$ given in coordinates by

$$
(kx,ky)=\left(91-\frac{u+v}{D},91-\frac{u-v}{D}\right),
\qquad 8< u<20,\quad -4< v<4.
$$

It lies in the open cell with index $(90,90)$, where $\rho=28/U$. Its two axes are orthogonal, and its area is $A=2\cdot12\cdot8/(Dk)^2=1/196608$. Let $t=(20-u)/12$, which runs from 0 to 1 along the long side of the rectangle. Define

$$
a(t)=\frac{12}{5}-\frac32t,\qquad
c(t)=\frac{11}{20}+\frac75t(1-t),\qquad
b(t)=\frac{6c(t)-a(t)}5.
$$

On $[0,1]$ we have $0<a\le12/5$ and $0<b<4/5$. The latter also follows from the rational polynomial check of Section 7. Carry out the following three steps in turn; within each step, ties are broken by the lexicographic order of the integer coordinates.

1. First take the points outside the closed rectangle $\overline P$, with height $\lambda\rho$, visited in increasing order of $\tau$.
2. In $P$, visit the points with $(i,j)\equiv(0,0)\pmod2$, with height $a(t)$, in increasing order of $t$.
3. In $P$, visit the points of the other three classes, with height $b(t)$, the three classes together in increasing order of $t$.

Points on $\partial P$ have height zero. Every mass is less than $8/n$. When a piecewise polynomial on a fixed polygon is summed over any one of the sublattices modulo 2, the corresponding integral has coefficient $n^2/4$, with error $O(n)$. This is because only $O(n)$ small cells of side $2/n$ meet the boundaries of the pieces, and the others are handled by bounded derivatives. The average height in the rectangle is

```math
\frac14\int_0^1(a+3b)\,dt=\frac{87}{100}.
```

Therefore

```math
\sum_i m_i= n\left[
\lambda\left(\frac{1445069063}{921600000}-\frac{28A}{U}\right)
+\frac{87A}{100}\right]+O(1)
=n\,\frac{2312118711540664051}{1474560000000000000}+O(1).
\tag{1}
```

## 3　From lattice lines to the logarithmic main term

Represent undirected line directions by the four charts $e=(1,m),(1,-m),(m,1),(-m,1)$, $0<m<1$. On a chart, integrate along $p+se$, where $ds$ is the displacement in the principal coordinate. If $Y(\theta)$ is the chord integral measured in actual arc length and $y(m)$ is the chord integral on the chart, then $Y^2d\theta=y^2dm$, because the arc-length factor is $\sqrt{1+m^2}$ and the absolute value of the angle differential is $dm/(1+m^2)$. Write

```math
\mathcal N(Y)=\frac3{\pi^2}\int_0^\pi Y(\theta)^2\,d\theta.
```

Let $\gamma$ be the integer coordinates of the receiving point $p$ modulo 2. For each residue class $\sigma$, let $h_{\sigma,p}(z)$ be the height at position $z$ on that class multiplied by the indicator that the visiting step and time of that position are lexicographically no later than those of $p$; it is zero outside the domain. For nonzero $\delta\in(\mathbb Z/2\mathbb Z)^2$, define $Y_\delta$, in each real direction, as the arc-length integral of $(h_{\gamma,p}+h_{\gamma+\delta,p})/2$ along the line through $p$. This definition counts all ties within the same step in the upper bound. On a lattice line whose primitive direction is $\delta$ modulo 2, exactly these two classes alternate. We shall use

$$
R_p\le \left(\frac13\sum_{\delta\ne0}\mathcal N(Y_\delta)\right)\log n+O(1)
\tag{2}
$$

with the error uniform in $p$.

To prove this, write $m=r/q$ in any one chart, with $0<r<q$ and $(r,q)=1$. The principal-coordinate step between lattice points is $q/n$, and the two classes alternate strictly. Taking a Riemann sum with step $2q/n$ for each class separately shows that the early mass on the line is at most $y_\delta(m)/q+O(1/n)$. The intersection of the line with a fixed polygon, or with a time half-plane, consists of a uniformly bounded number of intervals or single points, and the heights on each piece and their total variation are uniformly bounded. A coincident edge can be taken as a separate piece, with its endpoints treated according to the original definition. This gives the uniform error above. The sum of $m_im_j$ over the early pairs on the line is at most half the square of the early mass. Each $q$ has $O(q)$ directions and $q\le n$, so the errors after squaring total $O(1)$. The axes and the two diagonal directions also contribute only $O(1)$.

On each chart the supremum and the total variation of $g=y_\delta^2$ are uniformly bounded. For fixed $s\in[-1,1]$ the point $p+se(m)$ runs over a segment, the pieces and the precedence conditions cut out only a bounded number of intervals, and before integration the function is a uniformly bounded polynomial of degree at most two on each of them. Integrate the bound on the variation over $s$ and use $\operatorname{Var}(y_\delta^2)\le2\|y_\delta\|_\infty\operatorname{Var}(y_\delta)$. For a fixed nonzero class $(\alpha,\beta)\bmod2$,

```math
\sum_{q\le n}\frac1{q^2}
 \sum_{\substack{0< r< q,\ (r,q)=1\\(r,q)\equiv(\alpha,\beta)\bmod2}}
 g(r/q)
=\frac{2}{\pi^2}\log n\int_0^1g(m)\,dm+O(1).
```

Indeed, without the coprimality condition, the inner sum for fixed $q\equiv\beta\pmod2$ is $(q/2)\int g+O(1)$, and restricting the parity of $q$ gives the main coefficient $1/4$. When the coprimality condition is restored by Möbius inversion, only odd common factors $d$ occur, which leave the class unchanged, and the coefficient is multiplied by $\sum_{d\ {\rm odd}}\mu(d)/d^2=8/\pi^2$. Since $\sum(1+\log d)/d^2$ converges, the error remains $O(1)$. Changing the chart only permutes the three nonzero classes. Counting the factor $1/2$ for pairs and combining the four charts gives (2). Every lattice point is tried at most once in one total order, so no independence assumption is needed between the random events of different half-boards.

## 4　Line capacity and receiving points outside the rectangle

**Line capacity.** The height $q$ of a primitive direction is the larger of the absolute values of its two coordinates. First consider, for the original table $\rho$, the full principal-coordinate chord integral divided by $q$. For height 1 the upper bound is $2398399/1200000$, and for height at least 2 one may take $8/5$. These values are recomputed by the function $\mathrm{capacity}$ of the accompanying program. Specifically, write $qY=rX+l$ in cell-width coordinates. For non-axis directions the integral is continuous and piecewise affine in $l$, and changes formula only at the integer intercepts corresponding to cell corners. For integer $l$, the principal coordinates of the intersections with all cell boundaries are multiples of $1/|r|$, so the value at the midpoint of each piece times its length gives the exact integral. The axis directions use the strip sums directly, and exchanging the coordinates is covered by symmetry. It suffices to compute up to $q=4$; the remaining heights follow from $7.95012/5<8/5$.

The axis lines through $P$ lie in the strip with index 90, whose height integers sum to $14513974$. The two kinds of diagonals through $P$ satisfy $-1\le Y-X\le1$ and $181\le X+Y\le182$ respectively, and the largest sum of height integers over the corresponding integer intercepts is $9470731$. Both sums divided by $kU$ are less than $8/5$. The projection of the rectangle onto each principal coordinate has width $20/(Dk)$. Hence, by the same Riemann-sum estimate as in Section 3, every line satisfies

```math
A_\ell\le\max\left\{\lambda\frac{2398399}{1200000},
\lambda\frac85+\frac{12}{5}\frac{20}{Dk}\right\}+O(1/n)<2
```

with a fixed positive margin.

**Outside the rectangle.** These receiving points see only a subset of the early points of the original $\tau$ order. Write $Y_p^0$ for the arc-length integral along a line of $\rho\,\mathbf1_{\tau\le\tau(p)}$ for the original table. By the continuous enclosure lemma of the appendix and the integer table below, every $p$ satisfies

```math
\int_0^\pi (Y_p^0)^2\,d\theta\le \max_{(N,V)}\frac{V}{N\,10^{12}}.
```

Here $N$ is the number of slope intervals on each chart, and $V$ is the largest integer upper bound over the triangles accepted at that level. The full replay of the six levels for the fixed table gives the following.

| $N$ | $V$ | triangles left to subdivide |
|---:|---:|---:|
| 2560 | 8422049967282687 | 496570 |
| 5120 | 16844099800291015 | 221772 |
| 10240 | 33688198666096682 | 34536 |
| 16384 | 53901104058291237 | 2379 |
| 16384 | 53901094566748863 | 154 |
| 16384 | 53881984410588252 | 0 |

The largest value of $V/(N\,10^{12})$ in the table is $K_*=8422049967282687/(2560\cdot10^{12})$. The principal-coordinate integrals of the appendix correspond to the arc-length integrals of Section 3 under the same change of variables. Multiplying by $\lambda^2$ and using $\pi>3.14159265$ gives

$$
\mathcal N(\lambda Y_p^0)
\le\frac{28073540878267091143835283146341}{28073541343385664000000000000000}
<1-10^{-8}.
\tag{3}
$$

This bound applies to all three direction classes outside the rectangle. For comparison, let $\lambda_*= \pi/\sqrt{3K_*}$; then $1.00000073<\lambda_*<1.00000074$, where the right-hand inequality is checked with the upper bounds for $\pi$ given by Machin's formula with 9 and 4 terms. This is the range of scalings guaranteed by the six upper enclosures of the table; the actual integral may be smaller. Scaling alone, even to the end of this range, gives a mass less than $1.568001446$. Below we redo the computation for receiving points inside the rectangle, since by then all outside points have already arrived.

## 5　Outside chords through the rectangle

For $p\in P$, write $Z$ for the arc-length integral of $\lambda\rho\,\mathbf1_{[0,1]^2\setminus\overline P}$ along the line through $p$. Let $H_p$ be the arc-length integral of the original table $\rho$ along the whole line, with no restriction on time. Then $0\le Z\le\lambda H_p$. The table below gives a piecewise affine upper bound $B_0(u)$ for $\mathcal N(H_p)$. Each row is interpolated linearly between its left and right values divided by $10^6$; at a common endpoint either row may be used.

| interval of $u$ | left value | right value |
|---:|---:|---:|
| $[8,10]$ | 997283 | 996928 |
| $[10,12]$ | 997053 | 997019 |
| $[12,14]$ | 997101 | 997253 |
| $[14,16]$ | 997310 | 997586 |
| $[16,18]$ | 997628 | 997989 |
| $[18,20]$ | 998020 | 998448 |

The full computation behind this table is as follows. Exchanging the original coordinates changes the sign of $v$, so only $0\le v\le4$ is needed. Each row is further split into two small rectangles by $v\in[0,2]$ and $v\in[2,4]$. For each of the four direction charts, exchange the coordinates or reflect the second coordinate to bring the slope to $m\in(0,1)$, and transform the height table in the same way. Below, coordinates are scaled by $Dk$, and the receiving point is $(X,Y)$. At each cell corner $(x,y)$ define a coefficient $C_{xy}$ by accumulating the height integers of the adjacent cells, with a plus sign at the lower-right and upper-left corners of a cell and a minus sign at its lower-left and upper-right corners. The principal-coordinate chord integral is

```math
\frac{1}{DkU\,m}\sum_{x,y}C_{xy}\big(m(x-X)+Y-y\big)_+.
\tag{4}
```

For one cell, these four terms come from subtracting the horizontal lengths of the parts of a line, rising with the abscissa, that lie above the bottom and above the top of the cell.

Write $J$ for the affine quantity in the brackets. For $C_{xy}>0$ keep the positive part. For $C_{xy}<0$, use the sign of $J$ at the centre of the current small rectangle and take, uniformly on the whole small rectangle, $C_{xy}J$ if $J>0$ at the centre and 0 otherwise. Both choices give upper bounds. The resulting sum is nonnegative and convex in the receiving point, so its square is convex as well. Interpolating with the bilinear weights of the four vertices of the small rectangle bounds the square at interior points. For each vertex, the four direction charts are integrated first and then summed. Using, at the same endpoint in $u$, one value of the table to control all vertices in $v$ gives the stated affine bound.

For a fixed vertex and chart, split at all the slopes where a positive term changes sign at the vertex or a negative term changes sign at the centre. All of them are rational. After removing $DkU$ from the denominator, the upper bound on each piece has the form $a_0+b_0/m$. Its squared integral over $[l,r]$ is

$$
a_0^2(r-l)+b_0^2(1/l-1/r)+2a_0b_0\log(r/l).
$$

When $l=0$ the program checks that $b_0=0$, so that only the first term remains. If $l>0$, let $z=(r-l)/(r+l)$; then

$$
0\le\log(r/l)-2\sum_{j=0}^3\frac{z^{2j+1}}{2j+1}
\le \frac{2z^9}{9(1-z^2)} .
$$

When the coefficient of the logarithm is positive, the upper bound for the remainder is added; when it is negative, the truncated sum is taken. The program rounds every term up before adding, then divides by $(DkU)^2$ and multiplies by $3/(3.14159265)^2$. The functions $\mathrm{corners},\mathrm{chart},\mathrm{integral},\mathrm{vertex\_bound},\mathrm{patch}$ of the accompanying program verify the table of this section entry by entry. Now let

$$
B(t)=\lambda^2 B_0(20-12t),\qquad
L=\frac{1759}{10^6},\qquad d(t)=\frac{1-B(t)-2L^2}{2L}.
\tag{5}
$$

Then $\mathcal N(Z)\le B(t)<1$, $6A/\pi^2<L^2$, and $d(t)>0$.

## 6　Half-chords in the two passes

Inside the rectangle, take the long side as the axis, and let $H,W$ be the length and the width, so that $HW=A$. For given $p$ and direction, write $E(f)$ for the arc-length integral of a height $f$ inside the rectangle on the side where $t$ decreases, and $F(f)$ for the integral on the side where $t$ increases. The only direction parallel to the isochrones is a diagonal direction, which is already accounted for in the bounded error of (2). Below, $t$ always denotes its value at the receiving point. Let $f_-(x)=f(t-x)$, $g_+(y)=g(t+y)$, and define

```math
S(f_-,t)=\int_0^t f_-(x)\frac1x\int_0^x f_-(z)\,dz\,dx,\qquad
J(f_-,g_+)=\int_0^t\int_0^{1-t}
  \frac{f_-(x)g_+(y)}{\max(x,y)}\,dy\,dx .
```

For nonnegative bounded functions,

```math
\begin{aligned}
\int_0^\pi E(f)^2\,d\theta &= 2A\,S(f_-,t),\\
\int_0^\pi F(g)^2\,d\theta &= 2A\,S(g_+,1-t),\\
\int_0^\pi E(f)F(g)\,d\theta &\le A\,J(f_-,g_+).
\end{aligned}
\tag{6}
```

To prove these, let $w_1,w_2$ be the distances from the receiving point to the two long sides, so $w_1+w_2=W$. Integrate in the signed slope $s$ relative to the long axis. The arc-length element of each half-chord is $H\sqrt{1+s^2}$ times the element of normalized axial displacement, and the angle element is $ds/(1+s^2)$. For two axial displacements $x,z$ on the same side, the allowed slopes form a set of total length $W/(H\max(x,z))$; splitting $x,z$ into two halves according to which is larger gives the first two formulas. For axial displacements $x,y$ on opposite sides, the allowed slopes form a set of total length

$$
\frac1H\left[\min\left(\frac{w_1}{x},\frac{w_2}{y}\right)
+\min\left(\frac{w_2}{x},\frac{w_1}{y}\right)\right]
\le\frac{W}{H\max(x,y)} .
$$

The sum of the two minima is at most $W/x$ and at most $W/y$. It is also a symmetric concave function of $(w_1,w_2)$, since each minimum is the lower envelope of two linear functions; averaging over the exchange of the two distances shows that its maximum is attained at $w_1=w_2=W/2$, where it equals exactly $W/\max(x,y)$. Integrating against nonnegative weights preserves the concavity and the point of maximum, which proves the third formula. At zero displacement the formulas are read in the integral sense; the kernel is integrable near the origin.

Call the visit of the even-even class the first pass, and the visit of the other three classes the second pass. In the first pass, the early chord integral inside the rectangle is $X_0=E(a)/2$ in all three direction classes. In the second pass, for a fixed nonzero receiving class, exactly one direction class has the even-even class as partner, and the other two have another nonzero class as partner. The corresponding early chords inside the rectangle, and their mean, are

$$
X_1=\frac{E(a+b)+F(a)}2,\qquad X_2=E(b),\qquad
\overline X=\frac{X_1+2X_2}3=E(c)+\frac{F(a)}6.
\tag{7}
$$

All three direction classes contain the same outside chord $Z$. In the first pass the coefficient in (2) is $\mathcal N(Z+X_0)$; in the second pass it is

```math
\mathcal N(Z)+2\langle Z,\overline X\rangle+
\frac{\mathcal N(X_1)+2\mathcal N(X_2)}3,
\qquad \langle f,g\rangle=\frac3{\pi^2}\int_0^\pi fg\,d\theta .
\tag{8}
```

In (8) the linear term uses the mean of the three chords, while the square terms keep their separate values.

By (6) with the constant function 1, $\sqrt{\mathcal N(E(1))}\le L\sqrt t$ and $\sqrt{\mathcal N(F(1))}\le L\sqrt{1-t}$. Hence

$$
\begin{aligned}
\mathcal N(X_0)&\le (36/25)L^2,\\
\mathcal N(X_1)&\le L^2\left(\tfrac85\sqrt t+\tfrac65\sqrt{1-t}\right)^2\le 4L^2,\\
\mathcal N(X_2)&\le (16/25)L^2.
\end{aligned}
$$

The pure square terms of the second pass are at most $(44/25)L^2$. The cross terms need a finer estimate. Section 7 proves

$$
\begin{aligned}
S(a_-,t)/4 &< d(t)^2,\\
S(c_-,t)+S(a_+,1-t)/36+J(c_-,a_+)/6 &< d(t)^2 .
\end{aligned}
\tag{9}
$$

By (6), this gives $\sqrt{\mathcal N(X_0)}<Ld(t)$ and $\sqrt{\mathcal N(\overline X)}<Ld(t)$. By the Cauchy–Schwarz inequality and $\mathcal N(Z)\le B(t)<1$, the cross terms of both passes are at most $2Ld(t)$. So in both passes the coefficient in (2) is at most

$$
B(t)+2Ld(t)+(44/25)L^2=1-(6/25)L^2<1.
\tag{10}
$$

## 7　Rational certificate on whole intervals

We describe in detail how the program $\mathrm{waves}$ verifies (9), so that it can be recomputed directly from the formulas. If $f(x)=\sum_i f_ix^i$, then

```math
S(f,T)=\sum_{i,j}\frac{f_if_j\,T^{i+j+1}}{(j+1)(i+j+1)}.
```

In $J$, write the longer of the two intervals as $[0,M]$ with its function $f$, and the shorter as $[0,m]$ with its function $g$, where $M=\max(t,1-t)$ and $m=\min(t,1-t)$; exchanging the integration variables does not change the value. After both polynomials are expanded, the monomial $x^iy^j$ contributes

$$
\frac{m^{i+j+1}}{i+j+1}\left(\frac1{i+1}+\frac1{j+1}\right)
+\frac{m^{j+1}}{j+1}
\begin{cases}
(M^i-m^i)/i,&i>0,\\
\log(M/m),&i=0 .
\end{cases}
$$

The first term is the integral over $[0,m]^2$, split along the diagonal into two regions, and the second term is the integral over $[m,M]\times[0,m]$. For each fixed $\eta\ge1$, use

$$
m\log(M/m)\le m(\log\eta-1)+M/\eta .
$$

This is the tangent-line bound for $\log$; for $m=0$ the left side is the limit 0. After all terms with $i=0$ are combined, the coefficient of $m\log(M/m)$ is $f(0)\int_0^1g(mz)\,dz\ge0$. So, even though some coefficients in the power basis may be negative, making this replacement throughout still gives an upper bound $J^+$ for $J$. The logarithm is bounded above by the rational number $2\sum_{i=0}^{15}z^{2i+1}/(2i+1)+2z^{33}/(33(1-z^2))$, where $z=(\eta-1)/(\eta+1)$.

For $j=0,\ldots,23$ let $t=(j+x)/24$, $0\le x\le1$. These intervals exactly refine the six pieces of Section 5 and are split at $t=1/2$. Take $h=\min(2j+1,47-2j)$ and $\eta=(48-h)/h$, which is the value of $M/m$ at the midpoint. In $\mathbb Q[x]$ the program constructs

$$
b(t),\quad 4/5-b(t),\quad d(t),\quad
d(t)^2-S(a_-,t)/4,\quad
d(t)^2-S(c_-,t)-S(a_+,1-t)/36-J^+(c_-,a_+)/6 .
$$

For each of these polynomials $\sum_{i=0}^n p_i x^i$, the program verifies

$$
\sum_{i=0}^k p_i\binom{k}{i}/\binom{n}{i}>0\qquad(0\le k\le n).
$$

These numbers are the Bernstein coefficients, since $x^i=\sum_{k\ge i}\binom{k}{i}\binom{n}{i}^{-1}\binom{n}{k}x^k(1-x)^{n-k}$. The basis functions are nonnegative and sum to 1, so every polynomial checked is strictly positive on the whole interval. This proves (9).

Combining (2), (3), (10) and the line capacities of Section 4, every inequality holds with a strict margin independent of $n$. Take $\varepsilon=10^{-9}$. When $n$ is sufficiently large, the uniform $O(1)$ term of (2) is absorbed by the remaining logarithmic term, and the $O(1/n)$ term of the line capacities is absorbed likewise. The theorem of Section 1 applies, and by (1) there is a point set of size at least $n\cdot2312118711540664051/1474560000000000000-o(n)$. Dividing by $n$ and taking the lower limit gives the result. Since the fraction is strictly larger than $1.5680058536$, the integer form in Section 1 also holds.

## 8　Verification files

The program [endpatch.py](endpatch.py) in this directory uses only the Python standard library. It checks the input and recomputes the line capacities on the whole board, the continuous enclosure of the full chords in Section 5, the rational polynomial inequalities of Section 7 and the final fraction. For the lower bound on $\pi$ it uses Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 8 and 3 terms of the alternating series. For the angular integral of the old order it uses the six integer maxima of Section 4. The new computations of this proof are rechecked by running, in this directory,

```sh
source_url='https://raw.githubusercontent.com/Alswek123/no-three-in-line-ordered-sweeps/6f3ba42d80ff699ed89c235f805bc44698fad0d1'
curl -fsSL "$source_url/v96.dat" | python3 -I -B endpatch.py
```

The six maxima of Section 4 are computed in full for the original table by [fast.cpp](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/fast.cpp) of the same commit. [Our replay](replay96.log) ends with `PASS triangles 5380940 leaves 4625529`, and its integer results agree at every level with [angular96.txt](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/angular96.txt). With the two input files of the same commit, this numerical lemma can be recomputed in a separate working directory:

```sh
source_url='https://raw.githubusercontent.com/Alswek123/no-three-in-line-ordered-sweeps/6f3ba42d80ff699ed89c235f805bc44698fad0d1'
curl -fsSL "$source_url/v96.dat" -o v96.dat
curl -fsSL "$source_url/fast.cpp" -o fast.cpp
clang++ -std=c++20 -O3 -ftrapv -pthread fast.cpp -o fast
./fast v96.dat 8 16 2560 8192
```

## Appendix　Continuous enclosure lemma for the old order

**Lemma.** Use the integer table and program parameters of Section 8. Let $V$ be the fractional upper bound over the triangles finally accepted at a level and $N$ the number of slope pieces at that level, and suppose that no unprocessed triangle remains at the end. Then every $p$ in the unit square satisfies

```math
\int_0^\pi (Y_p^0)^2\,d\theta\le\max_{\rm levels}\frac{V}{N\,10^{12}} .
\tag{11}
```

Line numbers below refer to the pinned version of [fast.cpp](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/fast.cpp) of Section 8. This lemma proves directly the inequality guaranteed by its integer operations.

### A.1　Pieces and the invariant to be proved

Temporarily use cell-width coordinates $[0,k]^2$. The level parameters of the program are $d,N$, where $d$ is unrelated to the $D$ fixed in Section 2. Cut every small square of side $1/d$ into two pieces along its diagonal from lower left to upper right. Each piece $\Delta$ lies in one triangle of the original clock, so the coordinates and the time are affine in the barycentric coordinates $\omega_i$. Lines 56 to 65 compute $X_i,Y_i,T_i$ for each vertex, that is, its cell-width coordinates and its time, each multiplied by $d$. Indeed, if the local coordinates in the original cell, multiplied by $d$, are $l,r$, then the numerators of the weights of the lower-left vertex, the upper-right vertex and the third vertex are exactly $d-\max(l,r)$, $\min(l,r)$ and $|l-r|$. Write $X,Y,T$ for the values of these three quantities interpolated with the $\omega_i$.

In the four charts, exchange the coordinates and reflect the vertical coordinate as needed to reduce to slope $s/N$. Exchanging leaves both tables unchanged. When reflecting, lines 44 to 53 and 233 reflect the cell vertices and the receiving point together, and the attached times are unchanged. Let $f_p(s/N)$ be the early principal-coordinate integral of the original order defined in Section 3 for this chart, still measured in the unit square. Let $R=8$. For each $j=1,\ldots,N-1$ write $s=j+z$, $0\le z\le1$. We prove that, at the end of line 264, the six integers $M_{i,e}$ ($e=0,1$) stored for the three vertices and the two slope endpoints satisfy

$$
RdskU f_p(s/N)\le
\sum_i\omega_i\big((1-z)M_{i,0}+zM_{i,1}\big).
\tag{12}
$$

For each fixed $p$, here and below, finitely many slopes may be ignored. Since the clock is nonconstant on every original triangle, every level set of the time is a finite union of segments and points. When integrating along a line, the part on a level set can contribute positive length only if the line contains a segment of that level set. Cell boundaries and common edges of triangles have the same property. Hence cells or triangles whose minimum time is at least $\max_i T_i/d$ can be omitted. The program checks that the clock is nonconstant, and makes this omission at lines 243 and 178. The discrete estimate on lattice lines in Section 3 still includes ties; the finitely many exceptional slopes are ignored only in the integral.

The six-point interpolation on the right of (12) is an identity for functions that are separately affine in the receiving point and in the slope. If a function is bounded by such an interpolated upper bound, then its positive part is bounded by the interpolation of the positive parts of the six endpoint bounds, by the monotonicity and convexity of the positive part. Below we construct such an upper bound for every supplying cell or triangle and then add them.

### A.2　Cells that arrive entirely early

When the largest time in a cell is at most $\min_i T_i/d$, the whole cell is taken. For these cells, combine the same signed corner coefficients $C_{xy}$ as in (4), where now $x,y$ are the integer corner coordinates without the factor $d$. The signs at lines 245 to 247 come directly from (4). Substituting $m=s/N$, the contribution of the whole cells to the left side of (12) is

$$
R\sum C_{xy}\big((dx-X)s+N(Y-dy)\big)_+.
$$

When $C_{xy}>0$, separate affinity and convexity of the positive part allow us to take the interpolation of the positive parts at the six endpoints. When $C_{xy}<0$, one may, uniformly on the whole block $\Delta\times[j,j+1]$, either take zero or drop the positive-part sign; both give upper bounds, and the choice affects only how tight the bound is.

Lines 81 to 122 carry out this sum with interval differences. At vertex $i$ write the bracket as $a_i s+b_i$. A term with positive coefficient is added at the integer endpoints $s=1,\ldots,N$: when $a_i>0$, from the first $s>-b_i/a_i$ onwards; when $a_i<0$, up to $s<b_i/(-a_i)$; and when $a_i=0$, according to $b_i$. Line 91 uses division truncated toward zero; for $b_i>0$ the lower end is clamped to 1, and for $b_i\le0$ it gives the required strict lower end. Line 92 gives the open upper end. A term with negative coefficient is added, with the same affine expression, on one contiguous range of slope intervals $l\le j<r$, and is zero elsewhere. Lines 107 to 108 first add the affine expression at the endpoint indices $l,\ldots,r-1$; lines 110 to 111 then remove it from the right end of interval $l-1$ and add it at the right end of interval $r-1$. In this way both ends of each interval use the same choice, and nothing has to be removed before the first interval. Lines 115 to 121 form prefix sums and multiply by $R$, so both the positive and the negative terms satisfy (12).

### A.3　Cells that arrive only partly early

**Slope range.** Let $x_0,y_0$ be the lower-left coordinates of the receiving small square multiplied by $d$. The displacement, multiplied by $d$, from any receiving point to the cell $(x,y)$ lies in

$$
[a,b]\times[f,g]=[dx-x_0-1,d(x+1)-x_0]\times[dy-y_0-1,d(y+1)-y_0].
$$

If $b\le0$, negate both intervals and exchange their endpoints. A necessary condition for intersection is $bs\ge fN$ and $as\le gN$. Lines 249 to 258 round a positive lower bound down, take a positive upper bound rounded down plus 1 as the open upper end, and clamp to $1\le j<N$. A negative lower bound imposes no restriction, a negative upper bound removes all positive intervals, and zero coefficients are treated separately. So the retained intervals cover all slopes that can meet the cell, omitting at most isolated endpoints.

**A pair of half-planes.** Split the cell into the two triangles of the original clock. With a real parameter $r$, write the points of the line as $((X+r)/d,(Y+rs/N)/d)$. For each triangle, the inner sides of its three edges and the condition of arriving early can all be written as

$$
(a+b s/N)r\le u(p)
$$

with $u(p)$ affine in the receiving point. For a directed edge $m\to m'$, take $(a,b)=(m'_y-m_y,m_x-m'_x)$, with the sign reversed under reflection, and right-hand side $a(dm_x-X)+b(dm_y-Y)$. If the clock gradient of the triangle is $(a,b)$ and its time at the cell vertex $q$ is $T_q$, the fourth right-hand side is $T-dT_q+a(dq_x-X)+b(dq_y-Y)$. The first two edges of each triangle are a horizontal and a vertical unit edge, so the components of the gradient are adjacent time differences multiplied by signed coordinate differences. This is exactly lines 175 to 190.

On the whole slope interval, choose one half-plane whose coefficient is strictly positive at both ends, which gives an upper bound for $r$, and one whose coefficient is strictly negative at both ends, which gives an upper bound for $-r$; for the latter only the coefficient on the left is negated, and the right side is kept. This gives two positive denominators $A_\nu+B_\nu s$, where $A_\nu=Na_\nu$ and $B_\nu=b_\nu$. The usable length along $r$ is at most

$$
\left(\frac{Nu_1}{A_1+B_1s}+\frac{Nu_2}{A_2+B_2s}\right)_+.
$$

Lines 195 to 203 choose one pair among the candidate half-planes; the inequality above holds for any usable pair. After multiplying by the positive denominators, the sign inside the positive part is that of $u_1(A_2+B_2s)+u_2(A_1+B_1s)$, which is separately affine; so if it is nonpositive at all six endpoints, the whole interval can be taken as zero. This justifies lines 216 to 222.

**Endpoint bounds.** After multiplication by $s$, each fraction becomes $\phi(s)=Nus/(A+Bs)$. At a fixed vertex,

$$
\phi''(s)=\frac{-2NuAB}{(A+Bs)^3}.
$$

Where $\phi$ is convex, take the chord through the two ends; where it is concave, take the tangent at the midpoint; when $AB=0$, the function is affine. At the endpoint $e=j,j+1$, with $h=2j+1$, the midpoint tangent has the value

$$
Nu\frac{4Ae+B h^2}{(2A+B h)^2}.
$$

Lines 131 to 174 multiply these values by $R$ and round up. For fixed $s$ the original fraction is also affine in the receiving point, so the bounds at the vertices can be interpolated with barycentric coordinates. Adding the two bounds, taking positive parts at the six endpoints and multiplying by the height integer gives the corresponding term of (12). Here $r$ is measured in units of $1/(dk)$, so the scaling agrees exactly with (12). If there is no suitable pair of half-planes, or if the total of the six endpoint estimates is too large, lines 205 to 207 and 223 to 229 use, for this triangle and the whole interval, the bound that the length in $r$ is at most $d$, which is also valid.

### A.4　Integration, rounding and coverage

For $j=0$, take directly, in each strip of width one cell in the principal coordinate, the largest height that may arrive early. The vertical displacement is at most $k/N$ cells, so every cell row that the lines meet intersects $[y_0/d-k/N,(y_0+1)/d+k/N]$. The ranges used at lines 244, 262 and 265 to 266 contain these rows. The sum over the strips of the largest height integers, divided by $kU$, rounded up to a multiple of $10^{-6}$ and squared, bounds the mean square on the first interval.

For $j\ge1$ let $Q=10^6$. Divide the two endpoint values at vertex $i$ in (12) by $RdjkU$ and $Rd(j+1)kU$ respectively, and round them up to multiples of $1/Q$; call the results $a,b$. Since $Q/U=10$, this agrees with lines 272 to 274. The endpoint bounds are nonnegative. Dividing back by the variable $s=j+z$, the bound at this vertex is

$$
a+(b-a)\frac{(j+1)z}{j+z}
=a+(b-a)\left(z+\frac{z(1-z)}{j+z}\right).
$$

The mean of its square over $0\le z\le1$ is at most

$$
\frac{a^2+ab+b^2}{3}+\frac{(b-a)_+b}{3j}.
$$

When $b\le a$, the linear interpolation can be used directly. When $b>a$, both interpolations are at most $b$, and the square increases by at most $2b(b-a)z(1-z)/j$. Line 278 rounds each of the two terms up to a multiple of $Q^{-2}$. If an endpoint value, or the total of the bounds at the three vertices, is too large, lines 274 to 281 use $8^2$ uniformly for the whole interval and all vertices; this is valid because the heights of the original table are below 8 and the total principal-coordinate width of the unit square is 1.

For fixed $s$, (12) divided by the scaling factor gives a convex combination of the three vertex bounds. By convexity of the square, the same weights apply to the squared vertex bounds. Each interval has slope width $1/N$. The maximum over the three vertices is taken only after the sum over all intervals of the four charts, so the fraction $V_\Delta$ of a triangle gives $\int_0^\pi(Y_p^0)^2d\theta\le V_\Delta/(NQ^2)$. The cap $2^{61}$ at line 281 cannot cause a false acceptance: $303964\cdot2^{61}>16384\cdot Q^3$, acceptance requires $303964 V_\Delta<NQ^3$, and all summands are nonnegative.

Lines 304 to 308 use symmetry to cover $x\le y$. Tag 0 denotes the half of a small cell below its diagonal and tag 1 the half above. Every triangle that is not accepted is passed on with $d$ doubled: the small cells at the two ends of its diagonal each take the half with the same tag, and the small cell at its remaining corner takes both halves; this is exactly the subdivision of the original triangle into four by its midpoints. Lines 342 to 343 are exactly the indices of these four pieces. Lines 350 to 353 return success only after all pieces have been processed. Hence every receiving point lies in some accepted triangle or in its mirror image, which gives (11).

### A.5　Range of the integer arithmetic

The geometric and fractional computations of the program use only integers. Rounding up over a positive denominator uses the quotient truncated toward zero plus the indicator that the remainder is positive, which is also correct for negative numerators. The ranges for this fixed input are checked below, so that the integer semantics can be checked independently in a replay. The compile command of Section 8 also enables trapping on signed overflow.

* All six levels have $d\le512,\ N\le16384$. Checked directly from the input, the four times of each original cell differ by at most $150000$. Every cell that enters the treatment of partial cells has a time interval meeting the time interval of the receiving triangle, so any two times involved differ by at most $300000$. The right-hand side of a half-plane has absolute value at most $d(300000+2k\cdot150000)<2^{34}$, and at most $d(300000+2k)<2^{28}$ when $|a|=|b|=1$. Coordinates, indices and grid products formed in ordinary 32-bit integers stay in range, and the time interpolation is promoted to 64 bits before multiplication.
* At lines 131 to 174, in the general case $|A|<2^{32}$, $|B|<2^{18}$ and $2j+1<2^{15}$; the tangent numerator, including $R$ and $u$, is below $2^{34+17+49}=2^{100}$, and the cross products and the squared denominator also fit in signed 128 bits. For the general fractions converted back to 64 bits the program checks that the absolute value is below $2^{56}$. If $AB=0$, the direct numerator is below $2^{34+17}$. If $|a|=|b|=1$, the secant numerator is below $2^{28+14+14+3}=2^{59}$. The tangent numerator without $u$ has absolute value at most $2^{48}$; the direct 64-bit multiplication is used only for $|u|\le12000$, and since the denominators are positive at both ends, $|2A+B(2j+1)|\ge3$. So every returned value has absolute value below $2^{59}$, and the twelve summands at the six endpoints total less than $2^{63}$.
* A cell arrives entirely early when the largest time at its vertices is at most a given threshold. The function $\mathrm{check\_input}$ of the program adds the cells with the same largest time together, updates the four corner coefficients, and verifies $\sum|C_{xy}|<300000000$ for every possible threshold. Reflecting or exchanging the coordinates only permutes the coefficients or changes their signs. Each corner occurs at most once in the difference sum at an endpoint and at most once in the endpoint correction, and its affine quantity has absolute value at most $2kdN$. For each triangle of a partial cell, after the width bound of line 229, each endpoint value before multiplication by the height integer is at most $3d(2N-1)R$. So the endpoint accumulators, including intermediate corrections, have absolute value at most

$$
2R\cdot300000000\cdot 2kdN
+2\cdot1445069063\cdot3d(2N-1)R
\le8894628937416400896<2^{63}.
$$

* Line 274 multiplies by 10 only when the value is at most $8\cdot10^{17}$. The numbers squared at line 278 are at most $16Q$, and a single fractional accumulation is below $2^{63}$ before the cap. The acceptance test is carried out in 128 bits. The timing and the unsigned digest play no part in the acceptance test.

Hence the six replayed maxima can be read as the rational inequalities above, and the continuous enclosure lemma is proved.
