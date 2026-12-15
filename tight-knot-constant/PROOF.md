# An upper bound $`C_{22a}<8.568893`$ for the tight knot constant

14 December 2026

## 1 Result

As in [entry 22a of Tao's table of optimization constants](https://teorth.github.io/optimizationproblems/constants/22a.html), $`C(K)`$ is the minimal crossing number of the knot type $`K`$, and $`\tau(\gamma)`$ is the infimum of the circumradii of triples of distinct points of the curve, the radius being infinite for collinear points. Write $`L(K)=\inf_{\gamma\in K}\mathrm{Len}(\gamma)/\tau(\gamma)`$.

**Theorem.** There is a sequence of smooth single-component closed-braid knots $`\gamma_j`$, of knot types $`K_j`$, such that $`\tau(\gamma_j)\ge1`$, $`C(K_j)\to\infty`$, and

```math
\limsup_j\frac{\mathrm{Len}(\gamma_j)}{C(K_j)^{3/4}}<8.568893 .
```

Hence the best constant for which $`L(K)\ge C_{22a} C(K)^{3/4}`$ holds in general is strictly smaller than $`8.568893`$. The same upper bound holds when finite links are allowed.

[Theorem 1.2 and Section 4 of Varlamov's upper-bound paper](https://github.com/ArseniyVarlamov/ropelength-crossing-number/blob/817c17b6315bcdbc3581b2393d90df6aad8f27cf/v2026-upper-85859/preprint/main.pdf) give the quotient of volume and helicity and the record $`8.5859`$. Here the square of the flux is expressed in the square-root radius and a normalized height, so that the outer boundary varies independently. Near the axis the flux is adjusted by a radial factor, and at the outer edge the toroidal component is allowed to tend to zero. The closure of the resulting meridional domain touches the axis. Below we prove the realization statement we need directly; it requires neither that the domain be at positive distance from the axis nor that the level curves be star-shaped about a fixed point.

## 2 Meridional field and crossing number

Let $`D`$ be a bounded domain in the half-plane $`r>0`$ of the $`(r,z)`$ plane, and let $`\psi`$ be smooth and strictly positive in $`D`$, continuous on $`\overline D`$, with boundary value zero. Assume that it has only one critical point, which is a nondegenerate maximum, and that

```math
 b=\sqrt{1-|\nabla\psi|^2/r^2}>0\qquad\text{in }D.
```

Define

```math
 V=2\pi\int_D r\,dr\,dz,\qquad H=4\pi\int_D\psi b\,dr\,dz .
```

We first prove that there is a sequence of knots of the above type for which the upper limit of $`\mathrm{Len}(\gamma_j)/C(K_j)^{3/4}`$ is at most

```math
 (2\sqrt3)^{1/2} V/H^{3/4}. \tag{1}
```

Let $`J(u,v)=(-v,u)`$. Use the azimuthal angle $`t`$ about the axis as time. The meridional velocity $`W=J\nabla\psi/b`$ corresponds to the spatial velocity $`(W_r,r,W_z)`$ in the orthonormal cylindrical frame; its modulus is $`r/b`$ and its unit tangent is

```math
 \mathbf B=(-\psi_z/r,b,\psi_r/r).
```

For $`0<\epsilon<\max\psi/2`$, first use only the closed annulus $`E=\{\epsilon\le\psi\le\max\psi-\epsilon\}`$. Near the maximum the high level curves are single circle-like curves; this follows from the negative definite Hessian and the uniqueness of the maximum. Flowing along $`\nabla\psi/|\nabla\psi|^2`$ between any two regular level curves, the band traversed is compactly contained in $`D`$, so the flow gives a diffeomorphism. Hence every regular level curve is a single circle, and starting points can be chosen smoothly.

Write $`\mathcal T(c)=\oint_{\psi=c} b\,d\ell/|\nabla\psi|`$. Define $`q=(r,z)`$ by flowing from the starting point along $`W`$ for time $`\theta\mathcal T(c)`$, where $`\theta\in\mathbb R/\mathbb Z`$. Put $`da=\mathcal T(c)\,dc`$ and $`x=(a,\theta)`$. From $`\nabla\psi\cdot\partial_c q=1`$ and $`\partial_\theta q=\mathcal T(c) W`$,

```math
 b(q)|\det Dq|=1,\qquad \dot x=(0,\omega(a)),\quad \omega(a)=1/\mathcal T(c(a)).
```

The coordinates can be extended slightly beyond both ends of $`E`$. Embed meridional vectors in the corresponding half-plane in space, and let $`\Pi_x`$ be the orthogonal projection onto $`\mathbf B(q(x))^\perp`$. Take the symmetric positive definite matrix $`A_x`$ with

```math
 |A_x u|=|\Pi_x Dq(x)u|.
```

It is the positive definite square root of the matrix of the quadratic form on the right. The projection has area factor $`b`$, so $`\det A_x=1`$. On this compact annulus it is smooth, and there is $`0< m\le1`$ with $`m|u|\le |A_xu|\le m^{-1}|u|`$.

### 2.1 Motion in a square

Below, the transverse coordinates are magnified by the factor $`R=MN`$. First fix $`0<\delta<1/10`$ and put $`d_*=2+6\delta`$; then fix the block side $`l`$; take the square side $`M`$ sufficiently large; and finally let the integer $`N\to\infty`$. Every magnified square $`S=[-M/2,M/2]^2`$ uses the same number $`p`$ of points. The construction below gives

```math
 \lim_{l\to\infty}\lim_{M\to\infty}p/M^2=2/(\sqrt3\,d_*^2). \tag{2}
```

Write $`S_j`$ for the square obtained by moving each side of $`S`$ inward by $`j\lambda`$, where $`\lambda=100/m`$. For a center $`x`$, take, in a fixed order, complete blocks of the axis-parallel grid $`l\mathbb Z^2`$ inside $`A_x S_{10}`$, the number of blocks being

```math
 k=\left\lfloor (M-20\lambda-2\sqrt2\,l/m)^2/l^2\right\rfloor .
```

Here $`M>20\lambda+2\sqrt2\,l/m`$. Indeed, move each side of $`S_{10}`$ inward by a further $`\sqrt2\,l/m`$; every block met by the $`A_x`$-image of the resulting square lies in $`A_x S_{10}`$, because the preimage of each block has diameter at most $`\sqrt2\,l/m`$. Moreover $`\det A_x=1`$, so dividing the area by $`l^2`$ gives the required lower bound. In the part of each chosen block at distance at least 10 from its four sides, place the same horizontally arranged triangular lattice with spacing $`d_*`$. One block has $`2l^2/(\sqrt3\,d_*^2)+O(l)`$ points. Map the points back into $`S`$ by $`A_x^{-1}`$. In addition, place one active point in the lower left corner of $`S_2`$. This gives the prescribed point set $`P_x`$, which satisfies (2). Distances to the sides of a square below are always measured in the original coordinates of $`S`$.

We describe two kinds of moves. The first changes $`P_x`$ into $`P_{x'}`$, where $`x,x'`$ are close enough. Temporarily align the block points of the final state with the grid of the initial state by $`A_x^{-1}A_{x'}`$, leaving the active point unchanged. Take $`x,x'`$ so close that this displacement is less than $`m\delta/10`$ on the whole square; then all aligned complete blocks lie in $`S_9`$. In the $`A_x`$ plane the two point sets occupy the same number of blocks of the same grid. The blocks common to both stay put, and the surplus blocks are moved one by one into the missing empty blocks. Only one point moves at a time: it leaves vertically upward from the highest remaining row, travels along grid lines to the upper edge of the target block, and enters vertically, the bottom row being filled first. While a point leaves vertically, its distances to the points of the same row and of the rows below do not decrease; for entering, reverse this argument. A point on a grid line is at distance at least 10 from the points of other blocks. To join two grid-line segments, extend each along its line to $`A_x\partial S_6`$ and travel along this boundary. Convexity keeps the extensions inside $`A_x S_6`$, and along this boundary the distance to every block is at least $`3m\lambda`$. Finally undo the alignment along straight lines. In every stage the spacing in the frozen $`A_x`$ metric is at least $`2+5\delta`$.

The second kind swaps the active point of $`P_x`$ with any prescribed point. Along the middle part of the upper side of $`\partial S_3`$, reserve a row of temporary positions with spacing $`\lambda`$, enough to park a whole block and the active point; this is possible because $`l`$ is fixed while $`M`$ may be arbitrarily large. Move the active point and the block containing the prescribed point to the temporary positions, one point at a time, and then put them back in the reverse order, exchanging the identities of the prescribed point and the active point. Entering and leaving blocks, and the paths to $`\partial S_6`$, are as above; travel along $`\partial S_6`$ to the point directly below each temporary position, and go in and out vertically. The active point is joined to $`\partial S_6`$ along the diagonal from the lower left corner. The temporary positions are far from the corners, so apart from the point currently going in or out, the parking and passing spacings are at least $`\lambda`$ in the original coordinates. Hence these moves have the same spacing guarantee. Both kinds of move can be made of straight segments, each traversed with a smooth increasing parametrization whose derivatives of all orders vanish at the endpoints. Once a positive duration is given for the segments, the number of segments and the displacements are bounded in terms of the fixed parameters only, so the first two time derivatives are uniformly controlled.

### 2.2 Closing up, and a single component

Tile the $`(a,\theta)`$ cylinder by squares of side $`1/N`$, with $`N`$ squares in each row in the $`\theta`$ direction; the part at the end in the $`a`$ direction that does not fill a whole row is not used. Let $`a_i`$ be the first coordinate of the centers of row $`i`$. Take integers $`k_i`$ with $`|k_i-2\pi N\omega(a_i)|\le1/2`$, and translate the whole row in $`\theta`$ with speed $`\omega_i=k_i/(2\pi N)`$. Then after one full turn every row has moved by a whole number of squares, at every time the rows are still tiled, and the speed difference of adjacent rows in magnified coordinates is uniformly bounded,

```math
 R|\omega_i-\omega_{i+1}|\le M(\|\omega'\|_\infty+1/(2\pi)).
```

In each square, place the points in magnified coordinates with the moving center $`x_c(t)`$ as origin. Take a sufficiently fine partition $`0=t_0< t_1<\cdots< t_J=2\pi`$; at the partition points take the prescribed point sets of the corresponding centers, and in between make moves of the first kind. In the first interval reserve $`0<\eta< t_1/2`$: on $`[0,\eta]`$ keep $`P_{x_c(0)}`$ fixed relative to the center, and only on $`[\eta,t_1]`$ move it to $`P_{x_c(t_1)}`$. Since $`M`$ is fixed and the speeds are uniformly bounded, the changes of metric within each interval can be made to cause a norm error less than $`\delta`$ on vectors of length at most $`2M`$, with the alignment requirement satisfied. Every point is at distance at least $`2\lambda`$ from the boundary of its own square. The final point set coincides with the initial one, the relative velocities and all higher derivatives vanish at the seam, and the centers in one row have the same speed. This gives a smooth closed braid, and matching the endpoints gives a permutation $`\sigma`$ of the set of initial positions.

To assemble a single knot, join in each square the active point to every other point by an edge, and join by an edge the active points of squares sharing a side. This is a connected graph. Contract every cycle of $`\sigma`$ to a vertex, take a spanning tree of the quotient graph, and for each tree edge take one original edge. Let each of these original edges perform one transposition, placed in $`[0,\eta]`$. Multiplied with $`\sigma`$ in any order, they give a single cycle. Indeed, in the forest formed by the edges already multiplied, each connected component corresponds to one cycle, and the next tree edge only merges two different cycles. Within a square, the positions can be handled one at a time by moves of the second kind, different squares in parallel. The edges between squares can be colored with at most seven colors so that edges sharing a vertex have different colors, since the degree is at most four; greedy coloring edge by edge suffices. The colors are processed in turn, and square pairs of the same color are disjoint. The number of time intervals needed does not depend on $`N`$.

Concretely, freeze a pair of squares sharing a side among the initial squares. The two active points each travel along $`\partial S_2`$ of their own square to the inner position corresponding to the midpoint of the common side. The two points are then at distance $`4\lambda`$, on either side of the midpoint of the common side; they make a rigid half turn about this midpoint, and then return along each other's paths. The disk of rotation is at distance at least $`2\lambda`$ from the other sides of the two squares, and at least $`8\lambda`$ from the block points. The whole swap stays at distance at least $`2\lambda`$ from the outer boundary of the square pair; at the seam of the cylinder, use adjacent lifted coordinates. For moving squares, add to every swap trajectory the center translation of the departure square, and during the half turn interpolate smoothly to the center translation of the arrival square, the interpolation being flat at both ends. In the comoving coordinates of any square, the extra error relative to the frozen template is at most $`R|\omega_i-\omega_{i'}|\eta`$. One can take $`\eta>0`$ uniformly so that this quantity is less than $`\lambda/10`$ and the metric error requirement above still holds. Hence, within their respective rows, the swapping points keep a margin greater than $`\lambda`$ in original coordinates from the outside of the square pair and from all other points. Specifically, near the common side, the points crossing between rows are at distance at least $`M/2-3\lambda`$ from both ends of the common side, and the tangential offset of the two rows is less than $`\lambda/10`$. The motions of different square pairs do not collide. The first two derivatives of each segment relative to the center of its square remain uniformly bounded. The permutation so constructed is exactly the transpositions followed by $`\sigma`$.

In summary, the resulting $`n`$-strand closed braid has only one component. Let $`x_j(t)`$ denote the unmagnified coordinates of the strands, and $`q_j=q(x_j)`$. In the bounds $`O(1)`$ below, the constants may depend on the fixed annulus and on $`\delta,l,M`$, but not on $`N,t,j`$. On each motion segment, take the center of the departure square of that segment and write $`x_j=x_c+R^{-1}u_j`$. The construction above gives $`|u_j|+|\dot u_j|+|\ddot u_j|=O(1)`$, also for the interpolation across rows, because the magnified speeds of the two rows differ only by $`O(1)`$. From $`|\omega_i-\omega(a_i)|\le1/(4\pi N)`$ and since $`M`$ is fixed,

```math
 \dot q_j=W(q_j)+O(R^{-1}),\qquad \ddot q_j=O(1). \tag{3}
```

For different strands at the same $`t`$, if $`|q_j-q_k|=O(1/R)`$, then in local coordinates $`|x_j-x_k|=O(1/R)`$, and

```math
 R|A_{x_j}(x_k-x_j)|\ge 2+2\delta \tag{4}
```

holds uniformly for sufficiently large $`N`$. Within a square this spacing is guaranteed by the estimate in the frozen metric and the small change of metric within a segment, and moving the center to $`x_j`$ adds only an error $`O(1/R)`$. Between squares it is guaranteed by the margins, and during swaps between squares by the spacing of square pairs just described and $`m\lambda=100`$. The inverse of the coordinate map is locally uniformly smooth on the compact annulus, so nearby points can use the same local lift.

### 2.3 Thickness in space

Write the $`j`$-th strand as

```math
 \Gamma_j(t)=R(r_j(t)\cos t,r_j(t)\sin t,z_j(t)).
```

By (3), $`\dot\Gamma_j=R(r_j/b(q_j))\mathbf B_j+O(1)`$, where $`\mathbf B_j`$ is expressed in the frame rotated to that point. The speed lies between two positive constants times $`R`$, the second derivative is $`O(R)`$, and the curvature is $`O(1/R)`$.

Suppose two points in space are at distance less than 2. Since $`r`$ has a positive lower bound on $`E`$, their two times are at circular distance $`O(1/R)`$. Continue along the strand of the second point up to the time $`t`$ of the first point, continuing across the seam by the matching of the closed braid. The two points are then at spatial distance $`O(1)`$. If the continuation reaches another strand $`k\ne j`$, project onto the plane $`\mathbf B_j^\perp`$ orthogonal to the field direction at the first point. By Taylor's formula and (4), the projection of the difference vector at the same time has length at least $`2+2\delta-O(1/R)`$, while the continuation changes the projection only by $`O(1/R)`$. The reason is that along the whole segment the position is within $`O(1)`$ of the first point, the unit field direction differs by $`O(1/R)`$, and by (3) the projected velocity is $`O(1)`$. This contradicts the original distance being less than 2.

If three points have circumradius less than 1, then each pair is at distance less than 2, so the three points lie on one short arc of uniformly bounded length. Let $`s`$ be the arc length between the two outermost points along the arc, and let $`\kappa_R=O(1/R)`$ be an upper bound for the curvature. Tangents along the arc make angles at most $`\kappa_R s`$ with each other, the chord between the outer ends has length at least $`s/2`$, and each of the two chords, oriented along the arc, makes an angle at most $`\kappa_R s`$ with the tangent at the middle point. The sine of the angle at the middle vertex is at most $`2\kappa_R s`$. The law of sines gives radius at least $`1/(8\kappa_R)`$, and the radius is infinite in the collinear case. This proves that the thickness is at least 1 for sufficiently large $`N`$.

### 2.4 Braid index and the limit

Write $`\rho=p/M^2`$ and $`V_E=2\pi\int_E r\,dr\,dz`$. Normally each square has a fixed number of points; during a swap of a square pair the points are counted by the departure square of that swap, so again each square has $`p`$ points, and each point is within $`O(1/R)`$ of its assigned center. The centers of each row stay equally spaced in the angular direction, so, uniformly in $`t`$, there is the Riemann-sum limit

```math
 R^{-2}\sum_j\delta_{q_j(t)}\ \longrightarrow\ \rho\, b(q)\,dr\,dz\big|_E .
```

Here each square has area $`1/N^2`$, and the untiled band at the end has width less than $`1/N`$. By (3), $`n=O(R^2)`$ and $`\mathrm{Len}(\Gamma)/R^3\to\rho V_E`$.

With a convention for one overall sign, the signed crossing number $`e`$ of the closed braid is

```math
 e=\frac1\pi\int_0^{2\pi}\sum_{j< k}
 \frac{\det(q_j-q_k,\dot q_j-\dot q_k)}{|q_j-q_k|^2}\,dt . \tag{5}
```

Indeed, a transverse crossing in the projection along the axis occurs when two strands have equal radius. At that moment the argument of the meridional difference vector passes through $`\pi/2\bmod\pi`$, and the direction of passage is determined by the derivative of the difference of radii and by the difference of heights; this is exactly the sign of the crossing, up to one global sign. When the changes of argument of all pairs are added, the endpoint remainders modulo $`\pi`$ cancel, because the sets of unordered pairs at the two ends are the same. In non-generic position, make an arbitrarily small piecewise-linear general-position perturbation of the meridional paths, keeping the matching between beginning and end and avoiding collisions, and then smooth it. The winding number about zero, along the closed path, of the product of the squares of the difference vectors viewed as complex numbers is exactly the right-hand side; the perturbation changes neither this number nor the knot type of the closed braid.

On the fixed annulus $`E`$, $`W`$ is smooth, and different strands at the same time are at meridional distance at least $`2/R`$, so by (3) each summand in (5) is uniformly bounded. Each point has at most $`O((1+R\alpha)^2)`$ points within distance $`\alpha`$, because disks of radius $`1/R`$ do not overlap. First remove an $`\alpha`$-neighbourhood of the diagonal, use Riemann sums and (3), and then let $`\alpha\downarrow0`$, to get

```math
 \frac{|e|}{R^4}\longrightarrow \rho^2 |I_E|,\qquad
 I_E=\iint_{E^2}b(x)b(y)\frac{\det(x-y,W(x)-W(y))}{|x-y|^2}\,dx\,dy .
```

Here $`x,y`$ stand for points of the meridional plane. The factor $`1/2`$ for unordered pairs, the $`1/\pi`$ in (5) and the time length $`2\pi`$ cancel exactly.

On the whole domain, by $`bW=J\nabla\psi`$ and $`b\le1`$, the absolute value of the integrand is at most $`2\sup_D|\nabla\psi|/|x-y|`$, which is integrable. Letting $`\epsilon\downarrow0`$, by symmetry and $`\det(u,Jv)=u\cdot v`$,

```math
 I_E\longrightarrow I_D
 =2\int_D b(y)\int_D \frac{(x-y)\cdot\nabla\psi(x)}{|x-y|^2}\,dx\,dy
 =-4\pi\int_D b\psi=-H .
```

The last step extends $`\psi`$ by zero outside the domain. It is a Lipschitz function on every line, because its gradient is bounded on the segments inside the domain and it vanishes off the domain. Integrate along each ray from $`y`$: the Jacobian of polar coordinates cancels the remaining radial factor of the denominator, and the integral of the radial derivative is $`-\psi(y)`$.

[Formula (1.6) in Corollary 1.D of Shumakovitch](https://arxiv.org/pdf/math/0411643#page=2) gives $`2g_4\ge e-n+1`$ for a single-component $`n`$-strand closed braid. If needed, take the mirror image, which leaves the crossing number unchanged and changes the sign of $`e`$. Smoothing a minimal crossing diagram in the oriented way, capping the resulting circles with disks and attaching bands at the crossings gives a surface whose Euler characteristic is the number of circles minus $`C`$, so $`2g_4\le 2g\le C`$. Therefore

```math
 C(K)\ge |e|-n+1.
```

For sufficiently small $`\epsilon`$ we have $`I_E\ne0`$, so $`C(K)\to\infty`$, and the upper limit of the ratio is at most $`\rho^{-1/2} V_E/|I_E|^{3/4}`$. Letting $`N,M,l`$ tend to infinity and $`\delta,\epsilon`$ tend to zero, in this order, and using (2) and $`V_E\to V`$, we get (1). To obtain the required single sequence, choose the outer parameters successively so that the bound tends to (1), and then take $`N`$ so large that the thickness is at least 1, the crossing number tends to infinity, and the ratio satisfies the corresponding upper-limit bound plus an error tending to zero.

## 3 Free boundary and the square of the flux

Let $`u=\sqrt r`$, $`h=r(1-r)`$, $`q=u(1-r)`$. Take the meridional domain and the normalized height

```math
 D=\{0< r<1,\ |z|<\sqrt h\,G(u)\},\qquad s=\frac z{\sqrt h\,G(u)},\qquad w=s^2,\qquad t=1-w .
```

Two polynomials, $`G(u)`$ and $`Y(u,w)`$, control the outer boundary and the interior flux respectively. Define

```math
 \begin{split}
 p&=(1-r)(1+w)^2/4+r+hY,\qquad
 \lambda=1-\tfrac1{250}(1-u)^{23}(1+23u),\\ 
 \psi&=\lambda r h t\sqrt p .
 \end{split}                                                    \tag{6}
```

Here $`249/250\le\lambda\le1`$, because $`(1-u)^{23}(1+23u)`$ decreases monotonically from 1 to 0. Near the axis the factor $`\lambda`$ reduces the flux, while at the outer radius it leaves a number of derivatives of the flux unchanged.

Write $`T_i^*(x)=T_i(2x-1)`$, where $`T_0=1`$, $`T_1(x)=x`$, $`T_{i+1}=2xT_i-T_{i-1}`$. Take $`d=10^{11}`$ and

```math
 dG=\sum_{i=0}^{14}g_i T_i^*(u),\qquad
 dY=\sum_{i=0}^{16}\sum_{j=0}^7 y_{ij} T_i^*(u)T_j^*(w).
```

The vector $`g`$ and the rows of the matrix $`y`$ are as follows, the same as in [pressure_data.py](pressure_data.py).

~~~text
181950514764 -137309384308 95776749741 -57842738521 29388914298 -11124089577 790136290 3812186215 -5154369502 4627497289 -3520881093 2238402715 -1258783408 525731507 -169482032

-9870459422313 -17709504603143 -12282250100454 -5884185930246 -1731801161899 -78934913904 216697141293 117046529942
20691973862916 36426274567039 24940457918557 11833586806756 3460499178370 151156444523 -435732910749 -233473080612
-22277790482158 -39042683291747 -25866125933841 -11979976543190 -3448127574105 -136786567268 438936159816 230360535600
23619158413684 40830538812877 26486180590708 12010549834099 3409622585313 127187529398 -434867136083 -223387518761
-23490277518254 -40463559188055 -25875500586892 -11648296430773 -3313710685917 -136748735634 413496051537 210081828983
21594919825364 37099244537502 23660098579453 10707993555804 3116918806379 168915248690 -369109922959 -189534744909
-18236887666225 -31320874767755 -20005868635866 -9193614720786 -2790378111004 -213859879207 301981459391 161720205281
14102883371095 24235559699914 15559701827406 7295857687180 2337552828903 250028493322 -220954262004 -128806196505
-9994896893238 -17177059679583 -11086131847294 -5315334302853 -1809080659213 -257971664956 140162823938 94086204653
6453007696126 11096917132565 7204109970090 3534453298145 1280049963557 231014673943 -74403421163 -62207976776
-3784614288975 -6503050016873 -4243457246393 -2132038213251 -822559124355 -179182715010 31363245032 36965306851
1981805036749 3406235213732 2239160600552 1157148316607 476556486637 120081625048 -9974414676 -20118147573
-913762111822 -1568049493515 -1039963876231 -557252793891 -247301611620 -69623567757 2548992562 10448433669
353939307022 607665526754 410085393680 232332174611 112975027440 34640972956 -1156970558 -5412125799
-110571822452 -188860347251 -130233086101 -80008777110 -44024289428 -14600599135 882178570 2656571768
23920611039 40558731783 29083888383 20516657227 13331609981 4844374881 -475540604 -1067727048
-3019032430 -4887767841 -3682177843 -3168477593 -2591086722 -1054223031 120721372 263061920
~~~

Define

```math
\begin{aligned}
 B&=p-\tfrac12t p_w,\qquad L=(1-2r)G+qG',\\ 
 U&=\lambda\big((2-3r)p+q p_u/4\big)+q p\lambda'/2,\qquad
 X=GtU+\lambda Lw B,\\ 
 K&=G^2p-X^2-4hw(\lambda B)^2,\qquad E=\frac{1+u}{1-u}K .
\end{aligned}
```

When $`u=1`$ we have $`p=B=1`$, $`U=-1`$, $`L=X=-G`$, so $`E`$ is a polynomial. These $`K,E`$ are used only in this section and the next. Since $`h\,\partial_r w=-wL/G`$ (at fixed physical height $`z`$), the chain rule gives

```math
 \frac{\psi_r}r=\frac{X}{G\sqrt p},\qquad
 \frac{\psi_z}r=-\frac{2\sqrt h\,s\lambda B}{G\sqrt p},\qquad
 b=\frac{\sqrt K}{G\sqrt p}.
```

Using $`dr=2u\,du`$ and the symmetry in $`s`$, and writing $`W(u)=u^6(1-u)^2(1+u)\lambda(u)`$, we get

```math
 V=8\pi\int_0^1 u^4\sqrt{1-u^2}\,G\,du,\qquad
 H=16\pi\int_0^1\int_0^1 W(u)(1-s^2)\sqrt{E(u,s^2)}\,du\,ds.       \tag{7}
```

Here $`u^6(1-u^2)^{3/2}\sqrt K=u^6(1-u)^2(1+u)\sqrt E`$. The square-root factor of the flux cancels against the denominator of $`b`$, so the integrand of the helicity contains only one square root of a polynomial.

## 4 Certificate

[certificate.py](certificate.py) checks the global constraints with integer polynomials, and computes rigorous enclosures of the polynomial integrals in ball arithmetic. Run the following command in this directory.

~~~sh
uv run --no-project --python 3.13 --with python-flint==0.9.0 python certificate.py
~~~

### 4.1 Global constraints and level curves

For a monomial $`x^j`$, its $`i`$-th Bernstein coefficient of degree $`n`$ is $`\binom ij/\binom nj`$, and zero for $`i< j`$; in two variables take tensor products. If all coefficients are positive, the function is strictly positive. The $`i`$-th coefficient on the left half interval is $`2^{-i}\sum_{j=0}^i\binom ij c_j`$; for the right half interval, reverse, take the left half, and reverse again. Only signs are needed here, so one may multiply by a positive common denominator at any time. Each polynomial is converted according to its own degree in each variable.

1. On $`[0,1]^2`$, starting separately from $`G,p,E`$, bisect in each variable whenever the coefficients are not all positive, and check recursively that they become all positive. Hence $`K>0`$ holds in $`D`$, and $`b>0`$. By (6), $`\psi`$ is smooth and positive in the domain and continuous with value zero on the whole boundary, including the points on the axis.
2. Subdivide $`B,U`$ simultaneously, and check that on each terminal box at least one of $`B>0`$, $`U>0`$, $`U<0`$ holds. If $`s\ne0`$ and $`\psi_z=0`$, then $`B=0`$ and $`U\ne0`$, so $`X=GtU\ne0`$.
3. The Bernstein coefficients of degree 46 of $`U(u,0)`$ are all positive on the left half interval, and on the right half interval they are, in order, 33 positive and 14 negative. Hence there is a unique simple zero, where the sign changes from positive to negative. Indeed, in the local coordinate $`v\in(0,1)`$ of the right half interval, substitute $`y=v/(1-v)`$; after division by the positive factor $`(1-v)^{46}y^{32}`$, the resulting function is strictly decreasing, with strictly negative derivative, from plus infinity to minus infinity. At this root $`B>0`$, so $`\psi_{zz}<0`$. The sign change of $`\psi_r/r=U/\sqrt p`$ on $`z=0`$ gives $`\psi_{rr}<0`$. Moreover $`\psi_{rz}=0`$. This verifies the condition of Section 2 that there is a unique nondegenerate maximum.

### 4.2 Lower bound for the helicity

For every real polynomial $`P(u,w)`$,

```math
 \sqrt E\ \ge\ \tfrac12(3EP^2-E^2P^6).
```

The difference of the two sides is $`\tfrac12\sqrt E\,(v-1)^2(v+2)`$, where $`v=\sqrt E P^2`$. Therefore

```math
 H\ \ge\ 8\pi\int_0^1\int_0^1 W(u)(1-w)(3EP^2-E^2P^6)\big|_{w=s^2}\,du\,ds .          \tag{8}
```

This can be used with any $`P`$; the error of $`P`$ as an approximation to $`E^{-1/4}`$ need not be estimated.

The rational coefficients of $`P`$ are specified as follows. Write

```math
 c_{ai}^{(N)}=\cos\frac{(2a+1)i\pi}{2N},\qquad
 x_a^{(N)}=\frac{1+c_{a1}^{(N)}}2,\qquad 0\le a< N.
```

Take $`n=144`$, $`m=88`$, $`Z=10^{14}`$. Let $`\alpha_0^{(n)}=1`$, let $`\alpha_i^{(n)}=2`$ for $`1\le i\le n/2`$, and for $`n/2< i< n`$ put $`y=2i/n-1`$ and

```math
 \alpha_i^{(n)}=2(1-y)^4(1+4y+10y^2+20y^3).
```

The same definition is used for $`m`$. Take

```math
 \begin{split}
 a_{ij}&=\left\lfloor\frac12+\frac{Z\,\alpha_i^{(n)}\alpha_j^{(m)}}{4nm}
 \sum_{a=0}^{2n-1}\sum_{b=0}^{2m-1} c_{ai}^{(2n)}c_{bj}^{(2m)}
 E(x_a^{(2n)},x_b^{(2m)})^{-1/4}\right\rfloor,\\ 
 P&=\frac1Z\sum_{i=0}^{n-1}\sum_{j=0}^{m-1}a_{ij}T_i^*(u)T_j^*(w).
 \end{split}                                                     \tag{9}
```

### 4.3 Exact polynomial integrals

The moments $`J_i=\int_0^1 u^i\sqrt{1-u^2}\,du`$ used for the radial volume satisfy $`J_0=\pi/4`$, $`J_1=1/3`$, $`J_i=(i-1)J_{i-2}/(i+2)`$, by integration by parts. To compute (8), expand $`x^j`$ using $`x=(1+\cos\theta)/2`$:

```math
 x^j=\sum_{i=0}^j\frac{(2-\mathbf1_{i=0})\binom{2j}{j+i}}{4^j}T_i^*(x).
```

Let $`\ell_i=0`$ for odd $`i`$ and $`\ell_i=1/(1-i^2)`$ for even $`i`$. The same substitution gives $`\int_0^1 T_i^*(u)\,du=\ell_i`$, and $`T_i(2s^2-1)=T_{2i}(s)`$, so $`\int_0^1 T_i^*(s^2)\,ds=\ell_{2i}`$.

If a polynomial has degree less than $`N`$, summing its values at the $`x_a^{(N)}`$ with the weights

```math
 \omega_a^{(N,k)}=\frac1N\sum_{i=0}^{N-1}
 (2-\mathbf1_{i=0})\,\ell_{ki}\, c_{ai}^{(N)}
```

gives, for $`k=1`$, its integral in $`u`$, and for $`k=2`$, its integral in $`s`$ after the substitution $`w=s^2`$. Indeed, the cosine sum $`\sum_a c_{ai}^{(N)}`$ vanishes for $`1\le i<2N`$, by the geometric series. Product-to-sum formulas show that the columns of the matrix $`(c_{ai}^{(N)})_{0\le a,i< N}`$ are orthogonal, the first with squared norm $`N`$ and the others with squared norm $`N/2`$. So the weights give the exact moments above for every basis function.

$`E`$ has degrees $`(120,16)`$ in the two variables, and $`W`$ has degree 33. In (8), take the numbers of nodes in the two directions to be

```math
 N_u=2\cdot120+6(n-1)+33+1=1132,\qquad
 N_w=2\cdot16+6(m-1)+2=556 .
```

Both are strictly larger than the degree of the integrand polynomial in the corresponding variable, so the tensor-product sum is exact. The certificate evaluates with Arb intervals at 144-bit precision, and checks that each floor in (9) determines a unique integer. The volume formula in (7) and the helicity lower bound (8) give, respectively,

```math
 V<\frac{2618868429967}{10^{12}}=:V_+,\qquad
 H>\frac{471316243586}{10^{12}}=:H_- .
```

Cross-multiplying integers gives

```math
 12 V_+^4 < \left(\frac{8568893}{10^6}\right)^4 H_-^3 .
```

The theorem follows from (1). $`\square`$
