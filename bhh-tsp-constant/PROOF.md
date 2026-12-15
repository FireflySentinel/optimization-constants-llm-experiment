# Bounds for the Beardwood–Halton–Hammersley constant (Tao 12a)

14 December 2026

**Theorem.** Let $X_1,X_2,\ldots$ be independent uniformly distributed points in the unit square, and let $L_n$ be the length of the shortest closed Euclidean tour through the first $n$ points. The almost sure limit $\beta_2=\lim_{n\to\infty}L_n/\sqrt n$ satisfies

$$
\boxed{\displaystyle 0.66575<\beta_2<0.83422.}
$$

The bounds recorded in [Tao's table, 12a](https://teorth.github.io/optimizationproblems/constants/12a.html) are $0.6656$ [1] and $0.8342236$ [2].

A group of four points can meet, inside the group, the demand of each of its points for two short edges. If the tour must also visit at least two points outside the group, the edges inside the group have to give way to edges leading to **two distinct outside points**. Sections 1 to 5 integrate this cost over all cost thresholds for one and the same tour. Sections 6 to 8 give a construction in the other direction: re-joining the main paths of three adjacent strips alternately, in order, removes two edges crossing the same gap. The new estimates on both sides use analytic inequalities; the existing computer-assisted numerical inputs are those of Sections 1 and 6.1 respectively.

## 1　Keeping the existing split into chosen and discarded edges

Let $\Pi$ be a homogeneous Poisson process of unit intensity in the plane, $Q_s=[0,s]^2$ and $X=\Pi\cap Q_s$. Take $\kappa,c$ to be the binary double-precision numbers nearest to $0.54$ and $-0.08$ respectively, and write $\lambda=1-\kappa$, $a=-c$. We only use $0.53999<\kappa<0.54001$ and $0.07999<a<0.08001$. Let $d_3(x)$ be the distance from a point $x$ to its third nearest neighbour in the whole of $\Pi$. Define

$$
\phi_x=\kappa d_3(x)-a/2,\qquad
w_{xy}=(\phi_x+\phi_y-|x-y|)_+,\qquad
z_{xy}=(|x-y|-\phi_x-\phi_y)_+ .
$$

Here the subscript $xy$ stands for an unordered pair of points, and $(b)_+=\max(b,0)$. Let $A(x)$ be the sum of the two smallest values of $z$ from $x$ to the other points of $\Pi$, and $\tau_x$ the larger of these two values. They exist because $d_3(y)\le |x-y|+d_3(x)$, so that $z_{xy}\to\infty$ as $|x-y|\to\infty$. The surplus of a tour $H$ at $x$ is

$$
D_x(H)=\tfrac12\left(\sum_{xy\in H}z_{xy}-A(x)\right)
\ \ge\ \tfrac12\sum_{xy\in H}(z_{xy}-\tau_x)_+ . \tag{1}
$$

Both sums in (1) are over the edges incident to $x$ only. Truncating the $z$ of the two chosen edges at $\tau_x$ leaves two numbers whose sum is still at least $A(x)$, which gives (1). There is also a layered representation. If $n_x(t)$ counts all neighbours $y$ with $z_{xy}<t$, and $n_x^H(t)$ counts only those joined to $x$ by the tour, then

```math
 2D_x(H)=\int_0^\infty\big(\min\{2,n_x(t)\}-n_x^H(t)\big)\,dt .
```

This identity follows by writing the cost of each of the two edges as an integral over layers. The same tour is used at all thresholds.

Let $L(X)$ denote the length of the shortest closed tour on a finite set $X$, taken to be zero for a single point and for the empty set, and twice the distance for two points. Put $B(X)=0$ when $|X|<5$, and otherwise

```math
 B(X)=2\sum_{x\in X}\phi_x-\sum_{\{x,y\}\subset X}w_{xy}
   +\min_{H'}\sum_{\{x,y\}\subset X,\ xy\notin H'}w_{xy}
   +\tfrac12\sum_{x\in X}A(x),
```

where $H'$ ranges over the Hamiltonian cycles on $X$. Since every point has degree two and $|x-y|=\phi_x+\phi_y-w_{xy}+z_{xy}$, every tour $H$ on $|X|\ge5$ points satisfies

$$
 \ell(H)\ge B(X)+\sum_{x\in X}D_x(H). \tag{2}
$$

The known numerical bound used is

$$
 \liminf_{s\to\infty}s^{-2}\mathbb E B(X)\ \ge\ B_5(\kappa,c)\ >\ 0.66562728. \tag{3}
$$

(3) uses the lower bounds that the proof of Kır and Çetin [1] gives for the individual terms. In their [joint inequality of §8.7](https://github.com/ozgunbaris/bhh-tsp-bounds/blob/0790699/paper/bhh_bounds.tex#L2559-L2574), the sum of the triple terms, the degree term and the four-point group terms is a lower bound for the sum of $w$ over the pairs discarded by **every** tour, and its right side does not depend on the tour, so it also bounds the minimum above. Substituting it into $B(X)$ gives exactly the value on $|X|\ge5$ of the [$R_s$ of Step 1 of the proof of Theorem 8.49](https://github.com/ozgunbaris/bhh-tsp-bounds/blob/0790699/paper/bhh_bounds.tex#L2948-L2986). That proof, together with Steps 2 and 3 of the theorem it cites and its own Steps 4 to 6, shows that the lim inf of the expectation per unit area of this quantity times $\mathbf1_{\{|X|\ge5\}}$ is at least $B_5$. Their [§8.9](https://github.com/ozgunbaris/bhh-tsp-bounds/blob/0790699/paper/bhh_bounds.tex#L2992-L2999) and [supplement §S3.8](https://github.com/ozgunbaris/bhh-tsp-bounds/blob/0790699/paper/bhh_supplement.tex#L720-L753) give $B_5\ge0.66562728386664149$. Below we only add the part of (1) not yet counted.

## 2　A group of four points must use two distinct outside points

Take a four-element subset $G$ of $\Pi$ and let $B(o,r)$ be its minimum enclosing disc. The centre is unique: if two enclosing discs of equal radius had different centres, a smaller disc centred at the midpoint of the two centres would enclose the set. Write $x_i=o+r p_i$, $1\le i\le4$. Put $m_i=\max_{j\ne i}|p_i-p_j|\le2$ and define, in normalized coordinates,

$$
 C=\bigcup_{i=1}^4 B(p_i,m_i),\qquad c_G=|C|/\pi .
$$

The absolute value of a planar region denotes its area. Call $G$ closed if $o+rC$ contains no other point. Then the three nearest neighbours of each $x_i$ are exactly the other three points of the group, so distinct closed groups are disjoint. Ties between distances, degenerate discs and other events of probability zero can be ignored.

We only use closed groups with $r\le r_0=0.49$. Let $n_i$ be the second largest distance from $p_i$ to the other three points. Define

```math
 \delta_G=\min\{1/5,\ 2-\max_i n_i\},\qquad
 \delta=\delta_G\mathbf1_{\{r\le r_1\}},\qquad r_1=0.317 .
```

We first give a uniform estimate for the second smallest cost at each point:

$$
 \phi_{x_i}+\tau_{x_i}\ \le\ \lambda r(2-\delta)+a/2 . \tag{4}
$$

Indeed, $d_3(x_i)=r m_i$. For the at least two points $p_j$ with $|p_i-p_j|\le n_i$,

```math
 \phi_{x_i}+z_{x_ix_j}=\max\{\phi_{x_i},|x_i-x_j|-\phi_{x_j}\}
 \le\max\{2\kappa r-a/2,\lambda r n_i+a/2\}
```

because $m_j\ge |p_i-p_j|$. (4) follows from $(4\kappa-2+\lambda\delta)r\le a$. When $r\le r_1$ we use $(4\cdot0.54001-2+0.46001/5)r_1<0.07999$, and otherwise $(4\cdot0.54001-2)r_0<0.07999$.

Let $y=o+r\rho e$ be an outside point, $|e|=1$. Order the four numbers $p_i\cdot e$ decreasingly as $h_1\ge h_2\ge h_3\ge h_4$, and put $h=h_1-\kappa h_3$. At least three points of the group are within distance $r\sqrt{\rho^2-2\rho h_3+1}$ of $y$. The centre of the minimum disc lies in the convex hull of the boundary points, since otherwise moving the centre slightly towards that hull would decrease the radius. Hence $h_1\ge0$ and $h\ge\lambda h_1$. Using the tangent line of the square root at $\rho^2$, and $|x_i-y|\ge r(\rho-h_1)$, we obtain

$$
\begin{aligned}
z_{x_i y}-\tau_{x_i}
&\ge |x_i-y|-\lambda r (2-\delta)-\kappa d_3(y)\\
&\ge r\left[\lambda(\rho-2+\delta)-h-\frac{\kappa}{2\rho}\right].
\end{aligned} \tag{5}
$$

For $v\ge0$, define the star-shaped region $U_v$ whose radius in direction $e$ is

$$
 b_v(e)=\sqrt{(v+2+h/\lambda)^2+\kappa/\lambda},\qquad
 u_v=|U_v|/\pi=\mathbb E_e b_v(e)^2 ,
$$

where $e$ is a uniformly distributed direction. If $\rho\ge b_v(e)$, put $q=v+2+h/\lambda$; then $\rho-q\ge(\kappa/\lambda)/(\rho+q)\ge\kappa/(2\lambda\rho)$, so (5) is at least $\lambda r(v+\delta)$. Moreover $b_v(e)\ge 2+h_1$, so $C\subset U_v$: in any direction $e$, the inner products of the points of $C$ with $e$ are at most $2+h_1$.

When $G\subset X$ and $|X|\ge6$, every tour uses at least two distinct neighbours outside the group. Otherwise, after deleting the only outside neighbour, the remaining path could not connect $G$ to the other outside points. Let $N_v$ be the number of points of the whole of $\Pi\setminus G$ in $o+rU_v$. Choose two tour edges leading to two distinct outside points. Then for every $v\ge0$, at least $(2-N_v)_+$ of the chosen edges have $z-\tau$ at least $\lambda r(v+\delta)$ at their endpoint in the group. On the initial range $0\le t<\lambda r\delta$ take $v=0$, and beyond it take $t=\lambda r(v+\delta)$. Integrating (1) over the threshold $t$ gives

```math
 \sum_{x\in G}D_x(H)\ \ge\ \lambda r\left[
  \int_0^\infty(1-N_v/2)_+\,dv+\delta(1-N_0/2)_+\right]. \tag{6}
```

(6) only takes the half share at the endpoint in the group. Even if an edge joins two closed groups, counting it once at each end is consistent with (1).

## 3　Averaging over the shape of four points

Fix one labelled point at the origin and let the other three points range over six-dimensional Lebesgue measure. Changing the fixed label is only a linear change of relative coordinates, with determinant of absolute value one. Apart from the null sets of four concyclic points and of right angles, the minimum disc is determined either by a pair of antipodal points or by three boundary points, because the centre lies in the convex hull of the boundary points. Conversely, as soon as the convex hull of the boundary points contains the centre, the disc is already minimal. Indeed, if the centre is moved in any direction, at least one boundary point has projection on that direction no larger than that of the old centre, and its distance to the new centre strictly increases.

### 3.1　Scale and angles

We use $k=2,3$ to distinguish the two classes. Take a point that determines the disc as the fixed label. Given the points determining the disc, the remaining points may lie anywhere in the disc, so they are independent and uniformly distributed in it. The densities of the measure of the two classes in the radius $r$ are

```math
 V'_2(r)=6\cdot8\pi r\,(\pi r^2)^2,\qquad
 V'_3(r)=4\cdot12\pi^2 r^3\,(\pi r^2).
 \tag{7}
```

In the first, there are six choices of the antipodal pair; one point of the pair is fixed, and the other is at distance $2r$. In the second, there are four choices of the three boundary points. Below we derive the factor given by a single boundary triple and describe its angular distribution.

Going counter-clockwise from a designated boundary point, write the three central angles as $\pi-t_i$. The three $t_i$ are positive and sum to $\pi$. In the coordinates $t_1,t_2$ the joint density is

$$
 \frac{\sin t_1+\sin t_2+\sin t_3}{3\pi} . \tag{8}
$$

To see this, let the three boundary points be at $o+r e_i$, where $e_i=(\cos\theta_i,\sin\theta_i)$. The absolute value of the Jacobian of the map from $(o,r,\theta_1,\theta_2,\theta_3)$ to the positions of the three points is $r^3|\det[(e_i^{\mathsf T},1)]_{i=1}^3|$; this follows by rotating the two rows of each point to the radial and tangential directions and expanding along the three angle columns. One may replace $o$ by the position of the first point and the positions of the other two points by relative coordinates; both changes of variables have Jacobian one. The absolute value of the determinant is the sum of the sines of the three central angles. The fourth point in the disc only contributes an area factor, and the remaining rotation angle, the order of the labels and the scale do not affect the angular distribution. Since $\int_0^\pi(\pi-t)\sin t\,dt=\pi$, normalizing gives (8). With the factor $2\pi$ of the overall rotation and the two orders of the other two labels, integrating over the angle variables of the three points gives $2\pi\cdot2\cdot3\pi=12\pi^2$, as in (7).

So the total density is $V'(r)=96\pi^3 r^5$, and each class takes half of it. The distribution of the normalized shape $(p_1,\ldots,p_4)$ does not depend on $r$. Write $\mathbb E_G$ for the average over it and $\mathbb E_k$ for the average within class $k$; where a direction is involved, it is averaged uniformly as well.

Let $P_3$ be the perimeter of the triangle formed by the three boundary points on the unit circle. Its side lengths are $2\cos(t_i/2)$, so

$$
 K=\mathbb E_3 P_3
 =\frac2\pi\int_0^\pi \cos(t/2)
 \left[(\pi-t)\sin t+2(1+\cos t)\right]dt
 =\frac83+\frac{64}{9\pi}. \tag{9}
$$

### 3.2　Directional averages and area

Let $P$ and $F$ be the perimeter and the area of the convex hull of the four normalized points, and $S$ the sum of the six distances. The hull has at most four vertices, $F\le2$ and $P\le4\sqrt2$. The area bound uses two sides for a triangle and the two diagonals for a quadrilateral, all of length at most two. For the perimeter bound, push the vertices along rays from the centre out to the unit circle. The boundary points determining the minimum disc do not move, and the centre stays in the new hull, so the new polygon contains the old hull. Its perimeter is bounded by the concavity of chord length. The monotonicity of the perimeter also follows directly from the projection formula below. $C$ is contained in the set of points within distance two of the hull; decomposing this set into rectangles on the sides and sectors at the exterior angles,

$$
 |C|\le F+2P+4\pi\le 2+8\sqrt2+4\pi < 33\pi/4.
$$

Put $g=\kappa h_1+h_3$. Reversing the direction replaces $h_j$ by $-h_{5-j}$, so

$$
 \mathbb E_e(h_1^2+h_3^2)=\tfrac14\sum_i |p_i|^2 .
$$

Since $h^2+g^2=(1+\kappa^2)(h_1^2+h_3^2)$, and the mean squared radius of a uniform point in the disc is $1/2$,

$$
 \mathbb E_k h^2\le(1+\kappa^2)(4+k)/8-(\mathbb E_k g)^2 . \tag{10}
$$

Next, the first moments. The sum of the absolute projected lengths of the sides of a polygon is twice its projected width, and the mean absolute projection of a segment of length $d$ is $2d/\pi$, so $\mathbb E_e(h_1-h_4)=P/\pi$. The sum of the six projected distances is $3(h_1-h_4)+(h_2-h_3)$. Hence

$$
 \mathbb E_e h=\frac{(1-3\kappa)P/2+\kappa S}{\pi},\qquad
 \mathbb E_e g=\frac{(\kappa+3)P/2-S}{\pi}. \tag{11}
$$

Every shape has $S\le P+4$. For a quadrilateral, $S$ is $P$ plus the two diagonals. For a triangle, the sum of the distances from the fourth point to the three vertices is a convex function, so on the triangle it is at most its maximum at the vertices. Substituting into (11), together with $\mathbb E_e h^2\le1+\kappa^2$, gives

```math
 u_0\le4+\frac{4(2\sqrt2\,\lambda+4\kappa)}{\lambda\pi}
 +\frac{1+\kappa^2}{\lambda^2}+\frac\kappa\lambda<21 . \tag{12}
```

The mean distance $M$ from a fixed boundary point of the unit disc to a uniform point of the disc, and the mean distance $N$ between two independent uniform points of the disc, are

```math
 M=\frac1{3\pi}\int_{-\pi/2}^{\pi/2}(2\cos\theta)^3\,d\theta=\frac{32}{9\pi},
 \qquad
 N=\frac2\pi\int_0^2 t^2\left(2\arccos(t/2)-t\sqrt{1-t^2/4}\right)\,dt=\frac{128}{45\pi}.
```

The first uses the boundary point as the pole. The second integrates over the difference vector of the two points; the bracket is the area of the intersection of two unit discs, and integration by parts with $t=2\sin\theta$ gives the value.

When antipodal points $A,B$ determine the disc, let $U,V$ be the other two points and write $\delta_U=|A-U|+|U-B|-2$, and $\delta_V$ likewise. If $U,V$ lie on opposite sides of the diameter, then $P\ge4+\delta_U+\delta_V$. If they lie on the same side, then $P\ge4+(\delta_U+\delta_V)/2$. The two cases are equally likely, and the sides are independent of $(\delta_U,\delta_V)$. Hence $\mathbb E_2 P\ge4+\tfrac32(2M-2)$ and $\mathbb E_2 S=2+4M+N$. When three points determine the disc, $P\ge P_3$, and given the three boundary points the conditional mean of $S$ is $P_3+3M$. So, putting

```math
 P_2^*=1+3M,\quad S_2^*=2+4M+N,\qquad
 P_3^*=K,\quad S_3^*=K+3M,
```

we have $\mathbb E_kP\ge P_k^*$ and $\mathbb E_k S=S_k^*$. Substituting these into (11) and noting $1-3\kappa<0$ gives

$$
 \mathbb E_2h<0.844,\quad \mathbb E_2g>0.110,\qquad
 \mathbb E_3h<0.945,\quad \mathbb E_3g>0.127 .
$$

By (10) and $u_v=(v+2)^2+2(v+2)\mathbb E_e h/\lambda+\mathbb E_e h^2/\lambda^2+\kappa/\lambda$, bounding each class from above,

$$
 \mathbb E_k u_v\le v^2+2b_kv+c_k,\qquad
 (b_2,c_2)=(3.836,17.05),\quad (b_3,c_3)=(4.055,18.67). \tag{13}
$$

### 3.3　The second largest distance

For $0\le t\le1/5$, call a normalized segment of length greater than $2-t$ a long edge. If $\max_i n_i>2-t$, there are at least two long edges with a common endpoint.

For any boundary point of the unit disc, the probability that its distance to an independent uniform point of the disc exceeds $2-t$ is at most $8t^{3/2}/(3\pi)$. Indeed, with the boundary point as the pole, the admissible angle at radius $s$ has length $2\arccos(s/2)$. Putting $\theta=\arccos(s/2)$, we have $s\theta=2\theta\cos\theta\le2\sin\theta\le2\sqrt{2-s}$, and integrating over $2-t<s<2$ gives the bound.

When $k=2$, the segments $AB$ and $UV$ have no common endpoint, so the event requires at least one of the four segments joining a boundary point to a point inside the disc to be a long edge, which has probability at most $32t^{3/2}/(3\pi)$.

When $k=3$, the probability that one of the three segments joining a boundary point to the point inside the disc is a long edge is at most $8t^{3/2}/\pi$. If none is, at least two boundary chords must be long edges. Put $\theta=2\arccos(1-t/2)<\pi/3$; then at least two of the $t_i$ are less than $\theta$. By (8) and the three choices of labels, the probability of this is at most

```math
 \frac1\pi\int_0^\theta\int_0^\theta
  (\sin x+\sin y+\sin(x+y))\,dx\,dy
 =\frac2\pi(1-\cos\theta)(\theta+\sin\theta)
 \le \frac{16}{\pi}t^{3/2}.
```

The last step uses $\sin(\theta/2)\le\sqrt t$ and $\theta+\sin\theta=4\int_0^{\theta/2}\cos^2s\,ds\le4\sin(\theta/2)$. The two classes have equal weight, so

```math
 \mathbb E_G\delta_G
 =\int_0^{1/5}\mathbb P_G(\max_i n_i\le2-t)\,dt
 \ge\int_0^{1/5}\left(1-\frac{52}{3\pi}t^{3/2}\right)dt
 >0.16 . \tag{14}
```

## 4　Integrating the exit cost

Given the four points inserted into the Poisson process, the probability that $o+rC$ contains no other point is $e^{-\pi r^2 c_G}$, and the counts outside it are independent. On the closed event, only zero or one outside point in the corresponding region of $U_v\setminus C$ contributes, with weights $1$ and $1/2$ respectively. So the expectation of $(1-N_v/2)_+$ times the indicator of the closed event is

$$
 e^{-\alpha u_v}\left(1+\tfrac12\alpha(u_v-c_G)\right),\qquad \alpha=\pi r^2 .
$$

Let $C_0=33/4$. Since $c_G\le \min(u_v,C_0)$, this is at least $f_\alpha(u_v)$, where

$$
 f_\alpha(u)=e^{-\alpha u}\left(1+\tfrac12\alpha(u-C_0)_+\right).
$$

This function is decreasing and convex: on $u>C_0$ its second derivative is $\alpha^3(u-C_0)e^{-\alpha u}/2$, and at the junction its first derivative jumps upwards. Using (13) and Jensen's inequality, and (12) and (14) separately for the second term of (6), we obtain

$$
 \mathbb E_k f_\alpha(u_v)\ge f_\alpha(v^2+2b_kv+c_k),\qquad
 \mathbb E_G[\delta_G f_\alpha(u_0)]\ge0.16 f_\alpha(21). \tag{15}
$$

Sum (6) over the closed groups contained in $Q_s$. The expected sum over unordered quadruples of the Poisson process equals the integral over the positions of four inserted points, divided by $4!$, with the other points still distributed as the original process. This can be seen by conditioning on the event that a finite window contains $n$ points, choosing four of the $n$ points, and combining $\binom n4$ with the $1/n!$ of the Poisson probability. The process outside the window is independent, so the formula also applies to nonnegative functions that depend on the whole plane. First fix the position of one point and use relative coordinates for the other three. Given the relative positions, the area of the translations that place the whole group in $Q_s$, divided by $s^2$, tends to one. Besides the four inserted points, $Q_s$ must contain at least two more points; the probability that the rest of the process has fewer than two points in the window is $e^{-s^2}(1+s^2)$. Since $(1-N_v/2)_+\le1$, imposing this condition on the number of points changes the expectation for each fixed $r,v$ by at most this probability. When taking the lim inf of nonnegative integrands, this error tends to zero.

By Fatou's lemma and the density $V'(r)/4!=4\pi^3r^5$ from (7), together with (2), (3) and the [Poisson form in §2 of reference 1](https://github.com/ozgunbaris/bhh-tsp-bounds/blob/0790699/paper/bhh_bounds.tex#L401-L424), $\lim_{s\to\infty}\mathbb E L(X)/s^2=\beta_2$, we obtain

```math
 \beta_2\ \ge\ B_5+4\pi^3\lambda\int_0^{r_0}r^6
 \mathbb E_G\left[\int_0^\infty f_{\pi r^2}(u_v)\,dv+\delta f_{\pi r^2}(u_0)\right]dr .
```

Write $J_R(q)=4\pi^3\lambda\int_0^R r^6 f_{\pi r^2}(q^2)\,dr$. By (15),

$$
 \beta_2\ge B_5+\frac12\sum_{k=2,3}\int_0^\infty
  J_{r_0}\left(\sqrt{v^2+2b_kv+c_k}\right)dv
  +0.16 J_{r_1}(\sqrt{21}) . \tag{16}
$$

## 5　The constants

Let $F_\nu(x)=\Gamma(\nu)^{-1}\int_0^x t^{\nu-1}e^{-t}\,dt$. When $q^2>C_0$, the substitution $t=\pi q^2r^2$ with $x=\pi q^2R^2$ gives

$$
 J_R(q)=\frac{15\lambda}{4q^7}\left[
 F_{7/2}(x)+\frac74\left(1-\frac{C_0}{q^2}\right)F_{9/2}(x)\right].
$$

For $x>\nu-1$, the inequality $\log(t/x)\le(t-x)/x$ gives

$$
 1-F_\nu(x)\le
 \frac{x^{\nu-1}e^{-x}}{(1-(\nu-1)/x)\Gamma(\nu)} .
$$

Here $\Gamma(7/2)=15\sqrt\pi/8>3.32$ and $\Gamma(9/2)>11.6$. Summing the exponential series from the zeroth to the twentieth term, $e^{12.8}>350000$ and $e^{6.6}>730$. With $\sqrt{12.8}<3.58$ and $\sqrt{6.6}<2.57$ this gives

$$
 F_{7/2}(12.8),F_{9/2}(12.8)>0.997,\qquad
 F_{7/2}(6.6)>0.92,\quad F_{9/2}(6.6)>0.81.
$$

In the two integrals of (16), put $d_k=c_k-b_k^2>0$ and $q=\sqrt{(v+b_k)^2+d_k}$. Then $x\ge\pi r_0^2 c_2>12.8$, and $dv/dq=(1-d_k/q^2)^{-1/2}\ge1+d_k/(2q^2)$. So each integral is greater than $0.997 I_k$, where

$$
\begin{aligned}
 I_k&=\frac{15\lambda}{4}\int_{\sqrt{c_k}}^\infty
 q^{-7}\left(\frac{11}4-\frac{7C_0}{4q^2}\right)
 \left(1+\frac{d_k}{2q^2}\right)dq\\
 &=\frac{15\lambda}{4}\left[
 \frac{11}{24c_k^3}-\frac{7C_0}{32c_k^4}
 +\frac{d_k}{2}\left(\frac{11}{32c_k^4}-\frac{7C_0}{40c_k^5}\right)\right].
\end{aligned}
$$

From (13) and $\lambda>0.45999$ we get $I_2>0.00012884$ and $I_3>0.00010007$. Also $21\pi r_1^2>6.6$, so

```math
 0.16J_{r_1}(\sqrt{21})>
 \frac{0.16\cdot15\lambda}{4\cdot21^{7/2}}
 \left[0.92+0.81\cdot\frac74\left(1-\frac{C_0}{21}\right)\right]
 >0.00001157 .
```

These elementary numerical bounds can be checked term by term using $3.14159<\pi<3.14160$, $\sqrt2<1.4143$, $\sqrt{1/5}<0.448$, $\sqrt{21}<4.583$ and the parameter ranges of Section 1. Combining (3) and (16),

$$
 \beta_2>0.66562728+\frac{0.997}{2}(0.00012884+0.00010007)
 +0.00001157>0.66575 .
$$

## 6　Re-joining the main paths of three strips

The upper bound also uses the Poisson process of unit intensity. This part is independent of the lower bound of Sections 1 to 5. We first list the parts of the existing construction that are used, and then show that a strictly positive amount can be subtracted from its cost.

### 6.1　Input from the existing construction

Let $s=\sqrt n$, $W=49/20$, $K=\lceil s/W\rceil$ and $g_*=0.8342236$. Add one auxiliary strip of the same width above and one below the $K$ horizontal strips of width $W$. The point processes of the strips are independent and extend infinitely to the left and to the right. We use the construction of Du [2] up to the stage at which the main path in each strip has been formed and the strip ends have not yet been chained together. The properties used are the following.

1. [Section 2 and Sections 3.1 to 3.2](https://github.com/math-optimization-problems/c12a-bhh-tsp-constant/blob/b42c0a7/PROOF.md#L19-L59) give the strategy on six-point windows and the computer-verified Bellman inequality. The two endpoints of every main-path edge differ by at most five in the sequence of **all points** of the strip ordered by abscissa. Window actions only join points inside the window, and the final splice is also inside the last window.
2. [Sections 3.3 to 3.4](https://github.com/math-optimization-problems/c12a-bhh-tsp-constant/blob/b42c0a7/PROOF.md#L61-L94) process each strip for a deterministic number of steps $M_n=\lceil Ws+4(Ws)^{2/3}\rceil$. On their event $\mathcal G_n$, the $M_n$-th point of every strip lies to the right of $s$, and all points of the original square window are included. The main path runs from the first point with positive abscissa to a point of the last window. The other connections are edges traversed twice, through which every additional point is connected to some main path. When main paths are re-joined, all of these edges can be kept, edge by edge.
3. $\mathbb P(\mathcal G_n^c)=o(1)$. Taking the above graph on $\mathcal G_n$ and the fallback tour of the original on the complement, the expected total length is at most $g_*n+o(n)$. This is a direct consequence of the original's Bellman bound summed over the deterministic number of steps, its two-way side edges and its estimate of the cost at the window ends; omitting the original chaining of the strip ends only decreases the length. What is used here is the unconditional cost bound before re-joining; the Bellman inequality need not be applied again given the positions of the re-joinings.

In the [original numerical record](https://github.com/math-optimization-problems/c12a-bhh-tsp-constant/blob/b42c0a7/README.md#L59-L66) the verifier prints $0.834223590829$. We start from its declared rational upper bound $g_*$. The [original repository](https://github.com/math-optimization-problems/c12a-bhh-tsp-constant/blob/b42c0a7/README.md#L13) does not include the 36.20 GB potential table; we use its reported computer-assisted result.

### 6.2　The geometric condition for one re-joining

Take two adjacent strips with common boundary $z=0$, the ordinate ranging over $-W\le z\le W$. For the vertical line at abscissa $x$, each of its two sides may **separately** choose a pair of parameters

$$
 1\le a\le2,\qquad -1\le b\le1,\qquad
 F_{a,b}(z)=\frac{a^2+(z-b)^2}{2a}.
$$

Call $x$ admissible if on each side the parameters can be chosen so that all points $(\xi,z)$ on that side satisfy $|\xi-x|\ge F_{a,b}(z)$, and no point lies on the line. Since $1/2\le F_{a,b}(z)<6.5$, the test only involves points at horizontal distance at most $6.5$; the upper bound can be checked at $a=1$ and $a=2$ by convexity in $a$. Fix a gap in the merged order of the abscissae of the points of the two strips. The admissible positions in it form an interval, because the condition on the left side becomes weaker as $x$ increases, and the condition on the right side becomes stronger.

Take two points on the same side, with ordinates $z,z'$ and horizontal distances $d,d'$ to the line. From

$$
 4 F_{a,b}(z) F_{a,b}(z')-(z-z')^2
 =\left(a+\frac{(z-b)(z'-b)}a\right)^2
$$

it follows that $(d-d')^2+(z-z')^2\le(d+d')^2$. So joining the two points directly costs at most $d+d'$.

Suppose that the starting points of both main paths lie to the left of the gap and their endpoints to the right. Starting from the left end of each path, take the first edge that crosses this gap from left to right. Let $A,C$ be the left endpoints of these two edges and $B,D$ their right endpoints. If the same gap contains two admissible positions $l\le u$, estimate $AC$ at $l$ and $BD$ at $u$; the lengths of $AB$ and $CD$ are at least their horizontal projections. Hence

$$
 |AB|+|CD|-|AC|-|BD|\ \ge\ 2(u-l). \tag{17}
$$

This also shows that twice the total measure of the admissible positions used in the gap can be taken as the saving. It is not necessary to know in advance which edges each path has chosen.

### 6.3　Repeated re-joining and connectivity

Number three consecutive strips $1,2,3$. First join the left ends of main paths 2 and 3, leaving the left end of path 1 free. Proceeding in increasing abscissa, the first re-joining by (17) is between 1 and 2, and after that re-joinings alternate between $2,3$ and $1,2$. The edges taken are required to be strictly increasing along each original path.

Consider the processed initial parts of the paths. Of the right ends of the three initial parts, one leads to the free left end, and the other two are connected to each other through the processed part. A re-joining joins the end leading to the free end to one end of the pair, and the other end of the pair then leads to the free end. The two cut paths form a new pair on the right. Thus there are always exactly two disjoint paths, and no isolated cycle is formed. Finally, joining the end leading to the free end to one end of the pair, the other end becomes the free right end, and the three paths merge into one path from left to right. This applies equally when no re-joining takes place.

The strict order is guaranteed by the raw numbers of points. As the vertical line moves to the right, the index along the path of the first edge crossing it does not decrease, since starting from the left end, the first arrival in a farther right half-plane is not earlier than the first arrival in a nearer one. If the strip has at least five points between two vertical lines, an edge crossing both lines would have to span at least six indices, so the edges taken are necessarily distinct.

## 7　The one-sided probability of admissible positions

Let $p$ be the probability that one side is feasible at a given $x$. The two sides are independent, so the probability that $x$ is admissible is $p^2$. In this section we prove

$$
 0.00388< p<0.0076 . \tag{18}
$$

### 7.1　A lower bound from boundary points

On one side, let $d>0$ denote the horizontal distance to the line. For fixed $(a,b)$, the region $0<d<F_{a,b}(z)$ that must contain no point has area

$$
 V(a,b)=Wa+\frac{W^3}{3a}+\frac{W b^2}{a}.
$$

The feasible set of parameters is the intersection, within the rectangle, of the inequalities $F_{a,b}(z_i)\le d_i$. Each inequality is equivalent to $(a-d_i)^2+(b-z_i)^2\le d_i^2$, so the intersection is convex; only finitely many points are involved. Below we distinguish whether the feasible set meets the line $a=r=7/5$. Counting uses the Poisson insertion formula of Section 4: after the designated boundary points are inserted, the probability that no other point violates the condition is exactly $e^{-V(a,b)}$.

**Meeting $a=r$.** The feasible values of $b$ form an interval. If it contains zero, the probability is $e^{-V(r,0)}$. If it lies on the positive half-line, its left end $b$ is determined by a point with $z>b$ and $d=F_{r,b}(z)$. For fixed $z$, the change-of-variables factor is $|\partial d/\partial b|=(z-b)/r$. The negative half-line is symmetric. The probability of this class is

```math
 e^{-V(r,0)}+\int_0^1\frac{(W-b)^2}{r}e^{-V(r,b)}\,db . \tag{19}
```

**To the left or to the right of $a=r$.** We only count the following configurations, which suffice to determine the extreme point. If a single point has $z=b$ and $d=a/2$, and these parameters are feasible, they form the unique rightmost point of the feasible set. The change-of-variables factor is $1/2$; we take $1<a<r$.

For two boundary points $z_1<b<z_2$, write $u=(b-z_1)/a$ and $v=(z_2-b)/a$. At $d_i=F_{a,b}(z_i)$, the two gradients with respect to $(a,b)$ are

$$
 ((1-u^2)/2,u),\qquad ((1-v^2)/2,-v).
$$

Their average with weights $v,u$ is $((1-uv)/2,0)$. For any feasible displacement, the inner products of both gradients with the displacement are at most zero, because $F_{a,b}(z)$ is convex (its nonlinear part is the perspective of the square function). Hence, when $uv<1$ this is the unique rightmost point, and when $uv>1$ the unique leftmost point. Uniqueness can also be seen from the opposite restrictions that the two constraints place on $b$ for fixed $a$. In the first case we take $1<a<r$, in the second $r<a<2$.

Therefore, in each class, for fixed $z_1,z_2$, the map $(a,b)\mapsto(d_1,d_2)$ is injective under the stated signs, with Jacobian of absolute value $(u+v)|1-uv|/2$. The two points are inserted with $z_1<z_2$, so there is no division by two. Almost surely no further point lies on the designated boundary at the same time, so these events do not overlap. Let $L=(W+b)/a$ and $R=(W-b)/a$; here $LR>1$. Changing $z_1,z_2$ to $u,v$, the two coefficients are

```math
\begin{aligned}
 C_+(a,b)&=a^2\int_0^L\int_0^R \frac{u+v}2(1-uv)_+\,dv\,du
 =\frac{aW}2-\frac{a^3W}{6(W^2-b^2)},\\
 C_-(a,b)&=a^2\int_0^L\int_0^R \frac{u+v}2(uv-1)_+\,dv\,du
 =\frac{W(W^2-b^2-a^2)^3}{6a^3(W^2-b^2)} .
\end{aligned}
```

The first uses $\int_0^L\int_0^R u(1-uv)_+\,dv\,du=L/2-1/(6R)$ and its symmetric counterpart. The second follows by subtracting two integrals. So in addition to (19) we may count

```math
 \int_1^r\int_{-1}^1 (1/2+C_+)e^{-V(a,b)}\,db\,da
 +\int_r^2\int_{-1}^1 C_- e^{-V(a,b)}\,db\,da . \tag{20}
```

### 7.2　Rational lower bounds

Here we give estimates that can be integrated directly term by term in powers. Let $T_j(t)=\sum_{i=0}^j(-t)^i/i!$. Truncations of odd order give lower bounds for $e^{-t}$. Each of $T_3,T_7,T_9$ below is positive on the nonnegative range where it is used, since they are decreasing and still positive at $0.63$, $1.75$ and $2.45$ respectively.

Take the factor $e^{-V(r,0)}>0.000976$ out of (19) and (20). From

$$
 V(a,b)-V(r,0)=\frac W a\left[b^2+(a-r)(a-W^2/(3r))\right]
$$

and $0<W^2/(3r)-r<0.03$, for $a\le r$ we can use the upper bound $W[b^2+(r-a)^2+0.03(r-a)]$, and for $a\ge r$ the upper bound $(W/r)[b^2+(a-r)^2]$. We further estimate $C_+$ using $W^2-b^2\ge5$, and $C_-$ using $W^2-b^2\le W^2$ and $a^{-3}\ge(4-3a/h)/h^3$ with $h=8/5$, the latter inequality being a tangent line of a convex function. After the common factor is removed, the three integrals are at least the following three numbers:

```math
\begin{aligned}
 D_0={}&1+\int_0^1\frac{(W-b)^2}r T_7(Wb^2/r)\,db>2.962,\\
 D_+={}&2\int_1^r\left(\tfrac12+\tfrac{aW}2-\tfrac{a^3W}{30}\right)
 T_3\big(W[(r-a)^2+0.03(r-a)]\big)\,da
 \int_0^1 T_9(Wb^2)\,db>0.705,\\
 D_-={}&\int_r^2\int_0^1
 \frac{(W^2-b^2-a^2)^3(4-3a/h)}{3Wh^3}
 T_3(W(a-r)^2/r)T_7(Wb^2/r)\,db\,da>0.314 .
\end{aligned}
```

These are integrals of polynomials: after expansion, replace $a^i b^j$ on $[l,u]\times[0,1]$ by $(u^{i+1}-l^{i+1})/((i+1)(j+1))$ to check them. Hence $p>0.000976(2.962+0.705+0.314)>0.00388$.

### 7.3　Feasibility on short ranges

Let $p_t$ be the probability that one side is feasible when the condition is imposed only on the points with $0<d<t$. For $t\ge6.5$, $p_t=p$. For $t\ge1/2$, a necessary condition is that there is $|b|\le1$ such that all these points satisfy $d\ge\max\{1/2,|z-b|\}$. For fixed $b$ the excluded area is

```math
 \int_{-W}^W\min(t,\max(1/2,|z-b|))\,dz .
```

The integrand is a nondecreasing function of $|z-b|$. An integral of it over an interval of length $2W$ is smallest when the interval is centred at $b$, so here the area is smallest at $b=0$. Its minimum is $V_t=2Wt-t^2+1/4$ for $1/2\le t\le W$, and $V_t=W^2+1/4$ for $t\ge W$. Count the interval of $b$ given by the necessary condition in the same way as (19). If $b=0$ does not work, take the endpoint of this interval nearest to zero. On the positive side it must be determined by a point with $z=b+d$; the negative side is symmetric. Therefore

```math
 p_t\le e^{-V_t}\left(1+2\int_0^1(\min(t,W-b)-1/2)_+\,db\right).
```

For $t\ge W$ this gives $p_t\le3.9e^{-6.2525}<0.0076$, which proves (18). If $t=1/2+y\le W$, then $V_t\ge W+(W-1/2)y$, and the bracket is at most $1+2y$. So

```math
 \int_{1/2}^{22}p_t\,dt
 \le e^{-W}\left(\frac1{W-1/2}+\frac2{(W-1/2)^2}\right)
 +(6.5-W)0.0076+(22-6.5)p
 <0.122+16p . \tag{21}
```

## 8　Choosing the cuts along the three strips in turn

### 8.1　Charging nearby admissible gaps

First fix the two strips to be used. If within $22$ units to the left of an admissible position $x$ there is another admissible position $y$, not in the same gap of the merged order of points, we say that $x$ overlaps. Let $(\xi,z)$ be the first point after $y$, so that $y<\xi<x$. Let

$$
 m(z)=\min_{a,b} F_{a,b}(z)=
 \begin{cases}
  (1+u^2)/2,&0\le u\le1,\\
  u,&1\le u\le W-1,
 \end{cases}
 \qquad u=(|z|-1)_+ .
$$

Then $\xi-y\ge m(z)$ and $t=x-\xi\ge m(z)\ge1/2$. Given the inserted point $(\xi,z)$, the following three events are all necessary, and they involve pairwise disjoint horizontal ranges.

* There is no point in $(\xi-m(z),\xi)$, and the left side is feasible relative to $\xi-m(z)$. Since there is no point between $y$ and $\xi$, moving $y$ to $\xi-m(z)$ only weakens the earlier left-side condition. This has probability $e^{-2Wm(z)}p$.
* The points in $(\xi,x)$ satisfy the left-side condition relative to $x$; this has probability $p_t$.
* The right side of $x$ is feasible; this has probability $p$.

Integrating over the possible inserted points gives

```math
 \mathbb P(x\text{ overlaps})\le
 p^2 K_0\int_{1/2}^{22}p_t\,dt,\qquad
 K_0=\int_{-W}^W e^{-2Wm(z)}\,dz
 \le 2e^{-W}\left(1+\frac{\sqrt\pi}{2\sqrt W}\right)+\frac{e^{-2W}}W<0.275 . \tag{22}
```

### 8.2　The selection rule and independence

Process the intervals $[j,j+1)$, $j$ an integer, from left to right, using only intervals with $j-14.5\ge0$ and $j+7.5\le s$. Let $G_j$ be the event that each of the three strips has at least five points in $[j-14.5,j-6.5)$. Since the number of points of each strip there is a Poisson variable with mean $8W=19.6$,

$$
 \mathbb P(G_j)\ge1-3e^{-19.6}\sum_{i=0}^4\frac{19.6^i}{i!}>0.999 .
$$

Initially choose strips $1,2$. In an interval where a re-joining may still be initiated, if $G_j$ holds and the chosen pair of strips has admissible positions of positive measure in $[j,j+1)$, initiate a re-joining at an interior point of them. Since every admissible position is at horizontal distance at least $1/2$ from the nearest point, the admissible positions of positive measure in a unit interval can only come from one gap. After an initiation, keep the same pair of strips from $j$ to $j+21$ and initiate nothing in between; only at $j+22$ switch to the other pair of strips and allow initiation again. Without an initiation, move on one interval to the right. The choice can be made at the midpoint of the ends of the admissible interval. Feasibility of the parameters for finitely many points is decided by the minimum of a continuous function on a compact rectangle, so the choice is measurable.

In each interval $[j,j+1)$, whether or not an initiation is possible, the current pair of strips depends only on the initiation decisions with index at most $j-22$. A decision uses points at most $6.5$ to the right of its interval. So all the information deciding the current pair of strips involves only points with abscissa at most $j-14.5$. Hence the current pair of strips, $G_j$, and the sets of admissible positions of both pairs of strips in the current interval (taken together as one random object) are mutually independent. Whether an interval is still open for initiation need not be independent of these. All choices here are first defined on infinite strips, without conditioning on $\mathcal G_n$.

On $\mathcal G_n$, every initiation position has the left endpoints of the three strips before it and their right endpoints after it. Two consecutive initiations are at least twenty-two intervals apart, and all points counted by the $G_j$ of the later one lie between the two positions. So the strict order of Section 6.3 holds.

### 8.3　The net saving per unit area

In each interval in which $G_j$ holds, count all admissible positions of the current pair of strips by length; the expectation of this initial count is at least $0.999p^2$. For each interval in which a re-joining is initiated, and the at most twenty-one intervals after it, keep all the counted lengths that lie in the same gap as the initiation position: the two first-crossing edges are the same, and (17) pays twice the sum of these lengths. If an interval could initiate a re-joining but did not, its initial count must be zero. So, outside a null set, every discarded position lies less than $22$ to the right of an initiation position and in a different gap, and therefore overlaps in the sense of Section 8.1. We need not assume that the overlap event is independent of the choice of strips; we simply add the overlap probabilities of the two pairs of strips.

Therefore, by (21) and (22), the expected kept length per unit interval is at least

$$
 R(p)=p^2\big[0.999-2\cdot0.275(0.122+16p)\big].
$$

This function is increasing on the range given by (18). Each triple of strips has $s-O(1)$ intervals, and there are $\lfloor K/3\rfloor$ triples. The total kept length is at most $O(n)$, so giving up all savings on $\mathcal G_n^c$ only loses $o(n)$ in expectation. Summing (17), the expected saving of the re-joinings is at least $2nR(0.00388)/(3W)-o(n)$.

The two connections of strip ends within each triple, the serpentine chaining between the paths of the triples and the remaining single-strip paths, and the final closing add only $o(n)$ to the expected length. Specifically, the expected abscissa of a left end is $1/W$. A right end lies in the last window, and the abscissae of the points of that window deviate from $M_n/W$ by $O(\sqrt{M_n}+1)$ in expectation, by the variance of exponential spacings and the fixed window length. Even if the choice of the free end depends on all points, the sum of the deviations of the same three windows is a bound. The vertical span between adjacent triples is $O(W)$, there are $O(s)$ connections, and the final closing has expected length $O(s)$. All doubled side edges are kept, so the resulting graph is connected and every point has even degree. Taking an Euler circuit and skipping auxiliary and repeated points by the triangle inequality gives a closed tour through the original square window.

Using the original cost bound of Section 6.1 and the Poisson limit, we obtain

$$
 \beta_2\le g_*-\frac{2R(0.00388)}{3W}
 <0.8342236-0.00000367<0.83422 .
$$

In this part one may use $\sqrt\pi<1.773$ and $\sqrt W>1.565$, and the numerical bounds for exponentials can also be checked directly in rationals: for $0\le x\le20$, $\sum_{j=0}^{60}x^j/j!$ is a lower bound for $e^x$, and adding $x^{61}/(61!(1-x/62))$ gives an upper bound.

## References

[1] Ö. B. Kır, B. Çetin, *Bounds $0.6656\le\beta\le0.8356$ for the Euclidean traveling salesman constant*, main text §2, §8.5, §§8.7–8.9 and supplement §S3.8, [v1.4](https://github.com/ozgunbaris/bhh-tsp-bounds/releases/tag/v1.4), [Zenodo](https://doi.org/10.5281/zenodo.25054310).

[2] G. Du, *Window-6 strip-TSP Markov decision process upper bound for the Beardwood–Halton–Hammersley constant*, [Sections 2 to 4 of the proof](https://github.com/math-optimization-problems/c12a-bhh-tsp-constant/blob/b42c0a750a391aa23564a69c4867e2e4fce70133/PROOF.md), [computation record](https://github.com/math-optimization-problems/c12a-bhh-tsp-constant/blob/b42c0a750a391aa23564a69c4867e2e4fce70133/README.md#L59-L66).
