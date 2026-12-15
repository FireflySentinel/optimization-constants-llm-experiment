# A lower bound $2581/5000$ for Landau's constant

December 14, 2026

**Theorem.** Let $`\mathbb D=\{z\in\mathbb C:|z|<1\}`$. For every holomorphic function $f:\mathbb D\to\mathbb C$ with $f'(0)=1$,

```math
L_f=\sup\{a>0:\text{there is }w\in\mathbb C\text{ with }B(w,a)\subset f(\mathbb D)\}\ \ge\ \frac{2581}{5000}.
```

Hence the constant $L=\inf_f L_f$ of [entry 57b of Tao's table of optimization constants](https://teorth.github.io/optimizationproblems/constants/57b.html) satisfies $L\ge 0.5162$. Here $B(w,a)$ is an open disk, and different values in the image may have different preimages.

The proof takes a circle around the point where the hyperbolic density is smallest. Each omitted point gives an explicit lower bound on this circle, and where these overlap we take their maximum. We bound the integrals of this maximum against first- and second-order weights from above, and then show that if the inradius of the image domain is too small, three omitted points force one of these integrals beyond its bound. The verification of the definite integrals and polynomial inequalities is described at the end. The program needed is [angular.py](angular.py) in the same directory.

## 1. Normalization and pointwise comparison

For a bounded plane domain $\Omega$ we use the hyperbolic density $\rho_\Omega$ of curvature $-1$. By the uniformization theorem the universal cover of $\Omega$ is conformally equivalent to the unit disk, since a nonconstant holomorphic map to a bounded domain rules out the sphere and the plane. Take a holomorphic universal covering $F:\mathbb D\to\Omega$ and define

```math
\rho_\Omega(F(z))\,|F'(z)|=\frac{2}{1-|z|^2}.
```

Deck transformations preserve the metric on the right, so the definition does not depend on the preimage. Taking local inverses gives $\Delta\log\rho_\Omega=\rho_\Omega^2$. Lifting any holomorphic map $\mathbb D\to\Omega$ to the covering disk and applying the Schwarz–Pick lemma shows that for such a map the left side of the same formula is at most the right side. See [Baernstein, Eremenko, Fryntov and Solynin, §4, (2)](https://www.math.purdue.edu/~eremenko/dvi/eto.pdf#page=5), where the curvature is $-4$; here the density is multiplied by $2$.

If $p\notin\Omega$ and $C>\sup_{w\in\Omega}|w-p|$, then

```math
\rho_\Omega(w)\ge\frac{1}{|w-p|\log(C/|w-p|)}. \tag{1}
```

Indeed, this follows from the Schwarz lemma for the right half-plane, applied to a holomorphic branch of $\log(C/(F-p))$ on the covering disk. The same $C>\operatorname{diam}\Omega$ works for every boundary point $p$, so $\rho_\Omega$ tends to infinity at the boundary and attains its minimum in the domain.

First take $\Omega=f(s_0\mathbb D)$ with $0<s_0<1$, and let $\tau=\min\rho_\Omega$, attained at $w_0$. Since $z\mapsto f(s_0z)$ has derivative $s_0$ at $0$, we have $\tau\le 2/s_0$. Now replace the domain by $\tau(\Omega-w_0)$, still denoted $\Omega$. Its density $\rho$ satisfies $\rho\ge1=\rho(0)$. It suffices to show that the inradius of this domain is at least

```math
R=1.0324.
```

This gives $L_f\ge R/\tau\ge s_0 R/2$, and letting $s_0\uparrow1$ proves the theorem.

Write $P=\mathbb C\setminus\Omega$ and define

```math
H(d)=\begin{cases}d(1-\log d),&0<d<1,\\1,&d\ge1.\end{cases}
```

For every $p\in P$ we have $\rho(w)\ge1/H(|w-p|)$. To prove this, put $\sigma=1/H(|w-p|)$ in $\Omega\cap B(p,1)$. Direct differentiation gives $\Delta\log\sigma=\sigma^2$. On the outer circle $\sigma=1$; at the boundary points of the domain other than $p$, $\rho$ tends to infinity; at $p$, (1) gives $\liminf\rho/\sigma\ge1$. If $\log(\rho/\sigma)$ took a negative value, then at an interior negative minimum we would have $\Delta\log(\rho/\sigma)=\rho^2-\sigma^2<0$, a contradiction.

Therefore $|p|\ge1$ for all $p\in P$, and $\mathbb D\subset\Omega$. Choose the covering of the normalized domain anew so that $F(0)=0,\ F'(0)=2$. Then

```math
(1-|z|^2)|F'(z)|\le2.
```

The left side is largest at the origin, so $F''(0)=0$. Lift the inclusion map of $\mathbb D\subset\Omega$ to the covering disk, taking the lift $g$ with $g(0)=0$. Then $F\circ g=\mathrm{id}$, and on the whole unit disk

```math
g(w)=w/2+\sum_{n\ge3} c_n w^n,\qquad
\rho(w)=\frac{2|g'(w)|}{1-|g(w)|^2}\le\frac{2}{1-|w|^2}. \tag{2}
```

## 2. Upper bounds for two weighted integrals

From now on fix $r=23/25$ and $K=r^2/120$, and define

```math
Q(d)=-\log H(d)-K(H(d)^{-2}-1),\qquad
V(u)=\max_{p\in P}Q(|re^{iu}-p|).
```

Only $d\ge1-r=.08$ is needed. In this range $2K/H(d)^2<.18$, so $Q$ is nonnegative and nonincreasing. The function $\log x-K(x^2-1)$ first increases and then decreases, and its value at $x=2/(1-r^2)$ exceeds $Q(.08)$. By the pointwise comparison and (2), at $w=re^{iu}$,

```math
V(u)\le\log\rho(w)-K(\rho(w)^2-1).
```

**Lemma 1.** For every real $\alpha$,

```math
\int_{-\pi}^{\pi}V(u)(1+\cos(ju-\alpha))\,du
< T_j,\qquad T_1=1.491,\quad T_2=2.254,\quad j=1,2. \tag{3}
```

**Proof.** We first estimate the low-order coefficients of $g$. Since $\log\rho(w)=|w|^2/4+\Re(6c_3w^2)+O(|w|^3)\ge0$, we have $|c_3|\le1/24$. Write $\log(F'/2)=\sum_{n\ge2}l_n z^n$, taking the branch that vanishes at $0$. Bounding the $n$-th Fourier coefficient of the nonnegative function $-\log(1-s^2)-\Re\log(F'(se^{iu})/2)$ by its mean gives $|l_n|s^n\le-2\log(1-s^2)$. Taking $s=.75$ for $n=3$ and $s=.85$ for $n=4,5$ gives $|l_3|\le4,\ |l_4|\le5,\ |l_5|\le6$. From $F(g(w))=w$,

```math
2^3c_3=-l_2/3,\quad 2^4c_4=-l_3/4,\quad
2^5c_5=7l_2^2/30-l_4/5,\quad
2^6c_6=5l_2l_3/12-l_5/6 .
```

Hence $|l_2|\le1$, and $(|c_3|,|c_4|,|c_5|,|c_6|)$ is termwise at most $(1/24,1/16,.04,.042)$.

On $|w|=r$ the maximum of $|g|$ is strictly less than $1$. Expanding $-\log(1-|g|^2)$ and $4|g'|^2/(1-|g|^2)^2$ gives the absolutely and uniformly convergent identity

```math
\log\rho-K(\rho^2-1)
=\log|2g'|+K+\sum_{k\ge1}
\frac{|g^k|^2-4K|(g^k)'|^2}{k}. \tag{4}
```

Take circle means with the weight $1+\cos(ju-\alpha)$. The first term $\log|2g'|$ is the real part of a holomorphic logarithm; it contributes zero for $j=1$ and at most $3r^2|c_3|\le r^2/8$ for $j=2$. For each $k$ write $a_n=[w^n]g^k$ and $X_n=r^na_n$. In the numerator of (4) the diagonal terms are $(1-n^2/30)|X_n|^2$, and the cross terms at distance $j$ are

```math
(1-n(n+j)/30)\Re(e^{i\alpha}X_{n+j}\overline{X_n}).
```

We have $a_k=2^{-k},\ a_{k+1}=0,\ a_{k+2}=k2^{1-k}c_3$. Write $x=r^2/4,\ U=1-x$. The diagonal contributions of the leading coefficients $a_k$, summed together with $K$, give

```math
B=-\log U-K(U^{-2}-1).
```

The leading coefficients have a cross contribution only for $j=2$. Substituting $a_k,a_{k+2}$ and summing with the signs of the coefficients kept, this sum is $2r^2\Re(e^{i\alpha}c_3)S\le r^2 S/12$, where

```math
S=\sum_{k\ge1}x^k(1-k(k+2)/30)
=\frac{x}{U}-\frac1{30}\left(\frac{x(1+x)}{U^3}+\frac{2x}{U^2}\right)>0.
```

Among the remaining terms $n\ge k+2$ we use $2|X_nX_{n+j}|\le |X_n|^2+|X_{n+j}|^2$. The coefficient of each $|X_n|^2$ is then at most

```math
D_{knj}=1-\frac{n^2}{30}
+\frac{|30-n(n+j)|+\mathbf 1_{n-j\ge k+2}|30-n(n-j)|}{60}.
```

For $n\ge7$ we have $n(n-j)\ge35$, so $D_{knj}\le0$. Let $p(w)=w/2+w^3/24+w^4/16+.04w^5+.042w^6$. The total remainder is at most

```math
E_j=\sum_{k=1}^{4}\sum_{n=k+2}^{6}
\frac{\max(D_{knj},0)}{k}\,r^{2n}([w^n]p^k)^2 .
```

Evaluating gives $E_1<.003745,\ E_2<.003209$, and $2\pi(B+E_1)<T_1,\ 2\pi(B+r^2/8+r^2 S/12+E_2)<T_2$. This proves (3). $\square$

## 3. Arc integrals of a single omitted point

An omitted point of modulus $b\ge1$, with the angular coordinate shifted to its own direction, gives the function

```math
q_b(u)=Q\big(\sqrt{b^2+r^2-2br\cos u}\big).
```

It is even and nonincreasing on $[0,\pi]$. Taking $[-\pi,\pi]$ as one period, its support lies in $[-1.1,1.1]$, because $\cos(1.1)<r/2$. It is nonincreasing in $b$. For $j=1,2$ set

```math
I_j(b,\psi;l,e)=\int_{-l}^{e} q_b(u)W(u)\,du,\qquad
W(u)=1+\cos(ju+\psi),\qquad 0\le l,e\le1.1.
```

Below are the two derivative estimates needed to reduce such integrals to polynomial lower bounds.

**Lemma 2.** Let $N$ be the number of $l,e$ that are strictly less than $1.1$. For fixed $\psi,l,e$, on $b\ge1$,

```math
\partial_b^2 I_j\ge -C,\qquad C=2.7+.642j^2+1.185jN. \tag{5}
```

On $b\ge1.041$ the term $2.7$ may be dropped. When $l=e=1.1$ and $\cos\psi\ge0$ the term $.642j^2$ may be dropped. Moreover, for $0\le l_0\le e\le l_1\le1.1$,

```math
\partial_e^2 I_j\le j q_1(l_0). \tag{6}
```

**Proof.** Let $d=|b e^{iu}-r|$ denote the distance. For $.08\le d<1$ write $L_d=1-\log d$, $\chi=2K/H(d)^2$ and $k(d)=(1-1/L_d)(1-\chi)$. Then $Q'(d)=-k(d)/d$. Applying the planar Laplacian to the radial function $Q$ gives

```math
\Delta Q(d)=H(d)^{-2}\big(1-\chi(1+2(L_d-1)^2)\big).
```

In polar coordinates $(b,u)$ let

```math
G=\Delta Q(d)-\frac{\partial_b q_b(u)}b
=\Delta Q(d)+\left(1-\frac{r\cos u}b\right)\frac{k(d)}{d^2}.
```

For $d>1$ take $G=0$. The function $Q$ is continuously differentiable at $d=1$ with derivative zero there, and its first derivative is Lipschitz on $[.08,\infty)$. So the second-derivative estimates below need only hold almost everywhere, and integration by parts produces no extra boundary terms.

The bracket $1-\chi(1+2(L_d-1)^2)$ increases with $d$ and is positive at $.121$. On the interval where it is negative, $\Delta Q(d)$ is increasing. For $d\le .121$ we have $k(d)>.55$, so $G\ge\Delta Q(d)+.044/d^2$. Taking $\Delta Q$ at the left end and $.044/d^2$ at the right end of each interval gives

| $d$ interval | lower bound for $\Delta Q$ | lower bound for $G$ |
|---|---:|---:|
| $[.08,.09]$ | $-18.1$ | $-12.7$ |
| $[.09,.10]$ | $-9.45$ | $-5.1$ |
| $[.10,.11]$ | $-4.60$ | $-1$ |
| $[.11,.121]$ | $-1.75$ | $0$ |

At $|u|=.044,.063,.079$ the distance exceeds $.09,.10,.11$ respectively, even when $b=1$. Therefore

```math
\int_{-l}^e W\max(-G,0)\,du
\le4\big(.044\cdot12.7+.019\cdot5.1+.016\big)<2.7 .
```

When $b\ge1.041$ we have $d\ge.121$, and the left side vanishes. Since $\partial_b^2 q_b=G-b^{-2}\partial_u^2 q_b$,

```math
\partial_b^2 I_j=\int_{-l}^e WG\,du+
b^{-2}\left([W'q_b-W\partial_u q_b]_{-l}^e-\int_{-l}^e W''q_b\,du\right).
```

Among the boundary terms, $`[-W\partial_u q_b]_{-l}^e\ge0`$, and at each truncated end the other term has absolute value at most $j q_1(0)<1.185j$. The integral $\int_{-1.1}^{1.1}q_1<.642$. For the full arc, $`\int q_b\cos(ju)\,du\ge0`$; this follows from evenness and an integration by parts, using $\sin(ju)\ge0$ and $\partial_u q_b\le0$ on $[0,1.1]$. So for the full arc with $\cos\psi\ge0$ we have $-\int W''q_b\ge0$. This proves (5). Finally, differentiating in the upper end point, $\partial_e^2 I_j=W(e)\partial_e q_b(e)+W'(e)q_b(e)\le j q_1(l_0)$. $\square$

The following direct consequence is used repeatedly below. With both arc ends fixed, at a reference radius $b_*$ let

```math
\mathcal T_e(b)=I_j(b_*,\psi;l,e)+(b-b_*)\partial_b I_j(b_*,\psi;l,e).
```

The slope of this tangent is nonpositive. By (5), $I_j(b,\psi;l,e)\ge \mathcal T_e(b)-C(b-b_*)^2/2$. If the arc end $e$ varies in $[l_0,l_1]$, (6) gives the lower bound

```math
\frac{(l_1-e)\mathcal T_{l_0}(b)+(e-l_0)\mathcal T_{l_1}(b)}{l_1-l_0}
-\frac C2(b-b_*)^2
-\frac{j q_1(l_0)}2(e-l_0)(l_1-e). \tag{7}
```

If $l_0=l_1$, the tangent bound with fixed arc end is used directly. In the tangent, $b$ may be replaced by an upper bound, and in the quadratic error $|b-b_*|$ may be replaced by an upper bound. The two substitutions are made separately.

## 4. The directions of two omitted points

Suppose, to the contrary, that the inradius of $\Omega$ is less than $R$. Then every point of the plane lies at distance less than $R$ from some point of $P$. Choose $p\in P$ nearest to the origin, of modulus $a$; then $1\le a<R$. Among the omitted points whose direction differs from that of $p$ by at least $.26$, take $q$ of smallest modulus, of modulus $b$. Such a point exists. The point at distance $(R-a)/\cos(.26)$ from the origin in the direction of $-p$ is, by radial projection, at distance at least $R$ from every omitted point whose direction differs from that of $p$ by at most $.26$. Hence

```math
a\le b\le R+(R-a)/\cos(.26),\qquad
m=(a+b)/2\le M=1.033.
```

The choice of these minima uses only that $P$ is closed and $0\notin P$.

Let the two directions differ by $2\gamma$, $.13\le\gamma\le\pi/2$. Take the bisector of the shorter arc as the zero direction and use the weight $1+\cos u$. On $[-\pi,0]$ use the omitted point in direction $-\gamma$, and on $[0,\pi]$ the one in direction $\gamma$. Pairing the global angles $u-\gamma$ and $\gamma-u$, $\gamma-\pi\le u\le\gamma$, the mean of the two squared distances is

```math
m^2+r^2-2mr\cos u+((a-b)/2)^2\le 1.038^2+r^2-2(1.038)r\cos u.
```

Here $|(a-b)/2|\le D=.033$ and $(1.038-r)^2>(M-r)^2+D^2$. The function $y\mapsto Q(\sqrt y)$ is decreasing or constant on $y\ge.08^2$, and convex. Indeed, for $y<1$ its derivative is $-k(\sqrt y)/(2y)$, and

```math
y\frac{d}{dy}k(\sqrt y)=-\frac{1-\chi}{2L_d^2}+\chi(1-1/L_d)^2\le k(\sqrt y)
```

follows from $\chi<.18$; the derivative is continuous at $y=1$. So by convexity the weighted integral is at least

```math
2\int_{-1.1}^{\min(\gamma,1.1)}
q_{1.038}(u)(1+\cos(u-\gamma))\,du . \tag{8}
```

This quantity is concave in $\gamma\in[0,\pi/2]$. Decomposing $q_{1.038}$ into level sets, for each centred arc of half-length $\xi$ the contribution, without the factor $2$, is $\xi+\gamma+\sin(\xi+\gamma)$ for $\gamma\le\xi$ and $2\xi+2\sin\xi\cos\gamma$ for $\gamma\ge\xi$. Both pieces are concave, and the derivative drops by $2$ where they meet. At $\gamma=.13$ and $\pi/2-.35$, (8) exceeds $1.530$ and $1.499$ respectively. By (3), $h=\pi/2-\gamma<.35$.

Choose coordinates in which the two directions are $-h$ and $\pi+h$. Write the moduli of the two end points as $m+d,m-d$, and write

```math
\delta=M-m,\qquad 0\le\delta\le D,\qquad |d|\le D-\delta.
```

The supports of the two end points are now disjoint. Compute the full integrals of the two end points with the weights $1-\sin u$ and $1+\cos 2u$. Let $`M_j(b)=\int_{-1.1}^{1.1}q_b(u)\cos(ju)\,du`$, $j=0,1,2$. Under the two weights each end point contributes $`M_0+\sin h\,M_1`$ and $M_0+\cos(2h) M_2$ respectively. At $b=M$ we have the termwise estimates

```math
(M_0,M_1,M_2)>(.57398,.55017,.48521),\qquad
-(M'_0,M'_1,M'_2)>(1.96408,1.8937,1.7074).
```

Using the full-arc tangent bound with $C=2.7$, the errors of the two end points sum to at most $2.7(\delta^2+d^2)\le2.7D^2$. Substituting into (3) gives

```math
\begin{aligned}
F_1(h,\delta)&=(3.928+3.787\sin h)\delta+1.1003\sin h-.346<0,\\ 
F_2(h,\delta)&=(3.928+3.414\cos 2h)\delta+.9704\cos 2h-1.1091<0 .
\end{aligned} \tag{9}
```

The first inequality gives $0\le h<.32$.

## 5. The third omitted point

On the side of the larger angular sector between the two end points take

```math
y=(.9d,s),\qquad s=.244-.56h .
```

Take $v\in P$ of modulus $c$ with $|v-y|<R$. If necessary, reflect the whole configuration in the vertical axis, exchanging the two end points and replacing $d$ by $-d$, so that the direction $\theta$ of $v$ lies in $[-\pi/2,\pi/2]$. The reflection preserves (3) and the definition of $y$. We still write $m+d$ for the modulus of the right end point. Then $c\ge m+d$. If the right end point is the original $p$, this follows from the minimality of the modulus of $p$. If it is $q$, then $v$ and the original $p$ are at least $\pi/2-h>.26$ apart, and the choice of $q$ gives the same inequality.

Write $t=\theta+h$ and let

```math
z_0(\theta)=R+s\sin\theta-\frac{s^2\cos^2\theta}{2R},\qquad
\eta(\theta)=.9\cos\theta(1+s\sin\theta/R),\qquad Z=z_0+\eta d.
```

Taking the outer end of the disk $B(y,R)$ in the direction of $v$ gives

```math
c\le .9d\cos\theta+s\sin\theta+
\sqrt{R^2-(s\cos\theta-.9d\sin\theta)^2}
\le Z. \tag{10}
```

The last step uses $\sqrt{R^2-u^2}\le R-u^2/(2R)$ and drops a nonpositive $d^2$ term. Here $0\le\eta\le.9\sqrt{1+(.244/R)^2}<1$. From $m+d\le Z$ and $d\ge-D+\delta$ we get

```math
\eta\delta\ge M-z_0-(1-\eta)D,\qquad
\delta\ge \Lambda(h,\theta):=(M-z_0-(1-\eta)D)(2-\eta). \tag{11}
```

The second inequality uses $\eta(2-\eta)\le1$ and $\delta\ge0$.

We first prove

```math
t>t_0(h)=\max\{0,(h-.19)/.55\}. \tag{12}
```

Otherwise $\theta\le\theta_0=t_0-h\in[-.19,0]$. On $[-\pi/2,\theta_0]$ the radial projection $.9d\cos\theta+s\sin\theta$ of the vector $y$ is largest at the right end. Indeed, an interior critical point can only be a minimum, and the value $-s$ at the left end is smaller than the value at the right end, because $.9D+.19s<s$. The outer radius of the disk increases with the projection $p'$, being $p'+\sqrt{R^2-|y|^2+(p')^2}$ with $|y|<R$. Hence in the upper bound (10) and in (11) we may replace $\theta$ by $\theta_0$. The polynomial computation of Section 6 gives the following strict inequalities.

```math
\begin{array}{ll}
F_2(h,\Lambda(h,-h))>0,&0\le h\le.19,\\ 
F_1(h,\Lambda(h,(h-.19)/.55-h))>0,&.19\le h\le.32.
\end{array} \tag{13}
```

This contradicts (9), so (12) holds.

Now assign three non-overlapping arcs to the right end point, the left end point and $v$. For the right end point the local angle is measured counterclockwise from its direction; for the left end point and for $v$, clockwise from their own directions. The two adjacent cuts are $e_p=t/2+\varepsilon,\ e_v=t/2-\varepsilon$, so they meet exactly.

When $\theta\le .85$ take the weight $1+\cos(2u-\beta)$, where $u$ is the global angle. The sum of the three pieces is

```math
\begin{aligned}
&I_2(m+d,-2h-\beta;1.1,e_p)
+I_2(m-d,-2h+\beta;1.1,1.1)\\ 
&\hspace{22mm}+I_2(Z,-2\theta+\beta;1.1,e_v).
\end{aligned} \tag{14}
```

Here and below the third piece has been decreased using $Z\ge c$. Across this sector the angular separation of the left end point and $v$ is at least $\pi+h-.85>2.2$, and on the other side the two original end points are $\pi-2h>2.2$ apart. So (14) is a lower bound for the left side of (3).

When $.85\le\theta\le\pi/2$ take the weight $1+\sin u$ and $\varepsilon=.06$. The corresponding lower bound is

```math
\begin{aligned}
&I_1(m+d,-h-\pi/2;1.1,e_p)
+I_1(m-d,-h-\pi/2;1.1,.82)\\ 
&\hspace{22mm}+I_1(Z,-\theta+\pi/2;.75,e_v).
\end{aligned} \tag{15}
```

The arcs used between the left end point and $v$ have total length $.82+.75=1.57<\pi/2$, so again there is no overlap.

## 6. Verification of the arc lower bounds and end of the proof

We now give the certificate that (14) and (15) are strictly greater than $T_2$ and $T_1$. Every terminating decimal denotes an exact rational. Each of the three pieces is bounded below by (7). For both end points the reference radius is $M$, and the modulus error is bounded by $D$. In (14) the constants $C$ for the right and left end points are $7.7$ and $2.7$, and the phase of the left end point satisfies $\cos(-2h+\beta)>0$. In (15) both end points take $C=4.6$. These constants come from Lemma 2.

Let $t_*=.115+.72h$. The table gives the regions, the phases, the cut offsets, and the reference radius and $C$ of the third piece. Every interval in a row includes its end points. The columns $e_p,e_v$ give the interpolation end points of (7), as $10^4$ times the actual angles.

| Row | $h$ | Other variable | $\beta$ | $\varepsilon$ | $10^4 e_p$ | $10^4 e_v$ | $b_*$ | $C$ |
|---|---|---|---:|---:|---|---|---:|---:|
| A1 | $[0,.19]$ | $0\le t\le t_*$ | 0 | 0 | $[0,1260]$ | $[0,1260]$ | 1.033 | 7.7 |
| A2 | $[.19,.32]$ | $t_0\le t\le t_*$ | 0 | 0 | $[0,1730]$ | $[0,1730]$ | 1.033 | 7.7 |
| B1 | $[0,.32]$ | $t_*\le t\le .35$ | 0 | 0 | $[575,1750]$ | $[575,1750]$ | 1.047 | 7.7 |
| B2 | $[0,.32]$ | $.35\le t\le .55+h$ | .12 | .04 | $[2150,4750]$ | $[1350,3950]$ | 1.083 | 7.7 |
| B3 | $[0,.16]$ | $.55\le\theta\le .85$ | .22 | .06 | $[3350,5650]$ | $[2150,4450]$ | 1.195 | 5 |
| B4 | $[.16,.32]$ | $.55\le\theta\le .85$ | .25 | .06 | $[4150,6450]$ | $[2950,5250]$ | 1.100 | 7.7 |
| C1 | $[0,.16]$ | $.85\le\theta\le 1.10$ | first order | .06 | $[4850,6900]$ | $[3650,5700]$ | 1.213 | 3.1 |
| C2 | $[.16,.32]$ | $.85\le\theta\le 1.10$ | first order | .06 | $[5650,7700]$ | $[4450,6500]$ | 1.125 | 3.1 |
| C3 | $[0,.32]$ | $1.10\le\theta\le 1.571$ | first order | .06 | $[6100,10060]$ | $[4900,8860]$ | 1.180 | 3.1 |

In A1 and A2 the tangents of the two end points use the upper bound $Z-d$ for $m$; the other rows use the upper bound $M$. For A1 and A2 we also verify $z_0+\eta D<1.066$, so the third piece may also use $|Z-M|\le D$. In the other rows the third piece keeps $`(Z-b_*)^2`$. For B3 and C1 to C3 we verify $z_0-\eta D>1.041$, so in the third piece the $2.7$ of (5) may be dropped between $Z$ and $b_*$. In C3 only $\theta\le\pi/2$ is needed; the table uses $1.571$ to widen the interval for the polynomials.

With these choices substituted into (7), the resulting lower bound is concave in $d$, since the tangent part is affine in $d$ and the only quadratic term that can depend on $d$ is a negative multiple of the square of an affine function. So the polynomials need only be verified at $d=-D,D$. The integral estimates are made first for the actual feasible $d,m$, and concavity is then applied to the resulting expression, so the values substituted at the two ends need not correspond to feasible configurations.

The computation is as follows. The $h$ interval of each row is parametrized linearly by $X\in[0,1]$, and then the interval of the other variable for given $h$ linearly by $Y\in[0,1]$. The integrals and slopes at fixed arc ends need only the integrals of $q_b,\partial_b q_b$, each multiplied by $1,\cos(ju),\sin(ju)$, where

```math
\partial_b q_b(u)=-k(d)\frac{b-r\cos u}{d^2},\qquad d=|b e^{iu}-r|<1.
```

The interval of integration is first intersected with $[-\omega,\omega]$, $\omega=\arccos((b^2+r^2-1)/(2br))$. The program integrates the analytic expressions rigorously over this interval in Arb ball arithmetic, with the analyticity check flag passed to the square root and the logarithm. The remaining sines and cosines are expanded to order eight in Taylor series in their polynomial arguments; if the argument lies in $[c-a,c+a]$, the interval $[-a^9/9!,a^9/9!]$ is added to the constant term. The range of each argument is enclosed by its Bernstein coefficients.

For a polynomial $\sum p_{ij}X^iY^j$ in the power basis, let $n,m'$ be its degrees in the two variables. The $(k,l)$-th Bernstein coefficient is

```math
\sum_{i\le k,\ j\le l}p_{ij}
\frac{\binom{k}{i}}{\binom{n}{i}}\frac{\binom{l}{j}}{\binom{m'}{j}} .
```

The basis functions are nonnegative and sum to $1$. So positivity of the lower ends of all coefficient intervals proves the inequality for the whole row. The interval Taylor remainders may take any value pointwise, and this positivity holds for all these values at once. (13) uses the one-variable form of the same formula. For each row, after the corresponding $T_j$ is subtracted from the lower bound computed by the program, all Bernstein coefficients strictly exceed the numbers in the following table.

| Row | $d=-D$ | $d=D$ |
|---|---:|---:|
| A1 | .0044 | .0176 |
| A2 | .0044 | .0511 |
| B1 | .0630 | .0201 |
| B2 | .1193 | .0086 |
| B3 | .0475 | .0070 |
| B4 | .1150 | .0574 |
| C1 | .0708 | .0035 |
| C2 | .1196 | .0166 |
| C3 | .0222 | .0067 |

The coefficients of the two polynomials of (13) exceed $.0414$ and $.0150$ respectively. In A1 and A2 the coefficients of $1.066-z_0-\eta D$ exceed $.0037$ and $.0042$ respectively. On B3 and on the whole C region the coefficients of $z_0-\eta D-1.041$ exceed $.0364$ and $.0186$ respectively.

The computational part of the proof uses Python 3 and python-flint 0.9.0. Run `python3 -B angular.py` in the same directory. In the program, `coefficients` computes the finite sums of Lemma 1, `elementary` verifies the constants and definite integrals of Sections 2 to 4, `pair` verifies (13), and `geometry` verifies the table above and the auxiliary modulus inequalities. The program needs no input data files.

By (12) and $t=\theta+h$, the rows of the table cover all possible cases. So (14) or (15) exceeds the upper bound in (3), a contradiction. The normalized domain therefore has inradius at least $R$. By the scaling and limit of Section 1, every holomorphic function $f$ on the unit disk with $f'(0)=1$ has $L_f\ge R/2=2581/5000$. $\square$
