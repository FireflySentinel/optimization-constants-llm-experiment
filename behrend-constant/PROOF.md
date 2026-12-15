# Three-term progression-free sets keeping the state of the previous row

14 December 2026

## 1. Result

Let $`r_3(N)`$ be the largest size of a subset of $`\{1,\dots,N\}`$ containing no solution of $`x+z=2y,\ x\ne z`$. With the definition of [entry 4c of Tao's table of optimization constants](https://teorth.github.io/optimizationproblems/constants/4c.html), we have

```math
\boxed{\displaystyle C_{4c}=
\limsup_{N\to\infty}\frac{\log_2(N/r_3(N))}{\sqrt{\log_2 N}}
\le \sqrt{8\log_2\frac{25000000}{14512951}}<2.505333822.}
```

That is, for every $`C>\sqrt{8\log_2(25000000/14512951)}`$, every sufficiently large integer $`N`$ satisfies $`r_3(N)\ge N\,2^{-C\sqrt{\log_2 N}}`$.

In the construction the high branch replaces the remaining coordinates $`X`$ by $`\tau-2X`$, so that a carry in the first coordinate becomes the problem of three points whose sum is the half vector. The volume growth rate of the construction is at least $`\lambda=14512951/25000000=0.58051804`$.

The key point is that the roles of the three points change along the recursion. When a carry has just occurred there are two children on the low branch and one on the high branch. Shifting their real states by $`t,t,-2t`$ respectively leaves the sum unchanged. If the half-vector sum keeps propagating downward, all three points take only the low branch. We make the upper end of the low-branch interval satisfy a one-sided inequality, which allows the three points to use different shifts in the later rows. In child rows that are not yet shifted, we also pass the state of the previous row down with the same two coefficients and use it to adjust the lower end of the interval. This extra quantity is cleared when the shift starts, and the sum inequality needed by the three points still holds. Section 4 reduces the change of volume caused by this extra variable to a one-dimensional integral.

## 2. Construction

### 2.1 States and intervals

Take the following rational numbers:

```math
 n=24576,\quad j_0=9068,\quad j_1=10342,\quad
 a=\frac{n}{4j_0},\qquad B=\frac{n}{2j_1},\qquad
 g=B-2a,\qquad T=\frac{216B}{n},\qquad \kappa=9/2000.
```

Write $`b(t)=B(1-3t)`$, $`I=[-1/2,5/6]`$, $`J=[-1/3,2/3]`$. Here

```math
 2/3< a<7/10,\quad -0.17< g<-0.16,\quad 0< T<0.011,\quad
 1.15< b(T)\le b(t)\le B<1.2\qquad(0\le t\le T).
```

A state is $`(x,t,\sigma,h)`$ with $`0\le t\le T`$ and $`\sigma\in\{1,-2\}`$. When $`t=0`$ we take $`x\in I`$ and $`|h|\le\kappa`$. When $`t>0`$ we take $`x\in J`$ and $`h=0`$. The initial state is $`(0,0,1,0)`$. For each state define

```math
 b=b(t),\quad z=x+\sigma t,\quad q=-g\sigma t/2,\quad
 u=\frac{b-g}{2}x,\quad
 p=\max(h/2,\min(u-1/4,(T-gx)/2)).
```

Let $`\mathbb T=\mathbb R/\mathbb Z`$, use the normalized Haar measure on $`\mathbb T^d`$, and let $`\tau`$ denote the vector of the appropriate dimension with all coordinates $`1/2`$. We define sets $`K_d(x,t,\sigma,h)\subset\mathbb T^d`$. For $`d=1`$ the set is always $`(1/6,1/2)`$. For $`d>1`$, write the input as $`(w\bmod 1,X)`$; first take the real representative $`w`$ of the first coordinate in $`q+[-0.01,0.99)`$, put $`y=w-q`$, and require

```math
 p< y<\min(3/4+p,1/2+u),\qquad y\ne 1/2+p.
 \tag{1}
```

Define $`t'=\max(0,\min(T,bx-1/2))`$. The table below gives $`x',\sigma'`$ and the remaining coordinates $`X'`$. Further put $`h'=-\kappa\sigma'x`$ if $`t'=0`$, and $`h'=0`$ if $`t'>0`$, and require $`X'\in K_{d-1}(x',t',\sigma',h')`$.

| Branch | $`X'`$ | $`\sigma'`$ | $`x'`$ |
| --- | --- | --- | --- |
| $`y<1/2+p`$ | $`X`$ | $`1`$ | $`gx+2y-1/3-t'`$ |
| $`y>1/2+p`$ | $`\tau-2X`$ | $`-2`$ | $`-2gx+8/3-4y+2t'`$ |

Since $`2q=-g\sigma t`$, the values $`z'=x'+\sigma't'`$ actually passed down by the two branches are

```math
 gz+2w-1/3,\qquad -2gz+8/3-4w.
 \tag{2}
```

### 2.2 Images of the two branches

If $`bx\le1/2`$, then $`t'=0`$ and $`p=\max(h/2,u-1/4)`$. Write

```math
\begin{aligned}
 A_h&=\max(gx+h,bx-1/2)-1/3,& U_h&=\min(A_h+1,2/3+bx),\\ 
 D_h&=-2A_h,& E_h&=\min(D_h,2/3-2bx).
\end{aligned}
\tag{3}
```

Substituting (1) into the table, the $`x'`$-intervals of the low and high branches are $`(A_h,U_h)`$ and $`(E_h,D_h)`$ respectively, the latter possibly empty. From $`-1/2\le x\le1/(2b)<0.435`$ we get $`-0.42< A_h<-0.24`$, $`U_h-A_h>0.30`$, $`U_h<0.76`$ and $`E_h\ge-1/3`$. When $`A_h=gx+h-1/3`$, the lower bound $`A_h>-5/12`$ follows from $`0.17\cdot0.435+\kappa<1/12`$. By the definition of the maximum this lower bound always holds, so $`D_h<5/6`$. Both branches land in $`I`$, and $`|h'|\le\kappa`$.

If $`bx>1/2`$, then $`p=(t'-gx)/2\le u-1/4`$, where we used $`-gx>\kappa`$. Write $`y=p+s`$ on the low branch and $`y=p+1/2+s`$ on the high branch. The corresponding $`x'`$ are $`2s-1/3`$ and $`2/3-4s`$, where $`s`$ ranges over $`(0,1/2)`$ and $`(0,1/4)`$ respectively. Both branches cover exactly the interior of $`J`$, and $`h'=0`$. Moreover we always have $`-\kappa/2\le p<0.08`$ and $`|q|<0.002`$, so the real representative in (1) satisfies $`-0.005< w<0.832`$.

## 3. Excluding carries

**Lemma 1.** Let three states satisfy $`\sum_i z_i=0`$, $`\sum_i h_i\ge0`$ and one of the following two conditions.

1. The three $`t_i`$ are equal, and the three $`\sigma_i`$ are a permutation of $`1,1,-2`$.
2. $`\sigma_i t_i=t_i`$ for every $`i`$.

Then for any choice of one point from each of the three corresponding sets $`K_d`$, the sum of the three points is not $`\tau`$.

**Proof.** In both cases $`\sum_i q_i\ge0`$ and $`\sum_i(q_i+u_i)\le0`$. In the first case this follows from $`\sum_i x_i=\sum_i\sigma_i=0`$ and the equality of the $`b(t_i)`$. In the second case, termwise,

```math
 az_i-(q_i+u_i)=\frac B2\,t_i(1+3x_i)\ge0,
```

since $`x_i\in J`$ when $`t_i>0`$. In the last row the sum of the three numbers lies strictly between $`1/2`$ and $`3/2`$. In the other rows, $`\sum_i p_i\ge\sum_i h_i/2\ge0`$ and (1) give $`0<\sum_i w_i<3/2`$. If the sum of the angular coordinates is $`\tau`$, then $`\sum_i w_i=1/2`$, hence $`\sum_i y_i\le1/2`$. If one of the points took the high branch, then $`\sum_i y_i>1/2+\sum_i p_i`$, a contradiction. So all three take the low branch. By (2), $`\sum_i z'_i=0`$, and all three $`\sigma'_i`$ equal $`1`$. Now $`h_i'\ge-\kappa x_i`$, because $`t_i'>0`$, which sets $`h_i'`$ to zero, is possible only when $`x_i>0`$. In both cases $`\sum_i x_i=-\sum_i\sigma_i t_i\le0`$, so $`\sum_i h_i'\ge0`$. The remaining coordinates are unchanged, and induction completes the proof. $`\square`$

**Lemma 2.** If three points of the same $`K_d(x,t,\sigma,h)`$ satisfy the midpoint relation $`X+Z=2Y`$ on the torus, then the real representatives of the first coordinate cannot satisfy $`w_X+w_Z=2w_Y-1`$.

**Proof.** The last row is clear. In the other rows $`q`$ is common, so if the relation held we would have $`y_X+y_Z=2y_Y-1`$. Both endpoints exceed $`p`$, so $`y_Y>1/2+p`$. Since also $`y_Y<3/4+p`$, both endpoints must lie below $`1/2+p`$. After the remaining coordinates are transformed by the low, high and low branches, the three children sum to $`\tau`$. But (2) gives $`\sum z'=2(w_X+w_Z-2w_Y)+2=0`$, while $`t'`$ is determined by the common parent state alone. Since $`\sum\sigma'=0`$, we have $`\sum h'=0`$ whether or not $`t'`$ is zero. The first case of Lemma 1 excludes this sum. $`\square`$

## 4. Volume recursion and a one-dimensional integral

### 4.1 The volume operator

The volume $`V_d(x,t,h)=|K_d(x,t,\sigma,h)|`$ does not depend on $`\sigma`$. Indeed $`q`$ is only an angular translation, and both transformations of the remaining coordinates preserve Haar measure. For a bounded function $`f`$, write $`f_h(s)=f(s,0,h)`$ and define

```math
\begin{aligned}
 \mathcal R_b f(x,h)&=\tfrac12\int_{A_h}^{U_h} f_{-\kappa x}(s)\,ds
 +\tfrac14\int_{E_h}^{D_h} f_{2\kappa x}(s)\,ds,\\ 
 G_f(t)&=\tfrac34\int_J f(s,t,0)\,ds\qquad(t>0),\\ 
 (\mathcal Lf)(x,t,h)&=
 \begin{cases}
 \mathcal R_b f(x,h),&bx\le1/2,\\ 
 G_f(\min(T,bx-1/2)),&bx>1/2 .
 \end{cases}
\end{aligned}
\tag{4}
```

By the intervals of Section 2.2 and the slopes $`2,-4`$, we have $`V_1=1/3`$ and $`V_{d+1}=\mathcal L V_d`$. We shall construct a bounded nonnegative $`f`$ with $`f(0,0,0)>0`$ and $`\mathcal Lf\ge\lambda f`$.

Below, $`W`$ is a continuous piecewise linear function on $`I`$, and $`H`$ is a continuous piecewise linear function on $`[0,T]`$ with $`H(T)=1`$ and

```math
 W(x)=H(\min(T,Bx-1/2))\qquad(Bx\ge1/2).
 \tag{5}
```

We shall use the following bounds; Section 5 gives the explicit functions and checks these bounds in rational arithmetic.

```math
\begin{gathered}
 3/20\le W\le1,\qquad \mathrm{Lip}(W)\le11/10,\qquad W|_{[1/4,5/6]}\ge4/5,\qquad H'\le1/16,\\ 
 W|_{[-0.402,-0.243]}\le0.42,\quad
 0.34\le W|_{[-0.296,-0.264]}\le0.39,\quad W|_{[-0.402,-0.386]}\le0.27 .
\end{gathered}
\tag{6}
```

Below, bounds on $`H'`$ refer to each linear piece. Write $`A,U,D,E`$ for the endpoints in (3) with $`h=0`$. Put $`r=1/(2(B-g))=j_0/n`$, $`c_x=(B-g)x-1/2`$, $`v_+=\max(v,0)`$, and define

```math
 S(s)=\frac{W(gs-1/3)+\kappa s/3}{2\lambda},\qquad
 \chi(x,h)=
 \begin{cases}
 (c_x-h)_+,&x\le r,\\ 
 (h-c_x)_+,&x>r.
 \end{cases}
```

On $`[-1/2,r]`$, (6) gives $`0< S<0.4`$ and $`\mathrm{Lip}(S)<0.17`$. Take

```math
 f_h(x)=W(x)-\mathbf1_{x\le r}\left(hS(x)+h^2/2+\kappa |xh|/20\right)-\chi(x,h)/4 .
 \tag{7}
```

Here $`S`$ is used only where the indicator equals one. Clearly $`f_0=W`$ and $`|f_h-W|<0.004`$. For $`x\ge0.45`$ we have $`f_h(x)=1`$.

### 4.2 The cost of moving the lower end

For $`Bx\le1/2`$ there is the identity

```math
 \mathcal R_B f(x,h)-\mathcal R_B f(x,0)
 =-\tfrac12\int_A^{A_h} f_{-\kappa x}(s)\,ds .
 \tag{8}
```

Indeed, let $`A_h`$ vary, the other three endpoints being determined by (3). If $`A_h\ge Bx-1/3`$, then $`D_h=E_h`$ and $`U_h`$ does not move. If $`A_h\le Bx-1/3`$, then $`E_h`$ does not move, while $`U_h=A_h+1`$ and $`D_h=-2A_h`$ both exceed $`0.45`$, and their contributions to the change of (4) cancel exactly. The two regimes agree at the boundary.

We claim that the right-hand side of (8) is at least $`\lambda(f_h(x)-W(x))`$. First let $`x\le r`$, so that $`A=gx-1/3`$. The segment from $`A`$ to $`A+h`$ lies in $`[-0.402,-0.243]`$. On this interval $`gs-1/3\in[-0.296,-0.264]`$, so $`0.29< S(s)<0.34`$ and $`\chi(s,-\kappa x)=0`$. Substituting into (7) gives

```math
 |f_{-\kappa x}(s)-W(s)-\kappa x/3|\le\kappa |x|/20.
```

Using the Lipschitz bound on $`W`$, whatever the sign of $`h`$,

```math
 \frac1{2\lambda}\int_A^{A+h} f_{-\kappa x}(s)\,ds
 \le h S(x)+\frac{(11/10)h^2}{4\lambda}
          +\frac{\kappa |xh|}{40\lambda}
 \le hS(x)+h^2/2+\kappa |xh|/20 .
```

It remains to replace the upper limit $`A+h`$ by $`A_h`$. When $`x>r`$ we integrate directly from $`A`$ to $`A_h`$. In both cases the additional interval of integration has length $`\chi(x,h)`$. If this length is nonzero, then $`|x-r|\le\kappa/(B-g)`$, so $`0.365< x<0.373`$, and the interval lies in $`[-0.402,-0.386]`$. There (6) and (7) give $`f_{-\kappa x}/(2\lambda)\le1/4`$. This proves the claim.

### 4.3 The volume at zero offset

Write $`P(s)=\int_{-1/2}^s W(y)\,dy`$ and $`F(s)=\int_0^{\min(r,s)}S(y)\,dy`$. For $`bx\le1/2`$ define

```math
\begin{aligned}
 R_bW(x)&=\{2(P(U)-P(A))+P(D)-P(E)\}/4,\\ 
 J_b(x)&=F(U)-F(A)-F(r)+F(E),\\ 
 K_b(x)&=(r-A)/4+(r-E)_+/2+9/64,\\ 
 \Delta_b(x)&=\kappa x J_b(x)/2-\kappa^2\big(x^2 K_b(x)+|x|/100\big),\\ 
 R_b^*W(x)&=R_bW(x)+\Delta_b(x).
\end{aligned}
\tag{9}
```

Then $`\mathcal R_b f(x,0)\ge R_b^*W(x)`$. To see this, substitute (7) into (4) with $`h=-\kappa x,2\kappa x`$ respectively. Since $`D>r`$, the first-order terms give exactly $`\kappa xJ_b(x)/2`$. In the quadratic terms, the parts of the two intervals with $`s\le r`$ have lengths at most $`r-A`$ and $`(r-E)_+`$ respectively. The mixed term loses at most $`\kappa^2|x|\int_{-1/2}^r |s|\,ds/20<\kappa^2 |x|/100`$ (here $`x\ne0`$; for $`x=0`$ the loss is zero). Finally, for fixed $`h`$ the graph of $`\chi(s,h)`$, ignoring a single endpoint, is a triangle with base $`|h|/(B-g)`$ and height $`|h|`$. The two terms together lose at most $`3\kappa^2x^2/(16(B-g))\le9\kappa^2x^2/64`$. This gives the lower estimate (9).

For $`t>0`$ define

```math
 f(x,t,0)=
 \begin{cases}
 R_{b(t)}^*W(x)/\lambda,& b(t)x\le1/2,\\ 
 H(\min(T,b(t)x-1/2)),& b(t)x>1/2.
 \end{cases}
 \tag{10}
```

These functions are bounded and nonnegative, since $`R_bW\ge0.30\cdot(3/20)/2`$ and $`|\Delta_b|<0.001`$. Use the right-hand side of (10) also for $`t=0`$, and denote by $`\widehat G(t)`$ its integral over $`J`$ multiplied by $`3/4`$. Then $`\widehat G(t)=G_f(t)`$ for $`t>0`$. By (7)–(10) it suffices to prove

```math
 R_B^*W(x)\ge\lambda W(x)\quad (Bx\le1/2),\qquad
 \widehat G(t)\ge\lambda H(t)\quad (0\le t\le T).
 \tag{11}
```

Indeed, the first inequality together with the lower bound for (8) gives the comparison for $`t=0,Bx\le1/2`$ and all $`h`$. If $`t>0,bx\le1/2`$, use (9) and (10). In the remaining cases always $`t'>0`$, and then (5), (7) and (10) all give $`f(x,t,h)=H(t')`$.

## 5. Rational certificate

All finite computations are in [verify.py](verify.py) in the same directory, which needs only the Python standard library. Run `python3 -I -B verify.py`.

### 5.1 The test function

Take $`\Lambda=580518065/10^9`$ and $`M_0=12\cdot10^{15}`$. Partition $`I`$ by $`x_i=-1/2+i/n`$, and $`[0,T]`$ by $`t_j=jT/18`$. By (5), the $`x`$-node corresponding to $`H(t_j)`$ is exactly $`1/(2B)+12j/n`$. Between adjacent nodes we interpolate linearly.

Initially the values at the nodes with $`Bx\le1/2`$ are zero, $`H(t_j)=0`$ for $`j<18`$, and $`H(T)=1`$. The part beyond $`1/(2B)`$ is always filled in according to (5). We update 56 times simultaneously as follows, each right-hand side using the function of the previous step.

- At the nodes with $`Bx_i\le1/2`$, take $`R_B^*W(x_i)/\Lambda`$ rounded down to a multiple of $`1/M_0`$. At the node with $`Bx_i=1/2`$ it is rounded down to a multiple of $`12/M_0`$ instead, and this value also serves as $`H(0)`$.
- For $`1\le j<18`$, take $`\widehat G(t_j)/\Lambda`$, where only the denominator in (10) is temporarily replaced by $`\Lambda`$, rounded down to a multiple of $`12/M_0`$. Keep $`H(T)=1`$.

After interpolation all $`M_0 W(x_i)`$ are integers. We check (6) and the following rational comparisons directly on the final function, so no convergence or monotonicity of the iteration is assumed:

```math
\begin{gathered}
 R_B^*W(x_i)\ge\Lambda W(x_i)\quad (Bx_i\le1/2),\\ 
 \widehat G(t_j)\ge\lambda H(t_j)\quad(0\le j\le18),\qquad
 \lfloor10^{12}\widehat G(T)\rfloor=580518193776 .
\end{gathered}
\tag{12}
```

### 5.2 Integral formulas

Let $`Q`$ be the primitive of $`P`$ starting at $`-1/2`$, and $`Z`$ the primitive of $`Q`$ starting at the same point. With $`W_i=M_0 W(x_i)`$, let $`u_0=v_0=z_0=0`$ and

```math
\begin{aligned}
 u_{i+1}&=u_i+W_i+W_{i+1},\\ 
 v_{i+1}&=v_i+3u_i+2W_i+W_{i+1},\\ 
 z_{i+1}&=z_i+4v_i+6u_i+3W_i+W_{i+1}.
\end{aligned}
```

Integrating directly at $`s=x_i+\theta/n`$, $`0\le\theta\le1`$, and putting $`d_i=W_{i+1}-W_i`$, we get

```math
\begin{aligned}
 2nM_0P(s)&=u_i+2\theta W_i+\theta^2d_i,\\ 
 6n^2M_0 Q(s)&=v_i+3\theta u_i+3\theta^2W_i+\theta^3d_i,\\ 
 24n^3M_0 Z(s)&=z_i+4\theta v_i+6\theta^2 u_i+4\theta^3W_i+\theta^4d_i .
\end{aligned}
```

If $`s_0=\min(s,r)`$, then

```math
 F(s)=\frac1{2\lambda}\left(\frac{P(gs_0-1/3)-P(-1/3)}g+\frac{\kappa s_0^2}{6}\right).
```

The constants cancel among the four terms of $`J_b`$. The functions `coords` and `witness` bring (9) to a common denominator before rounding down. To compute the integral of (10) over $`J`$, we split $`[-1/3,1/(2b)]`$ at the points

```math
 -(2/3-r)/b,\quad 0,\quad(2/3-r)/(2b),\quad 1/(2(b-g)).
```

On each piece, $`A,U,D,E`$, the endpoints after taking the minimum with $`r`$, and $`K_b`$ are all affine functions. For $`\alpha\ne0`$, primitives of $`P(\alpha x+\beta)`$ and $`xP(\alpha x+\beta)`$ are $`Q(\alpha x+\beta)/\alpha`$ and $`xQ(\alpha x+\beta)/\alpha-Z(\alpha x+\beta)/\alpha^2`$ respectively. If $`\alpha=0`$ we integrate the constant directly. The integral over the remaining part is

```math
 \frac23+\frac{\int_0^T H(v)\,dv-1/2-T}{b},
```

because $`(1/2+T)/b<2/3`$. These are the formulas used in the function `mark_values`.

### 5.3 The unmarked interval

In the range $`Bx\le1/2`$, the points $`0,r,1/(2B)`$ are all grid points. Within each grid cell the slopes of $`A,U`$ are at most $`6/5`$ in absolute value, and those of $`D,E`$ at most $`12/5`$. By (6), the Lipschitz constant of the derivative of $`R_B W`$ on the cell is at most

```math
 (11/10)\left(\frac{2(6/5)^2}{2}+\frac{2(12/5)^2}{4}\right)=4.752.
```

In (9) one may write $`F(U),F(E)`$ as $`F(2/3+Bx),F(2/3-2Bx)`$ respectively, because $`A+1,D>r`$. Subdivide the grid cells further at the truncation points of these two terms. From $`0< S<0.4`$ and $`\mathrm{Lip}(S)<0.17`$, on the subcells

```math
 |J_B'|\le0.4(1.2+1.2+2.4),\quad
 \mathrm{Lip}(J_B')\le0.17(1.2^2+1.2^2+2.4^2),\quad
 0< K_B<0.7,\quad |K_B'|\le1.5 .
```

By (9) and $`|x|\le1/2`$, the Lipschitz constant of $`\Delta_B'`$ is less than $`0.02`$, so $`5`$ is a usable constant for $`(R_B^*W)'`$. At the positive truncation point $`J_B'`$ jumps down and $`K_B'`$ jumps up, so $`(R_B^*W)'`$ jumps down. At the negative truncation point $`x_*=(r-2/3)/B`$ the upward jump is $`\kappa |x_*|BS(r)/2<1/5000`$, where (6) gives $`S(r)<1/4`$.

After subtracting $`5x^2/2`$ and $`(x-x_*)_+/5000`$ from $`R_B^*W`$, the result is concave on each original grid cell. Hence $`R_B^*W`$ lies below its chord by at most

```math
 \frac5{8n^2}+\frac1{5000\cdot4n}\le(\Lambda-\lambda)\frac3{20}.
```

Together with (12) and the linear interpolation of $`W`$, this gives the first inequality of (11).

### 5.4 The continuous range of marks

Let $`\Psi(b)=b\int_{-1/3}^{1/(2b)}R_b W(x)\,dx`$ and $`\Phi(b)=b\int_{-1/3}^{1/(2b)}\Delta_b(x)\,dx`$, and put $`r_b=1/[2(b-g)]`$. By (10),

```math
 b\widehat G(t)=\tfrac34\left(\big(\Psi(b)+\Phi(b)\big)/\lambda+
 \tfrac23 b+\int_0^T H(v)\,dv-1/2-T\right),\qquad b=b(t).
 \tag{13}
```

We prove

```math
 \Psi''(b)=-\frac1{18}W(2/3-b/3)-g r_b^3 W(gr_b-1/3).
 \tag{14}
```

Substitute $`v=bx`$. For $`v<0`$ we have $`U=2/3+v`$ and $`D=E`$. For $`0\le v\le1/2`$ we have $`E=2/3-2v`$, $`2U+D=2`$, and $`U,D\ge 2/3-0.17/(2\cdot1.15)>(1/2+T)/B`$. Hence by (5), at these two endpoints $`P`$ lies on one line of slope $`1`$, and $`2P(U)+P(D)`$ is constant. So the terms of $`2\Psi`$ that vary with $`b`$ are exactly

```math
 \int_{-b/3}^0 P(2/3+v)\,dv
 -b\int_{-1/3}^{r_b} P(gx-1/3)\,dx
 -\int_{br_b}^{1/2} P(v-5/6)\,dv .
```

Differentiating the last two terms and using $`gr_b-1/3=br_b-5/6`$ gives $`-\int_{-1/3}^{r_b} P(gx-1/3)\,dx+r_b P(gr_b-1/3)`$. Then $`r_b'=-2r_b^2`$ gives (14).

Now $`r_b<2/5`$ and $`2/3-b/3>1/4`$. By (6) and (14), $`\Psi''(b)\le -(4/5)/18+0.17(2/5)^3<-1/32`$.

Next we estimate $`\Phi`$. Write $`x=v/b`$ and $`\mathcal E(v,b)=\Delta_b(v/b)`$, so that $`\Phi(b)=\int_{-b/3}^{1/2}\mathcal E(v,b)\,dv`$. Write (9) as

```math
\begin{aligned}
 A&=\max(gv/b,v-1/2)-1/3,\\ 
 J&=F(2/3+v)-F(A)-F(r)+F(2/3-2v),\\ 
 K&=(r-A)/4+(r-2/3+2v)_+/2+9/64,\\ 
 \mathcal E&=\kappa xJ/2-\kappa^2(x^2K+|x|/100).
\end{aligned}
```

Here $`J,K`$ stand for $`J_b(x),K_b(x)`$. When differentiating with $`v`$ fixed, the only breakpoint that moves with $`b`$ is $`v_0=br_b`$. On either side of it, $`|x|<0.435`$, $`|x_b|<0.38`$, $`|x_{bb}|<0.66`$, hence $`|A_b|<0.065`$ and $`|A_{bb}|<0.113`$; subscripts here denote partial derivatives. Since the derivative of $`F`$ before truncation is $`S`$, and $`F(U)-F(A)`$ and $`F(r)-F(E)`$ both lie between $`0`$ and $`0.4(r+0.42)`$, we have

```math
\begin{array}{lll}
 |J|<0.32,& |J_b|<0.026,& |J_{bb}|<0.046,\\ 
 |K|<0.7,& |K_b|<0.017,& |K_{bb}|<0.029 .
\end{array}
```

For example $`|J_{bb}|\le0.17\cdot0.065^2+0.4\cdot0.113`$. Substituting into the expression above gives $`|\mathcal E_b|<0.0004`$ and $`|\mathcal E_{bb}|<0.0007`$. At $`v=-b/3`$ we also have $`|x_v|<0.87`$, $`|A_v|<0.15`$, $`|J_v|\le0.46`$ and $`|K_v|<0.04`$, so $`|\mathcal E_v|<0.0013`$.

Split the integral at $`v_0`$. In the first derivative the endpoint terms from the two sides cancel by continuity. The second derivative is

```math
 \Phi''=\int_{-b/3}^{1/2}\mathcal E_{bb}\,dv
 +v_0'(\mathcal E_b(v_0-,b)-\mathcal E_b(v_0+,b))
 +\tfrac23\mathcal E_b(-b/3,b)-\tfrac19\mathcal E_v(-b/3,b).
```

This formula may be used almost everywhere. Since $`S`$ is Lipschitz, the first derivatives in $`b`$ on the two sides of the breakpoint are each Lipschitz, and the first derivative of the integral is absolutely continuous. Using $`|v_0'|=|g|/(2(b-g)^2)<0.05`$ we obtain $`|\Phi''|<1/200`$.

Hence on each linear piece of $`H`$, (13) gives

```math
 \frac{d^2}{dt^2}\{b(t)[\widehat G(t)-\lambda H(t)]\}
 \le -\frac{27B^2}{4\lambda}(1/32-1/200)+6\lambda B/16<0.
```

This function is nonnegative at both ends, hence on the whole piece. Since $`b(t)>0`$, (11) is proved.

The strict decimal bound of Section 1 is obtained with $`z=(x-1)/(x+1)`$ and $`0\le\ln x-2\sum_{j=0}^{23}z^{2j+1}/(2j+1)\le 2z^{49}/(49(1-z^2))`$, taking respectively the upper and the lower bound at $`x=1/\lambda,2`$, and comparing squares.

By (4), (11) and the monotonicity of positive operators, if $`M=\sup f`$, then for all $`d\ge1`$

```math
 |K_d(0,0,1,0)|\ge\frac{W(0)}{3M}\lambda^{d-1}.
 \tag{15}
```

## 6. Step-size estimate at a fixed midpoint

Fix $`d`$. In the root set $`K_d(0,0,1,0)`$, require in every row except the last that $`y`$ be at distance at least $`\epsilon>0`$ from the upper and lower bounds in (1) and from the seam between the branches, and also that $`|bx-1/2|\ge\epsilon`$. In the last row leave a margin $`\epsilon`$ at both ends. Call the resulting set $`B_\epsilon`$. The additionally removed equality $`bx=1/2`$ does not hold at the root state. In later rows, once the coordinates entering the previous row and the branch in that row are fixed, the $`t`$ of the next row is fixed and its $`x`$ varies affinely, with nonzero slope, in the real representative of the previous row. In each row the coordinate transformation on the original torus is a nonzero integer multiple plus a translation, so the preimages of these equalities are null sets. Hence

```math
 |B_\epsilon|\longrightarrow |K_d(0,0,1,0)|\qquad(\epsilon\downarrow0).
 \tag{16}
```

Once the sequence of branches and the sign of each $`bx-1/2`$ are fixed, the real representatives $`w_i`$ of all rows together with the states form a compact set. Indeed, within bounded closed intervals the recursive constraints are expressed by continuous equalities and closed inequalities, and the two ways of updating $`h'`$ have been separated. For the torus coordinates it suffices to keep the equalities of the $`w_i`$ modulo one. In the last row take $`w_d\in[1/6+\epsilon,1/2-\epsilon]`$.

**Lemma 3.** There are a bounded nonnegative function $`F`$ and a constant $`C_d'>0`$ (possibly depending on $`\epsilon`$) such that for $`Y\in B_\epsilon`$, whenever $`Y\pm h\in B_\epsilon`$ we have $`D_Y(h)=F(Y-h)+F(Y+h)-2F(Y)\ge0`$, and for every $`v>0`$

```math
 \big|\{h\in\mathbb T^d:Y\pm h\in B_\epsilon,\ D_Y(h)\le v\}\big|
 \le C_d' v^{d/2}.
 \tag{17}
```

**Proof.** Let $`X+Z=2Y`$ with all three points in $`B_\epsilon`$. For each row write $`D_i=w_i(X)^2+w_i(Z)^2-2w_i(Y)^2`$. A row other than the last is ordinary if the three real representatives satisfy the midpoint relation in the reals and the three points take the same branch; the last row is ordinary if the real midpoint relation holds. In an ordinary row $`D_i=(w_i(X)-w_i(Z))^2/2`$. As long as all earlier rows are ordinary, the current remaining vectors still satisfy the midpoint relation on the torus, because the same affine map was applied each time.

If row $`j`$ is the first exception, then $`\max_{i\le j}D_i>0`$. It suffices to consider the case in which all earlier differences vanish. Then in every earlier row the three real representatives coincide, so the input states of row $`j`$ coincide as well. Write $`x,y,z`$ for the three real representatives in this row. They lie in one interval of length at most $`3/4`$. By Lemma 2 the integer $`x+z-2y`$ can only be $`0`$ or $`1`$. If it is $`1`$, then $`D_j=(x-z)^2/2+2y+1/2>0`$, because $`y>-0.005`$. If it is $`0`$, the exception can only come from different branches, so $`x\ne z`$ and again $`D_j>0`$.

Fixing the index of the first exception, the three sequences of branches, the signs above, and the integer carry in every row up to that one, we obtain compact sets. The carries take only finitely many values, and the seams have been trimmed. Hence there is a uniform $`c>0`$ such that every triple with an exception has some $`i\le j`$ with $`D_i\ge c`$. If there are no such triples, take any $`c>0`$. Choose $`0<\rho<1`$ with $`2\rho/(1-\rho)< c`$ and define

```math
 F(X)=\sum_{i=1}^d \rho^{i-1}w_i(X)^2.
```

Before the $`i`$-th term all differences are nonnegative, and after it each difference is at least $`-2`$. Hence when there is an exception the total difference is at least $`\delta=\rho^{d-1}(c-2\rho/(1-\rho))>0`$. When there is no exception every term is nonnegative.

Take $`X=Y-h,Z=Y+h`$. When $`0< v<\delta`$ and $`D_Y(h)\le v`$, all rows are ordinary, and therefore

```math
 |w_i(X)-w_i(Z)|\le(2v/\rho^{d-1})^{1/2}\qquad(1\le i\le d).
```

If $`e_i`$ is the number of earlier high branches, this difference is congruent modulo one to $`-2(-2)^{e_i}h_i`$. For fixed $`Y`$ the branches in ordinary rows are determined by $`Y`$ alone. Multiplication by any nonzero integer preserves Haar measure on the circle, so these coordinate constraints give a step volume of at most $`[2(2v/\rho^{d-1})^{1/2}]^d`$. For $`v\ge\delta`$ use the total measure $`1`$. This gives (17). $`\square`$

## 7. Transfer to integer intervals

Fix $`d`$ and $`\epsilon`$ small enough that $`\mu=|B_\epsilon|>0`$. Let $`H_0`$ be an upper bound for the height; $`C_d'`$ may be taken to be at least $`1`$. Take the product of $`j`$ copies, choose $`\theta,\xi`$ independently and uniformly on $`\mathbb T^{dj}`$, and map each $`n\in\{1,\ldots,N\}`$ to $`n\theta+\xi`$. Keep the points that land in $`B_\epsilon^j`$, and sort them by the sum of the $`j`$ heights into layers of width

```math
 \eta=\tfrac12(2C_d')^{-2/d}N^{-2/(dj)}
```

The expected number of kept points is $`N\mu^j`$.

For any nontrivial integer progression $`n-r,n,n+r`$, the image $`n\theta+\xi`$ of the midpoint and the step $`r\theta`$ are independent and uniform. This is because the image of the midpoint is still uniform given $`\theta`$, and multiplication by a nonzero integer preserves Haar measure. If all three points are kept and lie in the same layer, then the sum of the height differences is at most $`2\eta`$; the difference in each copy is nonnegative, so each is at most $`2\eta`$. Conditioning first on the image of the midpoint and then using (17), the probability of this event is at most

```math
 \mu^j[C_d'(2\eta)^{d/2}]^j=\mu^j\,2^{-j}/N.
```

There are at most $`N^2`$ such progressions. Deleting one point from each progression lying in one layer, some choice leaves at least $`N\mu^j/2`$ points. There are at most $`1+jH_0/\eta`$ layers, and the layer with the most remaining points gives

```math
 r_3(N)\ge\frac{N\mu^j}{2(1+jH_0/\eta)}.
```

Hence for every sufficiently large $`N`$, taking $`j`$ to be the positive integer nearest to $`\sqrt{2\log_2 N/(d\log_2(1/\mu))}`$, we get

```math
 \log_2\frac{N}{r_3(N)}
 \le j\log_2(1/\mu)+\frac{2\log_2 N}{dj}+O_{d,\epsilon}(\log(j+1)).
```

Letting first $`N\to\infty`$ gives $`C_{4c}\le\sqrt{8\log_2(1/\mu)/d}`$. Then let $`\epsilon\downarrow0`$ using (16), and finally $`d\to\infty`$ using (15), to obtain $`C_{4c}\le\sqrt{8\log_2(1/\lambda)}`$. This completes the proof.
