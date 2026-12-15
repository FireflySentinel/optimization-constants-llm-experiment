# An equal-circumradius construction for the classical Bloch constant

## 1. Result

Let $`\mathbb D=\{|z|<1\}`$. If a domain $`\Omega\subset\mathbb D`$ is mapped biholomorphically onto an open disk by a holomorphic function $`f:\mathbb D\to\mathbb C`$, the disk is called a univalent disk of $`f`$. Let $`B_f`$ be the supremum of the radii of all such disks, and put

```math
B=\inf_{|f'(0)|=1} B_f,\qquad
A=\frac{\Gamma(1/3)\Gamma(11/12)}
        {\sqrt{1+\sqrt3}\,\Gamma(1/4)}.
```

**Theorem.** There is $`f\in\mathcal O(\mathbb D)`$ with $`f(0)=0,\ f'(0)=1`$ and

```math
\boxed{B\le B_f< A\exp(-10395/10^9)<0.47185675.}
```

We choose twelve infinite strips of triangles in the equilateral triangulation. On each strip one class of vertices is rotated along the circumcircles of the faces. Where two strips meet, rotating two vertices in the same sense amounts to rotating the third vertex in the opposite sense followed by a rigid rotation. So the twelve first-order terms add up, while on each face only one basic deformation has to be estimated. We compute the first-order terms along the hyperbolic axes of the strips, and estimate the normalization factor with test functions vanishing on the boundary of pairwise disjoint disks around vertices. The finite interval computations in the text can be checked with [bounds.py](bounds.py) in the same directory.

## 2. The triangulation, directions and strips

Put $`h=\sqrt3/2,\ \tau=1/2+ih,\ \omega=e^{2\pi i/3},\ R=1/\sqrt3`$, and give $`\mathbb D`$ the hyperbolic metric of curvature $`-1`$. We use the regular hyperbolic triangulation and the holomorphic developing map $`F`$ of [Zhang, Lemmas 2.5, 3.1 and Proposition 3.2](https://arxiv.org/pdf/2610.16808#page=5). The triangulation is locally finite, all its angles are $`\pi/6`$, and each vertex has twelve face angles. On each closed face, $`F`$ is a homeomorphism onto an equilateral triangle of side $`1`$; it branches only at the vertices, with local degree two. Take the centre of the central face $`T`$ to be $`0`$, and let the vertices of $`F(T)`$ be $`\tau,0,1`$, numbered $`0,1,2`$ in this order. Then

```math
|F'(0)|=c_*=R/A,\qquad \sigma=(1+\sqrt3)^{-1/2}
```

are the modulus of the derivative and the modulus of the vertices of $`T`$. Below we use $`A`$ from the formula above and $`A<0.471861654`$.

An edge has direction $`j\in\mathbb Z/3\mathbb Z`$ if its image under $`F`$ is parallel to $`\omega^j`$. Each face has exactly one edge of each direction, and its vertices are numbered by the direction of the opposite edge. Let $`g_j`$ be the hyperbolic half-turn about the midpoint of the $`j`$-th edge of $`T`$, and $`T_{ab\cdots}=g_a g_b\cdots T`$. A half-turn also induces the corresponding half-turn in the planar development, so directions are preserved, and appending an index at the end means crossing the edge of that direction. All symmetries of the triangulation used here and below are obtained by continuation from a single face. Adjacent regular triangles are uniquely determined by the common edge and the side on which they lie, and the conformal map of triangles matching the three vertices is also unique. Hence the corresponding symmetry relation on one face holds for $`F`$ on the whole disk by the identity theorem.

Define $`\mathcal T_j(P)`$ as the union of the closed faces reached from the face $`P`$ by crossing only edges of directions different from $`j`$. Apply the symmetry group of the central face to

```math
U^{(1)}=\mathcal T_2(T_{12}),\qquad U^{(2)}=\mathcal T_0(T_{120}).
\tag{1}
```

The two original strips and their images under the rotations of order three get the positive sign, and their reflected images get the negative sign. The direction of each strip is transformed accordingly.

### 2.1. Hyperbolic coordinates on a strip

Label one face of the strip as an upward face with horizontal base and vertices $`\tau,0,1`$; we call it the standard face. The developing coordinate $`w`$ needed for this differs from $`F`$ only by an orientation-preserving rigid motion. Write the disk conformally as the right half-plane $`e^s`$, $`s=x+iy,\ |y|<\pi/2`$, with metric $`|ds|/\cos y`$. Put

```math
C=3+2\sqrt3,\quad b=\frac{1+\sqrt3}{2},\quad
\ell=2\mathop{\mathrm{arcosh}}\nolimits b,\quad
\cos^2\alpha=\frac{1+b}{1+C},\quad
\sin\beta=\frac{\sin\alpha}{b}=\sigma,
```

where $`\alpha,\beta\in(0,\pi/2)`$. Take the $`s`$-coordinates of the two rows of vertices to be

```math
n\ell-i\alpha,\qquad (n+1/2)\ell+i\alpha,\qquad n\in\mathbb Z,
\tag{2}
```

corresponding to the planar coordinates $`n,n+\tau`$. Indeed, the distance $`d`$ of two points satisfies

```math
\cosh d=\frac{\cosh(x_1-x_2)-\sin y_1\sin y_2}{\cos y_1\cos y_2}.
```

Adjacent points in the same row and nearest points in different rows both give $`\cosh d=C`$, which is exactly the hyperbolic cosine of the side length of a regular triangle with angles $`\pi/6`$. So the three vertices of the standard face can be matched to (2), and the other faces are determined successively by crossing edges. The upper and lower boundaries of the resulting strip consist of the geodesic segments between adjacent vertices of the two rows. The geodesic containing a lower side has the equation

```math
\sin y=-\sin\beta\cosh(x-(n+1/2)\ell),
```

and for an upper side it is $`\sin y=\sin\beta\cosh(x-n\ell)`$. The strip is the intersection of all the corresponding inner half-planes, hence hyperbolically convex, and its interior angle at each boundary vertex is $`3\pi/6=\pi/2`$. Its interior contains the real axis. Face by face, the development $`w`$ maps the interior of the strip conformally onto $`0<\mathop{\mathrm{Im}}\nolimitsw< h`$.

### 2.2. The sector containing the two strips

Let $`V`$ be the union of $`T`$ and its three edge-neighbours. The three medians of the central face, extended, divide the disk into six sectors of angle $`\pi/3`$. Let $`p`$ be the centre of the disk, $`P`$ the vertex 2 of $`T`$, and $`Q`$ the vertex of $`T_1`$ not on $`T`$. In the development $`P,Q`$ are $`1,1+\tau`$. Both strips (1) lie between the rays $`pP,pQ`$; we now prove this.

The first strip extends outward from the outer edge $`PQ`$ of $`T_1`$. At $`P,Q`$ the angles from the inward radius to $`PQ`$ are $`\pi/4,\pi/12`$ respectively. At both ends the strip opens outward by $`\pi/2`$, so both right angles stay on the required side of the corresponding median. By convexity the whole strip stays on these sides. The second strip extends outward from the common edge $`PE`$ of $`T_{12}`$ and $`T_{120}`$, where $`F(E)=2`$. At $`P`$ the angle from $`Pp`$ to $`PE`$ is $`5\pi/12`$, so this strip does not cross the line $`pP`$ either.

To deal with the line $`pQ`$, let the hyperbolic distances from the centre of a face to a vertex and to an edge be

```math
d_v=2\mathop{\mathrm{artanh}}\nolimits\sigma,\qquad
d_e=\mathop{\mathrm{arsinh}}\nolimits(\sinh d_v\sin(\pi/12)).
```

In the regular triangle $`T_{12}`$ the perpendicular distance from $`Q`$ to the line $`PE`$ is $`d_v+d_e`$. The line $`pQ`$ makes the angle $`\pi/6`$ with this perpendicular, which is the sum of the two half-angles of $`T_1`$ and $`T_{12}`$ at $`Q`$. If it met the line $`PE`$, the formula for hyperbolic right triangles would require the sine of this angle to be at most $`1/\cosh(d_v+d_e)<1/2`$, a contradiction. So the line $`pQ`$ does not meet the outer half-plane containing the second strip, and the second strip also stays in the sector. Neither strip enters the interior of $`V`$. The first strip lies outside the line $`PQ`$. The second strip lies outside the line $`PE`$, while the other vertex $`Q`$ of $`T_{12}`$ lies inside, and so does $`T_1`$ (at $`P`$ both of its edges point inward). Within this sector $`V`$ consists of the corresponding parts of $`T_1`$ and $`T`$, and $`T`$ lies inside both lines.

The six symmetries of the central face send this sector to the six different sectors. Hence a face meets at most two strips, and if it meets two, they have the same sign and different directions.

## 3. Moving vertices of three directions simultaneously

Fix $`t=3/400`$ and put $`u=\arcsin(3t/2)`$. For each open face $`P`$ and direction $`j`$, let $`s_j(P)`$ be the sign of the chosen strip of direction $`j`$ containing it, and zero if there is none. Crossing an edge of direction $`j`$, only $`s_j`$ can change; this is the definition of the strips. On each face the nonzero labels have the same sign, and all have absolute value one.

Let $`a_P`$ be the circumcentre of $`F(P)`$. Its three vertices, numbered by the direction of the opposite edge, are $`a_P+\epsilon_P b_j`$, where $`b_j=iR\omega^j`$ and $`\epsilon_P=1,-1`$ for upward and downward faces respectively. Leaving the new circumcentre unspecified for now, define the vectors from the new circumcentre to the three vertices to be

```math
\epsilon_P b_j e^{iu s_j(P)}. \tag{3}
```

These vectors all have length $`R`$, and their cyclic order is unchanged. The directed edge vectors they determine agree on adjacent faces. Namely, the two endpoints of the edge of direction $`j`$ are given by the other indices $`k,l`$. In the neighbouring face $`\epsilon_P`$ changes sign, the indices of the two endpoints are exchanged, and $`s_k,s_l`$ are unchanged, so taking the difference in the same direction gives the same vector.

The vectors around the boundary of each oriented face sum to zero. The underlying space of the triangulation is the simply connected disk, so summing along edge paths is independent of the path. Concretely, each simple closed edge path encloses finitely many faces, the contributions of interior edges cancel in pairs, and a general closed edge path splits into simple ones. This gives new positions of all vertices, up to a common translation. The new vertices of each face are one and the same translate of the three vectors in (3). On each closed face, compose $`F`$ with the real affine map determined by these three pairs of vertices. On a common edge the values at both endpoints agree, and affinity makes them agree along the whole edge, so we obtain a continuous map $`G`$. Choose the common translation so that $`G(0)=F(0)`$.

Let $`U_j`$ be the real rotation matrix of multiplication by $`\omega^j`$, and set

```math
d=\frac{1+2\cos u}{3}=\frac{1+2\sqrt{1-9t^2/4}}{3},\qquad
M_\pm=\begin{pmatrix}1&\mp t\\0&d\end{pmatrix}.
```

First let the nonzero labels be positive. If the three labels are equal, the linear part is a rotation. If only $`s_j=1`$, the linear part is $`U_j M_+ U_j^T`$. For $`j=0`$ the base is fixed, the apex moves horizontally by $`-R\sin u=-ht`$, and its new height is $`R(\cos u+1/2)=hd`$, which gives this formula. For a downward face everything is negated, which does not change the linear part. If only $`s_j=0`$, first factor out the common rotation $`e^{iu}`$ and then replace $`u`$ by $`-u`$; so up to a rotation on the left the linear part is $`U_jM_-U_j^T`$. When the nonzero labels are negative, replace $`u`$ by $`-u`$.

All faces are orientation preserving and nondegenerate. Going once around a vertex in the positive direction of the triangulation through its twelve face angles, the sum of the resulting positive angles is an integer multiple of $`2\pi`$, because the rays close up. As $`u`$ in (3) increases continuously from zero to the chosen value, the faces stay orientation preserving and nondegenerate, so this sum stays equal to $`4\pi`$. In each angle the affine homeomorphism maps a neighbourhood onto the corresponding sector, so $`G`$ has local degree two at each vertex.

## 4. Straightening, and control of arbitrary centres

On any compact subdisk, $`G`$ consists of finitely many smooth pieces with equal traces on common edges, so $`G\in W^{1,2}_{\mathrm{loc}}`$ and its weak derivative is the facewise derivative. The finitely many invertible orientation-preserving matrices of the previous section ensure that $`\mu=G_{\bar z}/G_z`$ satisfies $`\|\mu\|_\infty<1`$; we set it to zero on the null set where it is undefined. By [Ahlfors and Bers, Theorems 5 and 6](https://doi.org/10.2307/1970141) there is a quasiconformal self-homeomorphism $`K`$ of the disk fixing $`0`$ with $`K_{\bar z}=\mu K_z`$, and

```math
H=G\circ K^{-1}
```

is holomorphic. In the set $`V`$ of Section 2 all three labels are zero, so $`G=F`$ on $`V`$ and $`K`$ is conformal near $`0`$. Writing $`k=|K'(0)|>0`$, we have $`|H'(0)|=c_*/k`$.

Take any univalent disk of $`H`$ and the corresponding holomorphic inverse branch $`\psi`$ on it. Let $`y`$ be its centre, and take a closed face containing $`K^{-1}\psi(y)`$. Its image under $`G`$ is a closed triangle of circumradius $`R`$. If $`b_i`$ are its vertices, $`a`$ its circumcentre and $`\lambda_i`$ the barycentric coordinates of $`y`$, then

```math
\sum_i\lambda_i|y-b_i|^2=R^2-|y-a|^2.
```

So some vertex $`b`$ satisfies $`|y-b|\le R`$. If the radius of the disk were greater than $`R`$, the whole segment $`[y,b]`$ would lie in the disk. The inverse of $`G`$ on this closed face followed by $`K`$ gives a continuous lift of this segment, which agrees with $`\psi`$ at the starting point. The set of parameters where the two lifts agree is closed and open, openness coming from the local invertibility of $`H`$ at every value of $`\psi`$. Hence $`\psi(b)`$ is the image under $`K`$ of a vertex, where $`H`$ has local degree two, contradicting $`H\circ\psi=\mathrm{id}`$. Therefore, for

```math
f=\frac{H-H(0)}{H'(0)}
\quad\text{we have}\quad B_f\le\frac R{|H'(0)|}=Ak. \tag{4}
```

## 5. Estimating the normalization with a truncated logarithm

Put $`g(z)=-\log|z|`$ and define the matrix, which exists almost everywhere,

```math
L=(\det DG)(DG)^{-1}(DG)^{-T}
  =(\det DK)(DK)^{-1}(DK)^{-T}.
```

The second equality follows from $`G=H\circ K`$ and the cancellation of the nonzero conformal factor. The matrix $`L`$ is bounded and equals the identity $`I`$ on $`V`$. We first prove

```math
\log k\ \le\ J:=\frac1{2\pi}\int_{\mathbb D}
(\nabla g)^T(L-I)\nabla g\,dA. \tag{5}
```

Let $`m=\log(1/\varepsilon)`$ and $`v=\min(g,m)\circ K^{-1}`$. By the change of variables and the chain rule (Ahlfors and Bers, Theorem 5), for sufficiently small $`\varepsilon`$

```math
\int_{\mathbb D}|\nabla v|^2\,dA
=\int_{\varepsilon<|z|<1}(\nabla g)^T L\nabla g\,dA
=2\pi(m+J).
```

Let $`\rho_\varepsilon=\min_{|z|=\varepsilon}|K(z)|=k\varepsilon+O(\varepsilon^2)`$. Then $`K(\{|z|\le\varepsilon\})`$ contains the concentric closed disk of radius $`\rho_\varepsilon`$. Hence $`v`$ equals $`m`$ on $`|w|=\rho_\varepsilon`$ and tends to zero at the unit circle, the latter because $`K`$ is a self-homeomorphism of the disk. $`v`$ is continuous and locally in $`W^{1,2}`$; on any compact annulus, polar coordinates and one-dimensional slices show that it is locally absolutely continuous on almost every ray. The Cauchy–Schwarz inequality along these rays gives $`m^2\le\log(1/\rho_\varepsilon)\int_{\rho_\varepsilon}^1|\partial_r v|^2r\,dr`$, and integrating,

```math
2\pi(m+J)\ \ge\ 
\frac{2\pi m^2}{\log(1/\rho_\varepsilon)}
=\frac{2\pi m^2}{m-\log k+o(1)}.
```

Dividing both sides by $`2\pi`$, subtracting $`m`$ and taking the limit gives (5).

Write $`\langle a,b\rangle=(2\pi)^{-1}\int a\cdot b\,dA`$ for the inner product of real vector fields, and $`\|\cdot\|`$ for the norm. For any smooth real function $`\psi`$ with compact support in $`\mathbb D\setminus\{0\}`$, use instead $`v=(\min(g,m)+\psi)\circ K^{-1}`$. The inner and outer boundary values are unchanged, and $`\langle\nabla g,\nabla\psi\rangle=0`$. The same argument gives

```math
\log k\le J+2\langle(L-I)\nabla g,\nabla\psi\rangle+
\langle L\nabla\psi,\nabla\psi\rangle . \tag{5a}
```

By approximation with smooth compactly supported functions, this also applies to sums of $`H^1_0`$ functions on finitely many open disks that avoid the centre and whose closures lie in the disk, each function extended by zero outside its disk.

## 6. Exact addition of the first-order terms

Let $`Q(z)`$ be the rotation matrix of multiplication by $`F'(z)/|F'(z)|`$, $`S=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)`$, and $`S_j=U_j S U_j^T`$. Then $`\sum_{j=0}^2 S_j=0`$, because traceless symmetric matrices rotate by the double angle under conjugation by rotations. By Section 3,

```math
(\det M_\pm) M_\pm^{-1}M_\pm^{-T}
=\begin{pmatrix}d+t^2/d&\pm t/d\\ \pm t/d&1/d\end{pmatrix}.
```

Let $`\mathcal U`$ be the union of the twelve chosen strips and $`\chi`$ its indicator function. If a face lies in only one strip, let $`j`$ and $`\epsilon`$ be the direction and sign of that strip. If it lies in two strips, let $`j`$ be the missing direction and $`\epsilon`$ the negative of the common sign. On $`\mathcal U`$ let $`P_\parallel`$ be the orthogonal projection onto the direction $`Q^TU_j(1,0)^T`$, and let it be zero outside. Set

```math
\mathcal B=Q^T\left(\sum_{j=0}^2 s_j S_j\right)Q,\qquad
a_t=\frac{1-d}{dt^2},\qquad b_t=\frac{1-d^2-t^2}{dt^2}.
```

On $`\mathcal U`$ we have $`\mathcal B=\epsilon Q^TS_jQ`$. Since $`DF=|F'|Q`$, the scalar and the leftmost rotation cancel in $`L`$. Substituting the matrix above gives

```math
L=I+\frac{t}{d}\mathcal B+t^2(a_t\chi I-b_tP_\parallel).
\tag{6}
```

Direct substitution of $`t=3/400`$ gives $`0.75< a_t<0.7501`$, $`0.5< b_t<0.501`$ and $`\|L\|_{\rm op}\le 1+t/d+a_tt^2<1.008`$.

Let $`a=Q\nabla g`$. For a strip $`U`$ of direction $`j`$, take the coordinate $`w=\lambda F+\text{const}`$ in which the strip is horizontal, where $`\lambda=\pm\omega^{-j}`$. Put

```math
q(U)=\frac1{2\pi}\mathop{\mathrm{Im}}\nolimits
 \int_U\frac{\overline{w'(z)}}{w'(z)z^2}\,dA(z).
```

Writing vectors as complex numbers gives $`a^TS_j a=-\mathop{\mathrm{Im}}\nolimits(\overline{w'(z)}/(w'(z)z^2))`$. Rotating a strip does not change $`q`$, and reflecting it changes the sign of $`q`$, because the source and the planar development undergo the corresponding rotation or reflection together. The labels of the reflected images also change sign, so (6) gives

```math
J=-\frac{6t}d\left(q(U^{(1)})+q(U^{(2)})\right)+t^2(a_tW-b_t X),
\quad
W=\frac1{2\pi}\int_{\mathcal U}\frac{dA(z)}{|z|^2},\quad
X=\|P_\parallel\nabla g\|^2 . \tag{7}
```

## 7. The contribution of a strip, computed along its hyperbolic axis

### 7.1. Position of the zero in axis coordinates

In the coordinates of Section 2.1 the base of the standard face is $`[0,1]`$, and its centre is $`s=\ell/2-i\gamma`$, where

```math
\sin\gamma=\tanh(\mathop{\mathrm{artanh}}\nolimits(\sin\beta)-d_e).
```

This is obtained by going up a distance $`d_e`$ along $`x=\ell/2`$ from the midpoint of the base. Let $`Z=\exp(s-\ell/2)`$; the reflection in the circle containing the base is

```math
r(Z)=-iB_0+\frac{B_0^2-1}{\bar Z-iB_0},\qquad B_0=1/\sin\beta .
```

In this standard chart the half-turn about the midpoint of the base is $`Z\mapsto r(1/\bar Z)`$, and the half-turns about the midpoints of the other two edges are $`s\mapsto3\ell/2-s`$ and $`s\mapsto\ell/2-s`$. The last two hold because the midpoints of the two slanted edges are $`3\ell/4`$ and $`\ell/4`$ on the real axis.

For the first and second strips take $`T_{12},T_{120}`$, respectively, as the standard face. To find the position of the centre of the disk in the standard chart, for the first strip one applies $`g_2g_1`$ and then lowers the numbering by $`2`$, that is, applies $`g_0g_2`$ in the standard chart. For the second strip one applies $`g_0g_2g_1`$. So the $`Z`$-coordinates of the centre of the disk are, respectively,

```math
P_1=r(e^{\ell/2+i\gamma}),\qquad
P_2=r(e^{\ell-i\gamma}),\qquad
u_j=\ell/2+\log|P_j|,\qquad v_j=-\arg P_j . \tag{8}
```

When treating a single strip below we write $`u_*=u_j,\ v=v_j`$; in both cases $`\alpha< v<\pi/2`$. Mapping the right half-plane of $`e^s`$ back to the coordinate $`z`$ of the unit disk gives, up to a factor of modulus $`1`$, $`(Z-P_j)/(Z+\bar P_j)`$. Hence

```math
\frac{d\log z}{ds}=K_v(s-u_*),\qquad
K_v(x)=\frac{\cos v}{\sinh x+i\sin v}.
```

### 7.2. From the area integral to a one-dimensional integral

Let $`D(s)=dw/ds`$ and $`N(s)=1/D(s)`$. $`D`$ is holomorphic in $`|\mathop{\mathrm{Im}}\nolimitss|<\pi/2`$, has no zeros in the strip of triangles, and has period $`\ell`$, since $`w(s+\ell)=w(s)+1`$. Changing variables in the flat coordinate gives

```math
q(U)=\frac1{2\pi}\mathop{\mathrm{Im}}\nolimits\int_{0<\mathop{\mathrm{Im}}\nolimits w< h}
 \left(\frac{d\log z}{dw}\right)^2dA(w)
=\frac h{2\pi}\mathop{\mathrm{Im}}\nolimits\int_{\mathbb R}K_v(x-u_*)^2 N(x)\,dx .\tag{9}
```

Indeed, the original integral converges absolutely, because the strip stays away from the centre of the disk. The preimage of any flat horizontal line and the axis $`y=0`$ are both curves repeating with each period, lying in the interior of the strip. Integrating the holomorphic differential $`(d\log z/dw)^2dw=K_v(s-u_*)^2N(s)\,ds`$ along the two curves, the contour can be closed at both ends by periodic translates of a fixed compact connecting arc. $`N`$ is uniformly bounded on these arcs and $`K_v^2`$ decays exponentially at both ends, so the two integrals are equal. Integrating over the height gives (9).

### 7.3. Fourier coefficients of the reciprocal

Let $`\kappa=2\pi/\ell`$ and write $`D(x)=\sum d_n e^{in\kappa x}`$, $`N(x)=\sum c_n e^{in\kappa x}`$ on the real axis. Both series converge absolutely. By the symmetry of the triangles,

```math
w(-\bar s)=-\overline{w(s)},\qquad
w(\bar s+\ell/2)=\overline{w(s)}+\tau.
```

So all coefficients are real, $`d_{-n}=(-1)^n d_n,\ c_{-n}=(-1)^n c_n`$, and $`d_0=1/\ell`$. We shall prove

```math
0.03814< c_1<0.03818,\quad 0.00095< c_2<0.00102,\quad
|c_n|<0.004\quad(n\ge3).\tag{10}
```

First we estimate $`D`$. Every point is within distance $`d_v`$ of some vertex of its face; to see this, divide the face into six small triangles by its centre and the midpoints of its edges, and use the convexity of hyperbolic balls. The open ball of radius $`d_v+d_e`$ about that vertex lies in the twelve faces around it, since the perpendicular distance to each opposite edge is $`d_v+d_e`$. So the development of the hyperbolic ball of radius $`d_e`$ about the point under consideration lies in the closed unit disk about the image of that vertex. Applying the Cauchy estimate at the centre of this ball, first moving the centre to the origin of the unit disk and then changing back to $`s`$, we get

```math
|D(x+iy)|\le\frac{1}{2\tanh(d_e/2)\cos y}<\frac{2.2}{\cos y}.
```

Moving the path of integration of the Fourier coefficients to $`y=\pm1.44`$ gives $`|d_n|\le17p^{|n|}`$ for $`n\ne0`$, where $`p=0.00434`$.

The slanted edge joining $`-i\alpha`$ and $`\ell/2+i\alpha`$ has tangent argument $`\vartheta=\arctan(\sin\alpha/\sinh(\ell/4))`$ at $`s=\ell/4`$. Indeed, in the $`\exp(s-\ell/4)`$ plane the circle containing this edge has centre $`i\sinh(\ell/4)/\sin\alpha`$ and passes through $`1`$. In the development the slanted edge has argument $`\pi/3`$. Let $`m_0=\tan(\vartheta-\pi/3)`$; then $`\mathop{\mathrm{Im}}\nolimitsD(\ell/4)=-m_0\mathop{\mathrm{Re}}\nolimitsD(\ell/4)`$. The second relation comes from the centre of the standard face. There $`dw/ds`$ is a positive real number (the vertical median pointing up corresponds to the upward direction in the plane), with value $`f_c=c_* /(2\cos\gamma)`$. Let $`\eta=\kappa\gamma`$. Substituting into $`D(\ell/4)`$ and $`D(\ell/2-i\gamma)`$ respectively and pairing frequencies gives

```math
\begin{aligned}
d_1-m_0 d_2&=-m_0/(2\ell)+e_1,&
|e_1|&\le17p^3/(1-p)<1.41\cdot10^{-6},\\ 
-\sinh(\eta)d_1+\cosh(2\eta)d_2&=(f_c-1/\ell)/2+e_2,&
|e_2|&\le17p_*^3/(1-p_*)<1.79\cdot10^{-5},\qquad p_*=pe^\eta.
\end{aligned}
```

The first line uses $`0< m_0<1`$, and that odd frequencies contribute only to the imaginary part and even frequencies only to the real part. We solve this system of two linear equations in interval arithmetic. Let $`\zeta=e^{i\kappa x}`$ and write

```math
\ell D=1+Y+Z_1,\qquad
Y=\ell\{d_1(\zeta-\zeta^{-1})+d_2(\zeta^2+\zeta^{-2})\}.
```

The sums of the absolute values of the coefficients of the two terms are bounded by $`y_0=2\ell(|d_1|+|d_2|)`$ and $`z_0=34\ell p^3/(1-p)`$ respectively, and $`y_0+z_0<0.047`$. The sum of the absolute values of the coefficients is submultiplicative, so the difference between $`N`$ and $`\ell\sum_{k=0}^5(-Y)^k`$ has absolute coefficient sum at most

```math
\ell\left(\frac{z_0}{(1-y_0-z_0)^2}+
\frac{y_0^6}{1-y_0}\right)<8.6\cdot10^{-6}.
```

Taking the first two positive-frequency coefficients of this Laurent polynomial and adding the error gives the first two bounds in (10). For the remaining coefficients we use $`\ell(z_0+0.047^2/(1-0.047))<0.004`$.

### 7.4. Integrals of the kernel

For $`n\ge1`$ put $`\nu=n\kappa`$ and let

```math
L_n(v)=\frac{(\nu-\tan v)e^{-\nu v}+(\nu+\tan v)e^{-\nu(\pi-v)}}
{1-e^{-2\pi\nu}}.
```

Then

```math
\int_{\mathbb R}K_v(x)^2e^{-i\nu x}\,dx=-2\pi L_n(v),\qquad
\int_{\mathbb R}K_v(x)^2e^{i\nu x}\,dx=-2\pi e^{-\pi\nu}L_n(v).
```

For the first formula, move the line of integration down by $`2\pi i`$, passing the two double poles $`-iv`$ and $`-i(\pi-v)`$. The coefficients of the double-pole terms of $`K_v^2`$ are both $`1`$, and the residues are $`i\tan v,-i\tan v`$ respectively. For the second, move it up by $`\pi i`$ using $`K_v(x+i\pi)^2=K_v(-x)^2`$; there are no poles in between. The integral of the zero frequency is real. Hence (9) gives

```math
q(U)=h\sum_{n\ge1} c_n\bigl((-1)^n-e^{-\pi n\kappa}\bigr)L_n(v)
\sin(n\kappa u_*). \tag{11}
```

Let $`r=e^{-\kappa v}`$. For $`n\ge3`$ we have $`n\kappa>\tan v`$ and $`(1+e^{-\pi n\kappa})L_n(v)<2.01n\kappa r^n`$, so the tail of the series has absolute value at most

```math
0.004h\cdot 2.01\kappa r^3(3-2r)/(1-r)^2 .
```

The coordinates (8) and the quantity used in the tail estimate are as follows.

| Quantity | First strip | Second strip |
|---|---:|---:|
| $`u_j`$ | $`(1.11529874,1.11529876)`$ | $`(1.33550075,1.33550078)`$ |
| $`v_j`$ | $`(1.26457215,1.26457218)`$ | $`(1.36777928,1.36777932)`$ |
| $`2.01\kappa r^3(3-2r)/(1-r)^2`$ upper bound | $`0.00001372`$ | $`0.00000425`$ |

The intervals solved from the two equations for $`d_1,d_2`$ above directly give enclosures of $`c_1,c_2`$. Substituting them into the first two terms of (11) and subtracting the tail bounds of the two strips gives

```math
q(U^{(1)})+q(U^{(2)})>0.00045706. \tag{12}
```

## 8. Logarithmic area of the deformed region

In the standard chart of the second strip let $`B_n=e^{n\ell-i\alpha}`$ and $`H_n=e^{(n+1/2)\ell+i\alpha}`$. The intersection of the two strips is the geodesic quadrilateral $`\mathcal R`$ with vertices $`B_0,B_1,H_1,H_0`$. In fact it consists of the two faces $`T_{120}`$ and $`T_{1201}`$, both of which belong to both strips. The two edges that are horizontal in the development lie on the boundary of the second strip, and the other two edges on the boundary of the first strip. By the convexity of the two strips, the intersection is also contained in the quadrilateral bounded by these four edges. Let $`W_1,W_2,W_{\mathcal R}`$ be $`(2\pi)^{-1}\int |z|^{-2}\,dA`$ over the two strips and over this quadrilateral; then $`W=6(W_1+W_2-W_{\mathcal R})`$.

Each of these integrals is given by the counterclockwise boundary integral $`(2\pi)^{-1}\int\log|z|\,d\arg z`$, since $`d\log|z|\wedge d\arg z=|z|^{-2}dA`$. We use the same notation $`B_n,H_n`$ in the chart of each strip. First take only the lower edges $`B_n\to B_{n+1}`$ and the upper edges $`H_n\to H_{n-1}`$, $`-5\le n\le5`$. To control the remaining edges, let $`L_0=7.8`$; then $`11\ell/2-\max u_j>L_0`$. For $`|x-u_j|\ge L\ge L_0`$ and $`|y|\le\alpha`$, Section 7.1 gives

```math
\begin{aligned}
g&=\mathop{\mathrm{artanh}}\nolimits
\frac{\cos v\cos y}{\cosh(x-u_j)+\sin v\sin y}<0.65e^{-L},\\ 
|K_v(s-u_j)|&\le \frac{\cos v}{\cos\alpha\sinh L}<1.1e^{-L}.
\end{aligned}
```

Here the argument of the inverse hyperbolic tangent in the first line is less than $`0.64 e^{-L}`$. So when the strip is cut off at both ends by vertical lines, the integrals over the cuts tend to zero. The Euclidean length of each edge in the $`s`$-coordinate is at most the hyperbolic edge length $`\mathop{\mathrm{arcosh}}\nolimitsC<2.56`$, and on the four chains of omitted edges one can use $`L=L_0+j\ell`$, $`j\ge0`$, in turn. For each strip the omitted part has absolute value less than

```math
\frac{4\cdot0.65\cdot1.1\cdot2.56}{2\pi}
\frac{e^{-2L_0}}{1-e^{-2\ell}}<2.1\cdot10^{-7}.
```

Next we give the formula for one directed edge $`a\to b'`$. Let

```math
r_m=\tanh((\mathop{\mathrm{arcosh}}\nolimitsC)/4),\quad
\phi(w)=\frac{w-a}{w+\bar a},\quad
\Phi(w)=\frac{\phi(w)|\phi(b')|}{\phi(b')},\quad
q=\frac{\Phi(e^{u_j-iv_j})-r_m}{1-r_m\Phi(e^{u_j-iv_j})}.
```

First $`\Phi`$ sends the edge to the positive real axis, and then the real automorphism of the disk sending $`r_m`$ to zero turns the edge into $`[-r_m,r_m]`$. Since the centre of the disk is sent to $`q`$, on the edge the original coordinate $`z`$ is $`(x-q)/(1-\bar q x)`$ times a unimodular complex number. Divide the interval into eight equal parts and on each write $`x=x_0+\Delta y`$, $`\Delta=r_m/8,\ -1\le y\le1`$. Take

```math
D_1=\frac{\Delta}{x_0-q},\quad D_2=\frac{-\Delta\bar q}{1-\bar q x_0},\quad
P(y)=\log|z(x_0)|+\sum_{n=1}^{64}\frac{(-1)^{n+1}}n(D_1^n-D_2^n)y^n .
```

On each part one checks directly that $`|\log|z(x_0)||<2`$ and $`|D_i|<1/2`$. So after subtracting a purely imaginary constant, $`\log z`$ differs from $`P`$ by less than $`2^{-63}/65`$, and its derivative in $`y`$ by less than $`2^{-63}`$. Since $`|P|<4,\ |P'|\le2`$, using $`\int_{-1}^1\mathop{\mathrm{Re}}\nolimitsP\,\mathop{\mathrm{Im}}\nolimitsP'\,dy`$ on each part makes an error less than $`10^{-16}`$. Odd powers integrate to zero, and the even power $`y^n`$ integrates to $`2/(n+1)`$.

The polynomial integrals over the three groups of edges, divided by $`2\pi`$, are the following numbers, each listed decimal having error less than $`10^{-12}`$.

```math
0.0737004350035,\qquad 0.0337073029160,\qquad 0.0239506065060.
```

Together with the tails of the two strips and the polynomial truncation errors, this gives

```math
W<0.500746 . \tag{13}
```

## 9. Directions in the vertex disks

Take an orientation-preserving unit disk coordinate $`\xi`$ with a vertex of the triangulation at the origin. Let $`\rho=0.56375< r_m`$, and around each chosen vertex take $`|\xi|<\rho`$. These disks are pairwise disjoint. Indeed, the centre and the three edge midpoints divide each face into three vertex regions, whose dividing lines are perpendicular bisectors of edges. The distance from a vertex to the boundary of the union of the twelve regions assigned to it is at least half the edge length. The disks also avoid the original centre of the disk, because each of the vertices below is at distance at least $`d_v`$ from it.

### 9.1. Angular intervals

Let $`\theta=\arg\xi`$, measured from the initial direction, in the development, of the positive real ray of $`\xi`$. If the effective direction of Section 6 makes the angle $`\delta`$ with it, put

```math
H_0(\theta)=e^{2i\delta},\qquad D_0(\theta)=\epsilon H_0(\theta)
```

and set both to zero outside the deformed region. In these disks the face edges are radial lines, and the table below gives $`\chi,H_0,D_0`$.

First take $`P`$ or $`Q`$ as origin, with the positive real ray pointing to the centre of the disk. The local coordinates of the centre of the disk are then $`\sigma`$ and $`\tanh(d_v/2+d_e)=\sin\alpha`$ respectively, the latter because $`Q`$ lies on the extension of a median of the adjacent face. Angles are in units of $`\pi/12`$. On the positive-angle side of $`P`$, let $`E_j`$ be the vertex reached from $`P`$ by one edge along the $`j`$-th direction. On the positive-angle side of $`Q`$, call it $`Q_j`$ in the same way. These two sides lie in the reflected image of the original sector and in the original sector, respectively. For the neighbours obtained in this way, the local real axis is taken to point to the vertex they were reached from. If the centre of the disk has coordinate $`p_0`$ in the chart of that vertex, then in the chart of the neighbour its coordinate is

```math
p'=\frac{\mu-e^{-ij\pi/12}p_0}{1-\mu e^{-ij\pi/12}p_0},
\qquad \mu=\frac{2r_m}{1+r_m^2}.
\tag{14}
```

This is the disk automorphism moving $`e^{ij\pi/12}\mu`$ to the origin and turning the return direction into the positive real axis.

An entry $`(a,b',k',\epsilon)`$ of the table means that on $`a<12\theta/\pi< b'`$ we have $`\chi=1,\ H_0=\exp(i(k'-j)\pi/3)`$, with sign $`\epsilon`$. In the rows $`P,Q`$ take $`j=0`$, and add $`(-b',-a,-k',-\epsilon)`$ for each entry. On angular intervals not listed the three functions vanish. We take these vertices and their images under the six symmetries of the central face; the multiplicity column gives the number of distinct vertices.

| Vertex | Multiplicity | Angular intervals and directions |
|---|---:|---|
| $`P`$ | 3 | $`(3,5,3,-1),(5,9,1,1),(9,11,-1,-1)`$ |
| $`Q`$ | 3 | $`(1,7,1,1)`$ |
| $`E_5`$ | 6 | $`(-6,-2,-1,-1),(-2,0,1,1),(0,4,3,-1)`$ |
| $`E_7`$ | 6 | $`(-4,-2,3,-1),(-2,2,1,1),(2,4,-1,-1)`$ |
| $`E_9`$ | 6 | $`(-4,0,-1,-1),(0,2,1,1),(2,6,3,-1)`$ |
| $`E_{11}`$ | 6 | $`(0,6,-1,-1)`$ |
| $`Q_5`$ | 6 | $`(-4,2,1,1)`$ |
| $`Q_7`$ | 6 | $`(0,6,1,1)`$ |

To check this table: at $`P`$, in the development the direction to the centre of the central face is at $`150^\circ`$, the direction to $`Q`$ at $`60^\circ`$, and the direction to the $`E`$ of Section 2.2 at $`0^\circ`$. Local degree two halves the turning angle of rays in the source disk. So on the reflected positive-angle side the two strips occupy $`(3,9),(5,11)`$, the planar edge directions relative to the base direction are $`90^\circ,-30^\circ`$ (mod $`180^\circ`$), and both strips have negative sign. On the overlap we use the third direction $`30^\circ`$ with positive sign. At $`Q`$, the directions to the centre of the disk and to $`P`$ in the development are at $`-150^\circ,-120^\circ`$, so the first strip occupies $`(1,7)`$ on the positive side, with direction $`30^\circ`$ and positive sign.

On reaching a neighbour along the $`j`$-th ray, the return direction in the development is turned by $`j\pi/6`$ modulo $`\pi`$ relative to the original base direction, so $`j`$ is subtracted in the double-angle exponent. At each of its vertices a strip occupies three consecutive face angles, an interval of length $`6`$, both ends of which are developed edges parallel to the strip. Specifically, if the interval of a strip at the origin is $`(a,a+6)`$ and we go to the neighbour along $`j`$, with $`j=a,a+2,a+4,a+6`$, then the interval of that strip at the neighbour is $`(a-j,a-j+6)`$ when $`a< j< a+6`$, and $`(-6,0),(0,6)`$ at the ends $`j=a,a+6`$ respectively. In the interior case this is determined by the requirement that the interval contain the return ray and that both its ends agree with the direction of the strip; in the end cases, by the exchange of left and right on returning along an edge.

In each sector, $`P`$ and the $`E_5,E_7,E_9`$ on that side (taking reflected images where necessary) are all the vertices of the common quadrilateral of Section 8, $`E_{11}`$ lies only in the second strip, and $`Q_5,Q_7`$ lie only in the first strip. Specifically, in the first strip the edge from $`Q`$ towards $`P`$ and the next edge point to $`P`$ and to another vertex of the common quadrilateral, and the remaining two point to $`Q_5,Q_7`$, which lie outside the quadrilateral by the two rows of vertices (2) of the strip. So no influence of the other strip is missed at these neighbours. They all lie in the interior of the sector (at $`P,Q`$ the boundary rays of the strips fall strictly inside the corresponding medians), so the multiplicities are as in the table. Under reflection the signs reverse as well, so that (6) and the gradient field transform as coordinates under the reflection, and the real energies used are unchanged.

### 9.2. Local estimate of the derivative of the development

First let the positive real axis of $`\xi`$ run along any incident edge. A rotation by $`\pi/6`$ about the vertex corresponds to a rotation by $`\pi/3`$ in the development, and the reflection in this edge also corresponds to a reflection in the plane, so

```math
F'_\xi=c\,\xi A_0(\xi),\qquad A_0(\xi)=1+\sum_{n\ge1}f_n\xi^{12n},\quad f_n\in\mathbb R .
```

By symmetry $`|c|`$ does not depend on the vertex. Let $`M=\sup(1-|z|^2)|F'(z)|`$; by the symmetries between faces it is attained on a compact closed face, and its definition is the same in every disk coordinate. The Cauchy estimate for $`F'_\xi`$ on the circle whose squared radius is $`(12n+1)/(12n+3)`$ gives

```math
|c f_n|\le e(6n+3/2)M.
```

By the covering in Section 7.3 every point can be reached with $`|\xi|\le\sigma`$. Using $`\sum_{n\ge1}e(6n+3/2)\sigma^{12n}<0.05`$ and $`\max_{0\le r\le1} r(1-r^2)=2/(3\sqrt3)`$ we get $`M\le 2(|c|+0.05M)/(3\sqrt3)`$, so $`M<0.393|c|`$.

The half-turn about an edge midpoint fixes $`\xi=r_m`$ and preserves $`(1-|\xi|^2)|F'_\xi|`$, whose first derivative therefore vanishes at this point. Differentiating along the real radius gives

```math
(1-3r_m^2)+\sum_{n\ge1}f_n r_m^{12n}\big(1+12n-(3+12n)r_m^2\big)=0 .
```

Write $`a_1=-(1-3r_m^2)/(13-15r_m^2)`$ and $`T_j=0.393e\sum_{n\ge2}n^j(6n+3/2)r_m^{12n}`$. Then $`T_0<0.000016`$ and

```math
|f_1r_m^{12}-a_1|
\le |a_1|T_0+\frac{12(1-r_m^2)T_1}{13-15r_m^2}<0.000031 .
```

Return to the coordinates of the table. In the rows $`P,Q`$ the real axis runs along a median of a face, so angles are shifted by $`\pi/12`$ and $`f_n`$ must be multiplied by $`(-1)^n`$. Put $`\xi=\rho x e^{i\theta}`$ and $`a_* = a_1(\rho/r_m)^{12}`$, and reverse the sign of $`a_*`$ in the rows $`P,Q`$. Write

```math
S_0=1+a_*x^{12}(e^{-12i\theta}-e^{12i\theta}).
```

On $`0\le x\le1`$ the modulus of $`A_0-1`$ is less than $`0.0057`$, and it differs from $`a_* x^{12}e^{12i\theta}`$ by less than $`0.000047`$. Hence

```math
\left|\frac{\bar A_0}{A_0}-S_0\right|
\le 2\cdot0.000047+\frac{2\cdot0.0057^2}{1-0.0057}<0.000161 .
\tag{15}
```

## 10. Test functions with zero boundary values

### 10.1. The vector field

We use gradients and area in the coordinate $`\xi`$, and write real vectors as complex numbers. The stretching of a conformal change of variables cancels against the area factor, so the inner products in (5a) and (7) can be computed disk by disk in local coordinates, with the matrices conjugated by the rotation of coordinates. Let $`p'`$ be the local coordinate of the centre of the disk, and write

```math
G_1(\xi)=\frac1{p'-\xi}-\frac{\bar p'}{1-\bar p'\xi},\qquad
G_N=\sum_{n=0}^{N} g_n x^n e^{in\theta},\qquad
g_n=\big((p')^{-n-1}-(\bar p')^{n+1}\big)\rho^n .
```

Since $`g=-\log|(\xi-p')/(1-\bar p'\xi)|`$, $`\nabla g`$ is $`\overline{G_1}`$. Take $`N=240`$ in the row $`P`$ and $`N=64`$ in the other rows. By (14) and geometric series,

```math
|G_1-G_N|\le\frac{(\rho/|p'|)^{N+1}}{|p'|-\rho}+\frac{\rho^{N+1}}{1-\rho}<10^{-6}.
\tag{16}
```

Let $`\mathbf b=(L-I)\nabla g/t`$. We write this field by its polar components $`b_r+i b_\theta`$, that is, the complex number in Cartesian coordinates multiplied by $`e^{-i\theta}`$. In Cartesian coordinates the projection axis is at the angle $`\delta-\theta-\arg A_0`$, because the initial direction of the positive real axis in the development is $`\arg c`$. A line at angle $`\nu`$ in the plane corresponds to the reflection $`v\mapsto e^{2i\nu}\bar v`$, and the projection onto this line is the average of this reflection and the identity. Moreover $`S`$ corresponds to $`v\mapsto i\bar v`$. So (6) gives

```math
\mathbf b=
\left(\frac{iD_0}d-\frac{tb_t}2 H_0\right)e^{-3i\theta}
\frac{\bar A_0}{A_0}G_1
+t(a_t-b_t/2)\chi e^{-i\theta}\overline{G_1}.
\tag{17}
```

Let $`\mathbf b_0`$ be the result of replacing $`\bar A_0/A_0,G_1`$ in (17) by $`S_0,G_N`$. Let $`\int_*`$ denote integration with respect to $`dA(\xi)/(2\pi)`$ over all the chosen disks, summed. Put

```math
X_0=\frac12\int_*\big(\chi|G_N|^2+
\mathop{\mathrm{Re}}\nolimits(H_0 e^{-2i\theta}S_0 G_N^2)\big).
\tag{18}
```

Substituting the exact quantities into (18) gives the part of $`X`$ in these disks, and the contribution outside them is nonnegative. By (13), (15), (16), with $`e_g=10^{-6}\rho\sqrt{21}`$ ($`42`$ disks in all) and $`e_s=0.000161`$,

```math
\begin{aligned}
X&\ge X_0-(2\sqrt W+e_g)e_g-e_s(\sqrt W+e_g)^2/2>X_0-0.00006,\\ 
\|\mathbf b-\mathbf b_0\|_*
&\le (1/d+tb_t/2)(e_s(\sqrt W+e_g)+e_g)+t(a_t-b_t/2)e_g<0.00014.
\end{aligned}\tag{19}
```

Here we used $`\|\chi G_1\|_*\le\sqrt W`$, where $`\|\ \|_*`$ is restricted to these disks.

### 10.2. Potentials for each angular frequency

Let $`B_m(x)`$ be the coefficient of $`e^{im\theta}`$ of $`\mathbf b_0`$ in polar components, $`m\in\mathbb Z`$; it is a polynomial in $`x`$. On each disk we now give a real function $`\varphi`$ such that the gradient $`V_*`$ of its extension by zero satisfies $`\langle\mathbf b_0,V_*\rangle=\|V_*\|^2`$. We construct it separately for each angular frequency, and then sum over disks and frequencies.

For the radial term take $`\rho f(x)`$ with $`f(1)=0,\ f'=\mathop{\mathrm{Re}}\nolimitsB_0`$; its contribution to the squared gradient norm is

```math
E_{(0)}=\rho^2\int_0^1(\mathop{\mathrm{Re}}\nolimitsB_0)^2 x\,dx.
```

For $`1\le m\le96`$ take $`\rho\mathop{\mathrm{Re}}\nolimits(f(x)e^{im\theta})`$. Let $`h_m=f'+mf/x`$, so that

```math
f(x)=x^{-m}\int_0^x y^m h_m(y)\,dy,\qquad
\int_0^1 y^m h_m(y)\,dy=0 .
```

The second equality is exactly the condition $`f(1)=0`$. The polar components of the gradient are

```math
\frac12\left((f'-mf/x)e^{im\theta}+\overline{h_m}e^{-im\theta}\right).
```

Since $`f(0)=f(1)=0`$, the integral of $`4m\mathop{\mathrm{Re}}\nolimits(f'\bar f)`$ vanishes, so the squared gradient norm is $`\rho^2\int_0^1|h_m|^2x\,dx/2`$. The real inner product with $`\mathbf b_0`$ is $`\rho^2\mathop{\mathrm{Re}}\nolimits\int_0^1 J_m\overline{h_m}x\,dx/2`$, where substituting $`f`$ and changing the order of integration gives

```math
J_m(x)=B_m(x)+\overline{B_{-m}(x)}
       -2m x^{m-1}\int_x^1 y^{-m}B_m(y)\,dy .
```

Take $`h_m=J_m-2m x^{m-1}\int_0^1 J_m(y)y^m\,dy`$, which is exactly $`J_m`$ with the $`x^{m-1}`$ direction removed; then the inner product equals the squared gradient norm. These $`h_m`$ are polynomials plus a constant multiple of $`x^{m-1}\log x`$, so $`f=O(x(1+|\log x|))`$, the change of the order of integration is absolutely convergent, and the potential indeed belongs to $`H^1_0`$. The contribution of this frequency is

```math
E_{(m)}=\frac{\rho^2}{2}
\left(\int_0^1|J_m|^2x\,dx-2m\left|\int_0^1J_m x^m\,dx\right|^2\right).
\tag{20}
```

Gradients of different frequencies are orthogonal. Let $`E_0`$ be the sum of these contributions over all disks. Taking $`\nabla\psi=-tV_*/1.008`$ in (5a), we get from (19) and $`\|L\|_{\rm op}<1.008`$

```math
\log k\le J-\frac{t^2}{1.008}
 \left(E_0-2\cdot0.00014\sqrt{E_0}\right).
\tag{21}
```

### 10.3. Numerical values of the finite integrals

We now give the details for recomputing (18) and (20). For a piecewise constant function $`T`$ from the table write $`[T]_q=(2\pi)^{-1}\int_0^{2\pi}T(\theta)e^{iq\theta}\,d\theta`$. The indicator function of an interval $`(a,b')`$ gives $`(b'-a)/24`$ for $`q=0`$ and $`(e^{i q b'\pi/12}-e^{i q a\pi/12})/(2\pi i q)`$ otherwise. Let $`C_q=[iD_0/d-tb_tH_0/2]_q`$. Then

```math
B_m(x)=\sum_{n=0}^{N} x^n\left\{
g_n\left(C_{n-3-m}+a_* x^{12}(C_{n-15-m}-C_{n+9-m})\right)
+t(a_t-b_t/2)\bar g_n[\chi]_{-n-1-m}\right\}.
```

If $`B_m=\sum_n b_{mn}x^n`$, then, since any multiple of $`x^{m-1}`$ may be subtracted from $`J_m`$ in (20), one may use

```math
\sum_{n\ne m-1}\left(\frac{n+m+1}{n-m+1}b_{mn}
   +\overline{b_{-m,n}}\right)x^n
 +2m b_{m,m-1}x^{m-1}\log x .
```

Term by term we use $`\int_0^1 x^n(\log x)^j dx=(-1)^j j!/(n+1)^{j+1}`$, $`j=0,1,2`$. Also let $`s_n=\sum_{k+l=n}g_k g_l`$, where coefficients out of range in the sums are zero. The contribution of each disk to (18) is $`\rho^2/2`$ times the real part of

```math
\sum_{n,l=0}^{N}\frac{g_n\bar g_l[\chi]_{n-l}}{n+l+2}
+\sum_{n=0}^{2N}s_n\left(\frac{[H_0]_{n-2}}{n+2}
+a_*\frac{[H_0]_{n-14}-[H_0]_{n+10}}{n+14}\right).
```

The data in the table below include the multiplicities; the listed decimals have error less than $`10^{-9}`$.

| Vertex | $`X_0`$ | $`E_0`$ |
|---|---:|---:|
| $`P`$ | $`0.103254837`$ | $`0.051619258`$ |
| $`Q`$ | $`0.056263615`$ | $`0.020295528`$ |
| $`E_5`$ | $`0.022040152`$ | $`0.006934896`$ |
| $`E_7`$ | $`0.016956562`$ | $`0.002103959`$ |
| $`E_9`$ | $`0.006534541`$ | $`0.002151449`$ |
| $`E_{11}`$ | $`0.005384927`$ | $`0.001256799`$ |
| $`Q_5`$ | $`0.005084839`$ | $`0.001843541`$ |
| $`Q_7`$ | $`0.002152085`$ | $`0.000533113`$ |

Hence $`X_0>0.21767,\ 0.086738< E_0<0.086739`$. The finite arithmetic above and the bounds in Sections 7 to 9 can be recomputed formula by formula with [bounds.py](bounds.py) in the same directory, by running `python3 bounds.py` in an environment with `python-flint==0.9.0`. All numbers start from integers or decimal strings, and the enclosures are computed in 160-bit real and complex ball arithmetic. Numbers rounded for display in the tables are not used as inputs of the interval computations.

## 11. Conclusion

By (19), $`X>0.21761`$. Substituting (7), (12), (13) into (21) and using $`\sqrt{E_0}<0.295`$, we have

```math
\begin{aligned}
\log k &<
-6t\cdot0.00045706
+t^2\left(0.7501\cdot0.500746-\frac{0.21761}{2}
-\frac{0.086738-2\cdot0.00014\cdot0.295}{1.008}\right)\\ 
&<-6t\cdot0.00045706+0.180837t^2<-10395/10^9.
\end{aligned}
```

The last step uses $`t=3/400`$. By (4),

```math
B\le B_f< A e^{-10395/10^9}
<\frac{0.471861654}{1+10395/10^9}<0.47185675 .
```

This is an upper bound for the classical Bloch constant as defined in [entry 57a of Tao's table of optimization constants](https://teorth.github.io/optimizationproblems/constants/57a.html). $`\square`$
