# A direct quadrilateral cover for Moser's worm problem (Tao 13a)

14 December 2026

## 1. Theorem and the quadrilateral

We use the definition of entry 13a of [Tao's table of constants](https://teorth.github.io/optimizationproblems/constants/13a.html), with translations and rotations. Write $`C_{13a}`$ for the infimal area of a convex cover containing every planar curve of unit length, each curve with its own translation and rotation.

**Theorem.** There is a single convex quadrilateral $`K`$ such that for every rectifiable planar curve $`\gamma`$ of length at most $`1`$ there are $`R\in SO(2)`$ and $`b\in\mathbb R^2`$ with $`R\gamma+b\subset K`$. Its area satisfies

```math
C_{13a}\le |K|
=0.257574723012771029951990\ldots
<0.257574723012772 .
\tag{1}
```

Put $`T(r)=2r/(1-r^2)`$ and take the exact rationals

```math
\begin{aligned}
\alpha&=T\left(\frac{369935572053982755159273}{10^{24}}\right),&
\beta&=T\left(\frac{56499927566924380440651}{10^{24}}\right),\\ 
X&=\frac{180127033}{359790000},&
c_-&=\frac{998646336333913070409}{10^{21}},\qquad
c_+=\frac{9987233678537167165811}{10^{22}} .
\end{aligned}
```

Let $`t=(c_-+c_+)/2`$, $`e=(c_+-c_-)/2`$, and define

```math
K=\{(x,y):\ x\ge\alpha |y|,\quad
x-\beta y\le Xc_-,\quad x+\beta y\le Xc_+\}.
\tag{2}
```

Then $`0< \beta< \alpha`$ and $`0< \alpha e< \beta t`$. Put $`h_\pm=Xc_\pm/(\alpha+\beta)`$ and $`z=Xe/\beta`$. The four vertices, in counterclockwise order, are

```math
(0,0),\quad(\alpha h_-,-h_-),\quad(Xt,z),\quad(\alpha h_+,h_+).
```

Cutting along the diagonal from the origin to $`(Xt,z)`$ gives the exact area

```math
|K|=\frac{h_-(Xt+\alpha z)+h_+(Xt-\alpha z)}2
=\frac{X^2}{\alpha+\beta}\left(t^2-\frac{\alpha}{\beta}e^2\right).
\tag{3}
```

The squared side lengths satisfy
$`(1+\alpha^2)h_+^2>(1+\alpha^2)h_-^2>(1+\beta^2)(h_-+z)^2>(1+\beta^2)(h_+-z)^2`$. The cover is proved directly below for orientation-preserving motions. The bound (1) is below [Tanaka's direct-cover bound](https://github.com/truth-mines/moser-worm-direct-cover/blob/8c9f6fe9a80e06eeeb2981d685cf5ade3fc1513c/MoserWormDirectCover/DirectCoverBound.lean#L376-L384) $`6586486847528767067/25548294529600000000`$. Allowing reflections changes the problem, as [Tanaka's proof that Keller's quadrilateral is not a direct cover](https://github.com/truth-mines/moser-worm-direct-cover/blob/8c9f6fe9a80e06eeeb2981d685cf5ade3fc1513c/MoserWormDirectCover/KellerQuadChirality.lean#L650-L902) shows.

## 2. One common rotation and translation

For a nonempty compact convex set $`Q`$ write $`H(v)=\max_{P\in Q}v\cdot P`$. Take $`n_0=(-1,-\alpha)`$ and $`n_1=(-1,\alpha)`$. For $`\sigma=\pm1`$ put

```math
s=\sigma\beta,\qquad n_\sigma^*=(1,s),\qquad
k_0=\frac{1+s/\alpha}{2},\quad k_1=\frac{1-s/\alpha}{2}.
```

Both $`k_i`$ are positive and $`n_\sigma^*=-k_0n_0-k_1n_1`$. Given $`M\in SO(2)`$, write

```math
F_{M,\sigma}=\frac{k_0H(Mn_0)+k_1H(Mn_1)+H(Mn_\sigma^*)}{X}.
\tag{4}
```

**Lemma 1.** There is $`b`$ with $`M^\top Q+b\subset K`$ if and only if both $`F_{M,-}\le c_-`$ and $`F_{M,+}\le c_+`$.

**Proof.** The translation must satisfy $`n_i\cdot b\le-H(Mn_i)`$ for $`i=0,1`$. Equality in both determines $`b`$ uniquely. By the positive relation above, this $`b`$ minimises both values of $`n_\sigma^*\cdot b`$ at once. Substituting it into the remaining two half-plane inequalities gives the claim. $`\square`$

If $`Q`$ cannot be placed in $`K`$, then for every $`M`$ at least one sign has $`F_{M,\sigma}>c_\sigma`$. The proof chooses the later common rotations according to the signs that have already been exceeded. Giving positive weights $`w_a`$ to the terms chosen along the way, write

```math
B=\sum_a w_a c_{\sigma_a}
=t\sum_a w_a+e\sum_a \sigma_a w_a .
\tag{5}
```

In this way the difference of the intercepts and the weights carried by the two signs both enter the length inequality. We shall prove $`\sum_a w_a F_{M_a,\sigma_a}\le B`$ at the end of every possible branch.

## 3. Normalising the visiting order

First take any nonempty finite set of points of the curve, and let $`Q`$ be its convex hull. If the set is collinear, its diameter is at most $`1`$; since $`(\alpha+\beta)/2< Xc_-`$, $`K`$ contains the segment of the line $`x=\alpha/2`$ from $`y=-1/2`$ to $`1/2`$.

From now on $`Q`$ has interior points. Take a shortest open polygonal path $`V_1,\ldots,V_N`$ visiting every extreme point exactly once, and let $`\ell`$ be its length. Every extreme point belongs to the original finite set, and visiting them in the order of the curve parameter gives a path of length at most $`1`$, so $`\ell\le1`$.

This shortest path has no crossing non-adjacent edges. If two edges crossed, reversing the vertices between them and reconnecting the two broken ends would give a shorter path, by the strict triangle inequality. For every suffix with at least two points, its first two points are adjacent on the convex hull of that suffix. Otherwise the chord joining them has remaining points on both sides, so some later edge goes from one side to the other and crosses the chord inside the hull, contradicting the absence of crossings. Hence, after the first point is deleted, the second point is an endpoint of the remaining interval in the cyclic order. Each step deletes an endpoint of that interval, and the new first point is again an endpoint among the remaining points. By induction, at every step the visited extreme points form an interval in the cyclic order of the original hull.

Write $`\tau(V_i)=i`$. Starting from a generic direction, turn a pair of opposite support lines through half a turn, and compare the visit times of the two support points. The initial and final support points are exchanged, so at some switch the comparison is reversed. At the switching position, on each side the support points before and after are equal or are the two ends of one edge. The closed intervals spanned by the times before and after on the two sides intersect, and opposite support points are distinct, so the times of the two ends of an edge on one side strictly enclose the time of a support point on the other side. The argument also covers the case in which both sides change points at once.

Rotate this edge to the bottom, call its left and right ends $`P_-,P_+`$, and call the chosen opposite top support point $`P_0`$. Reading the visiting path backwards if necessary, we have

```math
\tau(P_-)< \tau(P_0)< \tau(P_+).
\tag{6}
```

Reading backwards changes only the visit numbering. Every coordinate change applied to the point set is orientation-preserving. Below, $`Q`$ still denotes the rotated hull.

## 4. Two chains of support points and the length estimate

On the right half-circle choose some outer normals in order from bottom to top, with support points $`R_1,\ldots,R_r`$. On the left half-circle choose outer normals in order from top to bottom, with support points $`L_1,\ldots,L_l`$. Each support point is an extreme point attaining the maximum, and when a direction leaves a choice we always take the same endpoint. Along the boundary of a convex polygon traversed counterclockwise the outer normal turns monotonically, so the labels are in the weak cyclic order

```math
P_-,P_+,R_1,\ldots,R_r,P_0,L_1,\ldots,L_l .
```

Labels on the same extreme point are visited at the same time. At every step the visited labels still form a cyclic interval. Put

```math
p=\#\{i:\tau(R_i)\ge\tau(P_+)\},\qquad
q=\#\{i:\tau(L_i)>\tau(P_-)\}.
```

No $`R_i`$ can be visited before $`P_0`$ is reached. Otherwise, just before $`P_0`$ is reached the visited interval contains $`P_-`$ and that $`R_i`$ but misses $`P_+`$ and $`P_0`$. When $`P_0`$ is reached, all $`L_i`$ have been visited, since the visited interval contains $`P_-`$ and $`P_0`$ and misses $`P_+`$. Hence the left labels not yet visited right after $`P_-`$ is reached are $`L_1,\ldots,L_q`$, and the right labels not yet visited just before $`P_+`$ is reached are $`R_1,\ldots,R_p`$.

Now index both chains from bottom to top as $`A_{s,0},\ldots,A_{s,n_s+1}`$, $`s=R,L`$. The right chain starts at $`P_+`$ and continues with $`R_1,\ldots,R_r`$; the left chain starts at $`P_-`$ and continues with $`L_l,\ldots,L_1`$; both end at $`P_0`$. Put $`a_R=p`$ and $`a_L=l-q`$. Then in each chain the first $`a_s`$ intermediate labels are exactly those with $`\tau\ge\tau(P_+)`$ on the right chain, or with $`\tau\le\tau(P_-)`$ on the left chain.

Assign a vector $`f_i`$ to each label, counting the label of the vertex $`P_0`$ once, and require $`\sum_i f_i=0`$. In each chain put

```math
G_s(j)=\sum_{i=0}^j f_{s,i},\qquad 0\le j\le n_s .
```

This sum includes the bottom end and excludes the top end. Suppose $`k_s\le a_s\le m_s`$ is known, and write $`I_s=[k_s,n_s]\cap\mathbb Z`$, $`O_s=[0,m_s]\cap\mathbb Z`$. Up to an overall sign, the resultant of every visited prefix belongs to the following table.

| Period | Labels taken | Vector |
|---|---|---|
| before $`P_-`$ | a visited subinterval of the left chain | $`G_L(j)-G_L(i)`$, $`i,j\in O_L`$ |
| from $`P_-`$ until before $`P_0`$ | the left bottom end and the left chain visited from below | $`G_L(j)`$, $`j\in I_L`$ |
| from $`P_0`$ until before $`P_+`$ | the right bottom end and the right chain not yet visited, from below | $`G_R(j)`$, $`j\in I_R`$ |
| from $`P_+`$ on | a subinterval of the right chain not yet visited | $`G_R(j)-G_R(i)`$, $`i,j\in O_R`$ |

The first two rows come from the visited interval. The third row uses the interval not yet visited, which at that time contains the right bottom end and at least the first $`p`$ labels of the right chain. In the fourth row the interval not yet visited can only lie within the first $`p`$ labels of the right chain. The last two rows take complements, using that the total is zero. Each row is delimited by the completed visit of an extreme point, and several labels may coincide.

**Lemma 2.** If both chains satisfy

```math
|G_s(j)|\le B\quad(j\in I_s),\qquad
|G_s(j)-G_s(i)|\le B\quad(i,j\in O_s),
\tag{7}
```

then $`\sum_i f_i\cdot A_i\le B`$.

**Proof.** Write $`S_j=\sum_{\tau(A_i)\le j} f_i`$. The table gives $`|S_j|\le B`$. Summation by parts gives

```math
\sum_i f_i\cdot A_i
=\sum_{j=1}^{N-1}S_j\cdot(V_j-V_{j+1})
\le B\ell\le B .
\tag{8}
```

$`\square`$

## 5. Eliminating the heights of the two chains

Condition (7) can be checked directly. Another formulation lets the cumulative vectors of each chain be adjusted pointwise, so that in the end only two real numbers have to be compared. It lets the second proof in Section 7 work directly with the actual normals produced by the rotations.

In each chain use as coordinate basis the horizontal unit vector pointing to that side and the upward vertical unit vector. For the left chain the sign of the abscissa is changed in both factors of each dot product, so dot products and lengths are unchanged. In each chain the heights of the support points are nondecreasing. Indeed, adjacent normals in a chain are positive multiples of $`(1,\mu_j)`$ and $`(1,\mu_{j+1})`$ with $`\mu_j< \mu_{j+1}`$. Adding the two support inequalities of these support points against each other gives $`(\mu_{j+1}-\mu_j)(A_{s,j+1}^{\,y}-A_{s,j}^{\,y})\ge0`$. The bottom and top ends satisfy the corresponding order by definition.

Summation by parts within each chain gives the identity

```math
\sum_i f_i\cdot A_i
=\sum_{s=R,L}\sum_{j=0}^{n_s}
G_s(j)\cdot(A_{s,j}-A_{s,j+1}).
\tag{9}
```

Conversely, given any cumulative vectors for the two chains, one may take $`G_s(0)`$ as the vector of the bottom end, the adjacent differences as the intermediate vectors, and the negative of the sum of the last terms of the two chains at the common top end. Before summing, chain coordinates are converted back to plane coordinates. The total is then still zero, and (9) still holds.

Since the two bottom ends are at the same height, adding $`\lambda`$ to the ordinates of all cumulative vectors of the right chain and subtracting $`\lambda`$ from those of the left chain changes (9) by $`\lambda(P_+^y-P_-^y)=0`$. Moreover, the ordinate of each $`G_s(j)`$ may be lowered independently by any nonnegative amount, which can only increase the right side of (9). So if these operations produce vectors satisfying (7), Lemma 2 bounds the original sum of dot products.

**Lemma 3 (elimination of heights).** Dropping the chain index, write $`G(j)=(x_j,y_j)`$, $`I=[k,n]`$, $`O=[0,m]`$, $`0\le k\le m\le n`$, all indices being integers. For each chain separately take $`0\le D\le B`$ such that

```math
|x_j|\le B\quad(j\in I),\qquad 0\le x_j\le D\quad(j\in O).
```

Put $`c(u)=\sqrt{B^2-u^2}`$ and $`C=c(D)`$. For each $`j`$, let $`d_j`$ be the minimum of all the applicable entries below; on the overlap all three entries are used.

```math
\begin{array}{ll}
c(x_j) & j\in I,\\ 
C+c(D-x_j),\qquad 2C+c(x_j) & j\in O .
\end{array}
\tag{10}
```

Let $`b_s=\min_j(y_j+d_j)`$. If $`b_R+b_L\ge0`$, then (7) can be achieved without decreasing (9).

**Proof.** First we show $`d_j\le d_i+c(x_i-x_j)`$ for $`i,j\in O`$. Write $`u=x_i,v=x_j`$. The function $`c`$ is even and concave on $`[-B,B]`$. The left sides of the two inequalities below are concave functions of $`u\in[0,D]`$, so each is at least the smaller of its two endpoint values.

```math
\begin{aligned}
c(u)+c(u-v)
&\ge\min\{B+c(v),C+c(D-v)\}=C+c(D-v),\\ 
C+c(D-u)+c(u-v)
&\ge\min\{2C+c(v),C+B+c(D-v)\}.
\end{aligned}
```

The last step of the first line uses $`c(v)\ge C`$ and $`c(D-v)\le B`$. If $`d_i`$ is given by $`c(u)`$ or by $`2C+c(u)`$, use the first line; if it is given by $`C+c(D-u)`$, use the second. In both cases the required inequality follows. Exchanging $`i,j`$ gives $`|d_i-d_j|\le c(x_i-x_j)`$. On the other hand, $`0\le d_j\le c(x_j)`$ for $`j\in I`$. Hence $`(x_j,-d_j)`$ satisfies (7).

Take $`-b_R\le\lambda\le b_L`$. After the two opposite vertical shifts of the chains, every ordinate is at least $`-d_j`$, and it can then be lowered to $`-d_j`$. $`\square`$

**Shortest-path interpretation.** With the abscissas fixed, add a source with an edge of length $`c(x_j)`$ to each $`j\in I`$, and join any two indices in $`O`$ by an edge of length $`c(x_i-x_j)`$. Let $`\rho_j`$ be the shortest distance from the source to $`j`$. By (7), every feasible ordinate is at least $`-\rho_j`$, as follows by applying the bounds on ordinate differences edge by edge along a path. Conversely, the triangle inequality for the distance and the bounds at the source show that $`-\rho_j`$ is itself feasible. So this is the pointwise least feasible height.

After a shortest path enters $`O`$ from the source, suppose it has intermediate vertices. Let $`u`$ be the abscissa of one of them and $`a,b`$ those of its two neighbours; the relevant sum of lengths $`c(a-u)+c(u-b)`$ is a concave function. So the intermediate vertex can be replaced by the leftmost or the rightmost point of $`O`$ without increasing the length. Replacing repeatedly and removing loops, only these two extreme intermediate points are needed. In particular, if $`O`$ contains a point of abscissa $`0`$ and $`I\cap O`$ contains one of abscissa $`D`$, the three entries of (10) correspond to the direct path, the path through $`D`$, and the path through $`D,0`$. These paths give $`\rho_j\le d_j`$, and the feasibility in Lemma 3 gives $`d_j\le\rho_j`$. In general Lemma 3 gives a sufficient condition directly; it requires neither that the extremes be attained at the specified places nor that the abscissas be monotone.

## 6. Horizontal adjustment and separating directions

Let the normals of the intermediate support points of a chain be positive multiples of $`(1,\mu_1),\ldots,(1,\mu_n)`$, in order. For the moment write $`(U_j,V_j)`$ for the cumulative vectors before adjustment. To change the abscissa of the $`j`$-th term to $`x`$, put $`\delta=x-U_j`$. The ordinate may be changed at the same time to

```math
y_j=V_j+
\begin{cases}
\mu_j\delta & \delta>0,\ j>0,\\ 
0 & \delta=0,\\ 
\mu_{j+1}\delta & \delta<0,\ j< n .
\end{cases}
\tag{11}
```

For a positive increment, the corresponding term of (9) increases by $`\delta(1,\mu_j)\cdot(A_{s,j}-A_{s,j+1})\ge0`$. For a negative increment, the support inequality of the next support point is used instead, and the change is again nonnegative. A positive increment at $`j=0`$ and a negative one at $`j=n`$ are not allowed. The terms can be adjusted independently, since (9) takes the cumulative vectors as variables. For interior indices the increment in (11) is $`\min(\mu_j\delta,\mu_{j+1}\delta)`$. Lemma 3 is applied after this step.

We now explain how $`x`$ is chosen. Let $`d(x)`$ be the function given by (10) at the index in question. Its domain is $`[-B,B]`$ if the index lies only in $`I`$, and $`[0,D]`$ if it lies in $`O`$. For an interior index consider the concave function of $`x`$

```math
V_j+d(x)+\min\{\mu_j(x-U_j),\mu_{j+1}(x-U_j)\}.
\tag{12}
```

Write $`\Pi_{[a,b]}(t)=\max(a,\min(t,b))`$. Let $`p(\mu)`$ maximise $`d(x)+\mu x`$. Adding the optimality inequalities for two slopes shows that $`p`$ is nondecreasing in the slope. On $`x\le U_j`$ and on $`x\ge U_j`$, (12) uses the slopes $`\mu_{j+1}`$ and $`\mu_j`$ respectively. By concavity one may take
$`x=\Pi_{[p(\mu_j),p(\mu_{j+1})]}(U_j)`$.

Put $`w=B\mu/\sqrt{1+\mu^2}`$. If the index lies only in $`I`$, then $`p(\mu)=w`$. In $`O`$, let $`\eta=0`$ mean that the index also lies in $`I`$, and $`\eta=2`$ that it lies only in $`O`$. Then
$`d(x)=\min\{C+c(D-x),\,\eta C+c(x)\}`$. The first arc is increasing and the second decreasing, and they switch at

```math
v=\Pi_{[0,D]}\left(\frac{D+(\eta-1)\sqrt3\,C}{2}\right).
```

Indeed, if $`D\le\sqrt3 B/2`$, then $`2C\ge B`$, and comparing the two ends shows that the second arc is used throughout when $`\eta=0`$ and the first arc throughout when $`\eta=2`$. Otherwise the two arcs cross inside the interval. Both circles have radius $`B`$ and their centres $`(D,C)`$ and $`(0,\eta C)`$ are at distance $`B`$, so the intersection points lie on the perpendicular bisector of the centres, at distance $`\sqrt3 B/2`$ from their midpoint. The upper intersection point gives the stated abscissa. Differentiating on the two arcs gives

```math
p(\mu)=
\begin{cases}
\Pi_{[0,v]}(D+w),&\mu<0,\\ 
\Pi_{[v,D]}(w),&\mu\ge0 .
\end{cases}
\tag{13}
```

One can also read (12) in terms of a continuous rotation angle. For every $`\mu\in[\mu_j,\mu_{j+1}]`$, (12) is at most $`V_j-\mu U_j+\max_x\{d(x)+\mu x\}`$. If $`U_j`$ lies between the optimal abscissas at the two ends, then by the continuity of (13) one can take $`p(\mu)=U_j`$. If $`U_j`$ lies outside that interval, take the slope of the end onto which $`U_j`$ is projected. In both cases equality holds, so the maximum of (12) equals the minimum over $`\mu`$ of the latter expression. Take $`\mu=\tan\theta`$. If the vectors on the intermediate normals of the chain are $`(a_i,b_i)`$, $`a_i>0`$, $`b_i/a_i=\mu_i`$, and the bottom end carries $`(0,V_0)`$, then

```math
\mu U_j-V_j=-V_0+\sum_i\max(0,\mu a_i-b_i)
\qquad(\mu_j\le\mu\le\mu_{j+1}).
```

Multiplying by $`\cos\theta`$ gives the comparison, angle by angle, of $`\sum_i\max(0,a_i\sin\theta-b_i\cos\theta)-V_0\cos\theta`$ with $`\max_x\{x\sin\theta+d(x)\cos\theta\}`$. The actual certificate checks (10) and (11) directly, and does not need to assume that the rounded $`x`$ is still optimal.

## 7. Two checks of the same rational certificate

The only numerical input is `direct_data.py` in this directory. `parameters` gives the numerator–denominator pairs of $`\alpha,\beta,X,c_-,c_+`$ of Section 1. `directions` and `commands` give the normals and the binary tree in preorder. The branching structure is taken from [Tanaka's kite certificate](https://github.com/truth-mines/moser-worm-direct-cover/tree/8c9f6fe9a80e06eeeb2981d685cf5ade3fc1513c/MoserWormDirectCover); its licence notice is in [LICENSE-kite](LICENSE-kite). The directions, common rotations, weights and the two intercepts used in this proof are all determined by the rationals here.

**Reading the tree.** Each normal triple $`(a,b,d)`$ stands for the unit vector $`(a/d,b/d)`$, with $`d>0`$ and $`a^2+b^2=d^2`$. Labels $`0,1,2`$ are $`P_-,P_+,P_0`$, with directions down, down, up. Labels $`3,\ldots,64`$ are $`R_1,\ldots,R_{62}`$, and labels $`65,\ldots,122`$ are $`L_1,\ldots,L_{58}`$. Both chains are listed counterclockwise. Write $`u_i`$ for the unit normals.

The initial integer rectangle is $`0\le p\le62`$, $`0\le q\le58`$. Each internal node is followed by its two subtrees in turn. Write $`[p_0,p_1]\times[q_0,q_1]`$ for the range on reaching the current node.

* The command `('R',k)` branches into $`p\le k`$ and $`p\ge k+1`$. The command `('Q',k)` branches in the same way in $`q`$. The split point must lie in the current interval and be strictly less than its right end.
* The command `('A',a,b,d)` gives the common rotation
  $`M=d^{-1}\begin{pmatrix}a&-b\\ b&a\end{pmatrix}`$, after checking $`d>0`$ and $`a^2+b^2=d^2`$. The first and second subtrees correspond to $`F_{M,-}>c_-`$ and $`F_{M,+}>c_+`$.
* The command `('L',...)` is a leaf. Each pair $`(j,w)`$ takes the $`j`$-th rotation node on the path, numbered from zero, with the sign actually taken, and gives it the positive integer weight $`w`$. Integer splits are not counted in this numbering. Each triple $`(i,j,w)`$ is the support inequality $`w u_i\cdot(A_i-A_j)\ge0`$. Formula (5) sums over the pairs only, and $`B>0`$ is checked.

**First check: fixed normals.** For each rotation and the sign taken, form the three vectors

```math
\frac{k_0}{X}Mn_0,\qquad \frac{k_1}{X}Mn_1,\qquad
\frac1X Mn_\sigma^* .
\tag{14}
```

A vector $`v`$ lying on one of the rays is assigned entirely to that label, the downward vertical going to label $`1`$. Otherwise it is split positively along the two counterclockwise-adjacent rays $`u,u'`$:

```math
v=\frac{\det(v,u')}{\det(u,u')}u+
  \frac{\det(u,v)}{\det(u,u')}u' .
```

The program checks that the determinant and both coefficients are positive. Since $`H`$ is subadditive and positively homogeneous, after splitting, the sum of the dot products of the vectors with their support points is at least $`F_{M,\sigma}`$. Multiplying by the weights and adding all support terms, the contributions at label $`i`$ are collected into $`f_i`$. The three vectors of (14) sum to zero, and so does each support term, hence

```math
\sum_i f_i=0,\qquad \sum_a w_a F_{M_a,\sigma_a}\le\sum_i f_i\cdot A_i .
\tag{15}
```

By Section 4, the right chain takes $`(k_R,m_R)=(p_0,p_1)`$ and the left chain $`(k_L,m_L)=(58-q_1,58-q_0)`$. To make the implementation explicit, write $`T_j=\sum_{i=1}^j f_{2+i}`$ and $`U_j=\sum_{i=1}^j f_{64+i}`$, empty sums being zero. In plane coordinates
$`G_R(j)=f_1+T_j`$ and $`G_L(j)=f_0+U_{58}-U_{58-j}`$. So the four kinds of vectors needed for (7) are

```math
\begin{array}{ll}
f_1+T_j,\ p_0\le j\le62, & T_i-T_j,\ 0\le i,j\le p_1,\\ 
f_0+U_{58}-U_j,\ 0\le j\le q_1, & U_i-U_j,\ q_0\le i,j\le58 .
\end{array}
\tag{16}
```

`Fan.split`, `integer_form` and `Fan.bound_squared` in `direct.py` carry out the splitting, the clearing of denominators and the squared comparison for (16). Each leaf multiplies the $`f_i`$ and $`B`$ by a common positive integer, then checks that the total is zero and that the squared length of every vector of the four kinds is strictly less than the equally scaled $`B^2`$. Together with (8) and (15) this gives

```math
\sum_a w_a F_{M_a,\sigma_a}\le B .
\tag{17}
```

**Second check: actual normals and the heights of the two chains.** Keep the same tree, the same rotations and the same pairs, and drop the support triples. Each counting split can be written as a decision about the visit time of one support point. On the right chain the question is whether $`R_{k+1}`$ satisfies $`\tau\ge\tau(P_+)`$; if so, the second branch is taken. On the left chain the question is whether $`L_{k+1}`$ satisfies $`\tau\le\tau(P_-)`$; if so, the first branch is taken. Going up either chain from the bottom, its predicate is first true and then false. This remains so for any added normals, since Section 4 applies to every finite set of labels.

So each chain only needs to keep the highest direction known to be true and the lowest direction known to be false along the way, called the lower and the upper separating direction; either may be absent. At a leaf, the actual directions of the vectors of (14) are inserted into the corresponding chain, without splitting. Equal directions are merged, and the separating directions are kept even when they carry no weight. Vectors pointing straight down go to the right bottom end, and vectors pointing straight up to the common top end. The dot-product inequality in (15) now holds with equality. If the lower separating direction is the $`i`$-th in the new chain, take $`k_s=i`$, or $`0`$ if it is absent. If the upper separating direction is the $`j`$-th, take $`m_s=j-1`$, or the length $`n_s`$ of the new chain if it is absent. Then every possible visiting order between the two ends is covered by (7).

We now describe the two width numbers that `direct.prove` passes to `chords.py`, and the integer arithmetic of the latter. Write $`\widetilde f,\widetilde B`$ for the vectors and the right side of the first check after clearing denominators. On the right chain take the first $`p_1`$ intermediate labels from the bottom, and on the left chain the first $`58-q_0`$. Let $`W_s`$ be the largest partial sum of the abscissas of these $`\widetilde f`$ in the local coordinates of the chain, the empty sum included. The width ratio passed on is $`W_s/\widetilde B`$. It only fixes the interval of abscissas; all length conditions of the second check are computed afresh.

On the actual normals, multiply the weighted vectors and (5) by a new common denominator; from here on $`B`$ denotes the scaled positive integer. On each chain take $`D=\lfloor B W_s/\widetilde B\rfloor`$. `chords.chain` checks $`0\le D< B`$ and sorts by slope, which gives the integer cumulative vectors $`(U_j,V_j)`$ before adjustment. For each $`j`$ an integer $`x_j`$ is chosen by Section 6, as follows.

1. In (13), with $`\mu=a/b`$ and $`b>0`$, $`w`$ is taken to be $`\mathop{\mathrm{sgn}}\nolimits(a)\lfloor\sqrt{\lfloor (Ba)^2/(a^2+b^2)\rfloor}\rfloor`$. $`\sqrt3 C`$ is taken to be $`\lfloor\sqrt{3(B^2-D^2)}\rfloor`$; in computing $`v`$, the division by $`2`$ is rounded down and the result clipped to $`[0,D]`$. If the index lies only in $`I`$, the rounded $`w`$ is used directly.
2. With $`u,v'`$ the values of $`p`$ computed at the two ends, take $`x_j=\max(u,\min(U_j,v'))`$. At $`j=0`$ take $`0`$ directly, and at $`j=n>0`$ use $`D`$ (if the index lies in $`O`$) or $`B`$ (otherwise) as the upper end.
3. Check $`|x_j|< B`$, and $`0\le x_j\le D`$ for $`j\in O`$. Check that the support point required by (11) exists, and round the increment of the ordinate down, which gives $`\underline y_j\le y_j`$. In (10) every square root is an integer square root rounded down, which gives $`\underline d_j\le d_j`$. Finally check

```math
\min_j(\underline y_{R,j}+\underline d_{R,j})
+\min_j(\underline y_{L,j}+\underline d_{L,j})>0 .
\tag{18}
```

Inequality (18) implies the hypothesis of Lemma 3. The lemma is applied to the actual $`d_j`$; the bound on differences from the disk is not applied to the rounded values. By (9), (11), Lemma 3 and Lemma 2, the original sum of dot products is at most $`B`$. Cancelling the common denominator gives (17) again.

**Replay.** In this directory run `python3 -B verify.py` with Python 3.10 or later. The files needed are `verify.py`, `direct.py`, `chords.py` and `direct_data.py`; only the standard library is used. The program checks the shape parameters above and the rational enclosure of the area. Both traversals recurse from the root, every internal node reads exactly two subtrees, and no commands remain after the root has been read. The tree has $`2337`$ rotation nodes, $`422`$ splits of the right chain, $`607`$ splits of the left chain and $`3367`$ leaves. All $`3367`$ leaves pass the strict squared comparison (16), and all of them pass (18). The area comparison is

```math
\frac{257574723012771029951990}{10^{24}}
<|K|<
\frac{257574723012771029951991}{10^{24}} .
```

## 8. From finite point sets to the whole curve

Suppose that the nondegenerate convex hull of a finite point set cannot be placed in $`K`$ by an orientation-preserving motion. Walk down the tree: at an integer split, follow the visiting order of this hull; at a rotation, choose by Lemma 1 a sign whose condition is strictly exceeded. The tree is finite, so a leaf is reached. Every positively weighted term of that leaf satisfies $`F_{M_a,\sigma_a}>c_{\sigma_a}`$, and there is at least one, so

```math
B=\sum_a w_a c_{\sigma_a}< \sum_a w_aF_{M_a,\sigma_a}\le B ,
```

the last step by (17), a contradiction. Composing the initial rotation of Section 3 with the orientation-preserving motion given by Lemma 1 places the original finite point set by an orientation-preserving motion. The collinear case was treated in Section 3.

For each point $`P`$ of the curve put $`E_P=\{(R,b)\in SO(2)\times\mathbb R^2:RP+b\in K\}`$. It is the image of the compact set $`SO(2)\times K`$ under the continuous map $`(R,x)\mapsto(R,x-RP)`$. Any finitely many of the $`E_P`$ have a common element; fixing one of these compact sets and applying the finite intersection property, all the $`E_P`$ have a common element. This pair $`(R,b)`$ places the whole curve.

If the cover is required to be an open convex domain: the strict inequalities in the first check are finitely many, and the condition in the collinear case is also strict, so one may take a common $`\lambda<1`$ close enough to $`1`$ and multiply both intercepts by $`\lambda`$, keeping all other data. The first proof above then shows that $`\lambda K`$ is a cover. For any $`x_0\in\mathop{\mathrm{int}}\nolimitsK`$ we have $`\lambda K+(1-\lambda)x_0\subset\mathop{\mathrm{int}}\nolimitsK`$, and the area bound is unchanged. This proves the theorem. $`\square`$
