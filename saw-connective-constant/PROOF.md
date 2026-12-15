# A lower bound for the square-lattice connective constant (Tao 38a)

14 December 2026

## 1 Result

Let $c_n$ be the number of $n$-step nearest-neighbour self-avoiding walks on the square lattice starting at the origin, and $\mu=\lim_{n\to\infty}c_n^{1/n}$. We prove

$$
\boxed{\displaystyle \mu_{\mathbb Z^2}>\frac{526569}{200000}=2.632845.} \tag{1}
$$

This exceeds the lower bound $9223372036854775808/3503282475882821887$ recorded for constant 38a in Tao's table of optimization constants; the two rationals are compared by cross-multiplication.

There is also a separate comparison. Let $P$ be the generating function of **all** irreducible bridges selected by [Jandhyala's three-crossing rule](https://doi.org/10.5281/zenodo.25169303) with parameters $M=17,s=7,D=10,G=48$, that is, the function in equation (5) of its `proof.md` including the whole infinite series. Let $P(r)=1$. We show below that this positive root exists and is unique, and prove

$$
\boxed{\displaystyle \mu_{\mathbb Z^2}>\frac1r+\frac1{500000}.} \tag{2}
$$

So even when the weights of the same selection rule are taken at its true critical point, the improvement is strict. (1) is an explicit rational lower bound; (2) compares two growth rates and does not assume any order between $1/r$ and the right-hand side of (1).

The proof keeps a run of ten consecutive non-qualifying cuts at one end or in the middle of a long bridge; the original decomposition cannot pass such a run. For each fixed external connection, vertical segments are placed in empty boundary intervals, or an existing vertical edge is cut and joined to another fragment. The two kinds of filling together give a weight lower bound independent of the external shape. Moving from the original evaluation point to the new one also requires control of lengths; here the lengths of disjoint fragments are estimated inside a bridge of given span. Infinite chains are used only at the original evaluation point and below it.

## 2 Conventions and the original family of bridges

In $\mathbb Z^2$, a bridge of span $w\ge1$ takes one step to the right from the origin, then stays in columns $1,\ldots,w$, and ends in column $w$. Delete the origin, keep a horizontal half-edge at the first and at the last point, pointing left and right respectively, and take the quotient by vertical translation. Moving the first point back to $(1,0)$ and restoring the origin recovers the walk exactly. So every occupied vertex has weight $x$, half-edges carry no weight, and the weight of the bridge is exactly $x^{|\omega|}$. Horizontal reflection together with exchanging the two ends preserves this convention.

The internal cut $i$ lies between columns $i$ and $i+1$, and its crossing number is the number of edges passing through it. A single crossing cuts a bridge uniquely into two bridges. A bridge without internal single crossings is called irreducible. Write $B_w(x),I_w(x)$ for the weight sums of bridges and of irreducible bridges. The single-crossing decomposition gives $I_w=B_w-\sum_{i=1}^{w-1} I_i B_{w-i}$. For span at least two, every internal cut has odd crossing number, so every column of an irreducible bridge has at least three occupied vertices.

A cut that is crossed by exactly three edges, whose two height differences $a,b$ from bottom to top both lie in $1,\ldots,48$, is called a seam. Strips may be disconnected; counting half-edges, every occupied vertex has degree two, and closed loops are not allowed. The pairing of the ends is planar and non-crossing. In a strip with one end on the left and three on the right, the left end can only be connected to the lower or to the upper right end. In a set symmetric under up–down reflection, write $u(a,b)$ for the weight sum of the former kind and $u(b,a)$ for that of the latter. Given two such strips, reflect the second left–right and glue. Corresponding height differences must agree, and the vertical shift is then unique. Equal types close a loop, and opposite types give exactly one path. So the glued weight is

$$
 [u,v]=2\sum_{a,b=1}^{48}u(a,b)v(b,a). \tag{3}
$$

This is a symmetric bilinear form that is order-preserving on nonnegative vectors; we do not assume that it is positive definite. Write $s^*=(b,a)$ when $s=(a,b)$.

Write $C_i,F_i$ for the vectors of one-left–three-right strips of width $i$, the latter with no internal single crossing. All three ends must satisfy the height-difference restriction. $A_d$ attaches a three-left–three-right strip of $d$ columns to an existing three-end state, discards results containing a closed loop, and outputs a three-end state. For the input on the left, only the free end and the pairing of the other two ends need to be kept. $T_d$ further requires no internal single crossing, and $K_d$ also no internal seam. Reflecting the whole glued object left–right gives $[u,K_dv]=[K_du,v]$, and likewise for the other two operators. All of them are nonnegative operators. Decomposing by the first single crossing or the first seam gives

$$
\begin{aligned}
 F_i&=C_i-\sum_{j<i} I_j C_{i-j},\\
 T_d u&= A_d u-\sum_{1\le j<d}[u,F_j]C_{d-j},\\
 K_d u&=T_d u-\sum_{1\le j<d}T_{d-j}K_j u .
\end{aligned} \tag{4}
$$

In the first line $j$ starts at 1. If a part that is cut off already contains a loop, attaching other parts does not remove it, so discarding loops step by step is equivalent to discarding them all at the end.

For $7\le i\le17$, let $V_i$ be the part of $F_i$ in which none of the cuts $7,\ldots,i-1$ is a seam. After gluing, its three rightmost half-edges form a seam at position $i$. Set

$$
\begin{aligned}
 V_i&=F_i-\sum_{j=7}^{i-1}T_{i-j}V_j,\qquad
 V=\sum_{i=7}^{17} V_i,\qquad K=\sum_{d=1}^{10}K_d,\\
 b&=\sum_{n\ge0} K^n V,\qquad F=\sum_{i=7}^{17}F_i,\qquad
 R_j=\sum_{m=18-j}^{17}F_m,\qquad H=\sum_{d=1}^{10}K_d R_d .
\end{aligned} \tag{5}
$$

In $b$ the right boundary is also treated as the last seam of the chain. Reading from the left end, from position 7 on, the first seam is at one of the positions 7 to 17, every later distance between consecutive seams is at most 10, and reading continues up to the right boundary. None of these fragments has a single crossing, so the chain is read off uniquely. In particular, the part of $b$ of width $7\le i\le17$ is exactly $F_i$. Write $b_{\ge m}$ for the part of width at least $m$.

The original family keeps all irreducible bridges of width at most 17. For a wider irreducible bridge, first take the first seam among positions 7 to 17. If the remaining width is at most 17, the bridge is accepted; otherwise the next seam must be reached within the following 10 columns, and so on; if a required seam is missing, the bridge is rejected. Separating bridges that end right after the first seam from those that end with a last step, we get

$$
 P=\sum_{i=1}^{17} I_i+\sum_{i=7}^{17}[V_i,R_i]+[b,H]. \tag{6}
$$

For instance, when the last step spans $d$ columns, the remaining width is greater than 17 before the step and at most 17 after it, so the closing vector is exactly $R_d$.

Another decomposition is convenient for marking lengths. A seam at distance at least 7 columns from both ends is called central. A bridge of width greater than 17 with a central seam is accepted if and only if its first and last central seams are at most 17 columns from the corresponding ends and consecutive central seams are at most 10 apart. Indeed, after the original rule stops, the final segment may still contain central seams, but from the stopping point to the last central seam there are at most $17-7=10$ columns. Conversely, under these conditions, whenever a continuation is required, a next seam exists. An accepted long bridge without a central seam has only 1 to 6 columns after its first seam. Hence

$$
 P=\sum_{i=1}^{17} I_i+
 \sum_{i=12}^{17}\left[V_i,\sum_{j=18-i}^{6} F_j\right]
 +[V,b]_{w>17}. \tag{7}
$$

The last term keeps only terms of total width greater than 17. It is decomposed by the first and last central seams and all the seams between them; the first and the last may coincide.

## 3 Numerical input and infinite chains

Write

$$
 X=\frac{7006564951765643774}{2^{64}},\quad
 Y=\frac{100000}{262937},\quad t=Y/X>1,\quad
 Z=\frac{200000}{526569},\quad
 S=2^{56}.
$$

When the evaluation point is omitted, values and comparisons below are at $X$. Superscripts $-,+$ denote downward and upward enclosures. The external numerical input consists of two public integer strip computations; the files and how they are checked are given in Section 9.

* [Jandhyala, version 3](https://doi.org/10.5281/zenodo.25169303): two-sided intervals at $X$ for $B_i,C_i$ ($i\le17$), intervals for $A_d$ applied to the endpoints of specified vectors, and the positive vector $U$, which is the original integer table divided by $S$. From (4), (5) we compute intervals for $I_i,F_i,V_i$ and for $Y_d=K_dU$. Every subtracted term uses the endpoint in the opposite direction, and the lower end of a nonnegative quantity may be replaced by its maximum with 0.
* [Du, the span-20 certificate at a fixed commit](https://github.com/math-optimization-problems/c38a-connective-constant/tree/19738a21e918d8fcfc4a297410e9de1b97db4e6d): two-sided intervals for $B_i$ ($i\le20$) at $Y$. The single-crossing decomposition gives $I_i^+(Y)$. At $Y$ only weights of bounded span are used.

The lower ends of the first computation have one more direct use. Its `programs/triple.cpp`, for width $i$, rounds down by keeping $10i+20$ rows outside each of the lowest and the highest right end. So $C_i^-(a,b)$ is already attained by the part with at most

$$
 N_i(a,b)=i(20i+41+a+b) \tag{8}
$$

vertices. Subtracting upper bounds for the non-qualifying configurations at all heights still leaves a lower bound for the qualifying configurations within the same row restriction. Applying this step by step through (4), (5), $F_i^-,V_i^-$ have the same property. Formally, if a finite part of the whole set has mass at least $l$ and the excluded set has total mass at most $u$, then the remaining finite part has mass at least $\max(0,l-u)$. Hence for $hX\le x\le X$ the $(a,b)$ entry of $F_i^-,V_i^-$ multiplied by $h^{N_i(a,b)}$ is a lower bound at $x$. We write $F_i^{[h]},V_i^{[h]}$ for these rounded-down vectors.

Set

$$
 f=\frac{71010506477427281}{S},\qquad w=fU,\qquad
 C=\frac{128}{125},\qquad \rho=\frac{21}{100}.
$$

A coordinatewise computation gives

$$
 KU\le0.90U,\qquad
 w<V+Kw,\qquad V+K(CU)\le CU,\qquad V_{17}\le\rho V . \tag{9}
$$

The first inequality shows that $K$ is a contraction in the norm $\max_s |v(s)|/U(s)$, for all $0<x\le X$. Let $J=(1-K)^{-1}=\sum_{n\ge0}K^n$. At $X$ we have $w\le b\le CU$. Decomposing $F_i$ by the last seam before the right boundary gives $F_i=V_i+\sum_{d=1}^{i-7}K_d F_{i-d}$. Summing gives $(1-K)F=V-H$, hence $JH=b-F$. With $e=V+Kw-w$, self-adjointness gives

$$
 [b,H]=[w,H]+[e,b-F]. \tag{10}
$$

Here $b-F\ge0$ consists of the chains of width at least 18. The second term is bounded below by $[e^-,(w-F^+)_+]$ and above by $[e^+,CU-F^-]$, where the subscript $+$ on a bracket means the entrywise positive part.

The original certificate gives, for the value of (6) with $b$ replaced by $w$, the lower bound

$$
 P_{\rm cert}=\frac{71707670591217509}{S}
   +f\frac{385991980983321}{S}>1.00042271165502.
$$

The additional mass of the original family from (10) exceeds $0.00007287347451$. Together with the corresponding upper-end computation,

$$
 1.00049558<P(X)<1.000507 . \tag{11}
$$

## 4 Refilling under a fixed external connection

Below we perform two operations on the vertical connections in the first column. Fix all edges to the right of the first column, the ports crossing the first cut and their pairing on the left, and mark the port that leads to the starting point. The visible first column then consists of one vertical segment from the entry row $h_0$ to that port (possibly a single point) and several vertical segments joining right ports. It is applied below to $V_{17}$, or to left pieces that still have no single crossing after the extension, so there is at least one vertical segment not containing the entry end. A modification that restores the pairing seen from outside can be used with any admissible remainder.

### 4.1 Replacing one column by two

For any $x\in[hX,X]$, put $z=hX$. Each of the following two pairs of constants may be used:

$$
 (h,\lambda)=(0.999975,13/80),\quad (0.999879,4/25).
$$

Replace the first column by two columns, requiring that the new internal cut is not a single crossing. Under each fixed external connection, the new fillings have total weight at least $\lambda$ times the original weight.

If the segments not containing the entry end have at least two vertical edges in total, choose any two of them and reroute each once. Delete the chosen edge, let each of its two ends step one column to the left, and join them by a vertical edge in the new column. The entry end is connected through the new column to the original row $h_0$, and the entry segment in the new column may be extended arbitrarily from that row in the direction away from the rerouted edge. For recovery, the segment containing the entry end in the new column determines the original row, and the other segment determines the deleted edge. So each original filling contributes at least $2x^3/(1-x)\ge\lambda$ times its weight; the two alternative edges give different products even if they are adjacent.

In the remaining case there are exactly three right ports, at $0,a,a+1$ after reflection and translation, with the through end at 0. If $a\le48$, use all two-column fillings without a single crossing directly. The 48 inequalities needed are

$$
 F_2^{[h]}(a,1)\ge\lambda F_1^+(a,1).
$$

If $a>48$, the weight of one column is at most $x^2 B_1(X)$, where $B_1(u)=u(1+u)/(1-u)$. Let

$$
 L(z)=z(1+2z+2z^2+2z^3),\qquad
 D(i,j)=z^{j+1}\sum_{v=-3}^{i-1}z^{1+|v|}.
$$

One filling routes the upper edge into the new column, while the lower through end runs in each of the two columns as a vertical segment of absolute displacement at most 3. The other keeps the upper edge in the original column and uses a two-column irreducible bridge at the bottom, with the two gaps $i,j$ between the two columns between 1 and 3. In a single column with its three ends at $0,i,i+j$ and the through end joined to 0, restrict the row of the free end to $-3,\ldots,i-1$; the weight is then at least $D(i,j)$, and the other type is the up–down reflection. All vertices of both columns lie in $[-3,i+j+3]$; after translating the rightmost end to row 0, every vertex is within $i+j+6\le12<a$ rows of 0. The two fillings are distinguished by whether the upper part enters the new column, and their total weight divided by $x^2$ is at least

$$
 z^2L(z)^2+2\sum_{i,j=1}^3 D(i,j)D(j,i)\ \ge\ \lambda B_1(X).
$$

These computations are grouped by external connection, and cutting a product along the right boundary of the replaced block recovers its group. Even if only some of the fillings in a group were present originally, the whole group may serve as the denominator. So the step can be applied once more to the leftmost column, giving the factor $\lambda^2$ for two added columns, with no need to record the history of the first refill.

### 4.2 Counting fillings over row intervals simultaneously

Now attach on the left a fragment that ends in a seam. Let $g$ be an entrywise lower bound for the vector of available fragments. If several widths are allowed, add them for now; when gluing, the width must be readable. Put the original entry row $h_0$ at zero, and number the rows on one side of it, above or below, in the direction away from it. On one side consider all

$$
 2\le a\le47,\qquad 1\le b',\qquad a+b'\le48 .
$$

We write $b'$ for a row difference, to avoid confusion with the chain vector $b$. Assign to each interval $[a,a+b']$ the weight $q_{a,b'}=\lfloor S z^{b'+1} g(b',a)\rfloor/S$.

* If the interval is entirely empty in the original first column, fill in a vertical segment there and use the rows $0,a,a+b'$ as three left-pointing ports. Put the free end of the attached fragment at the farthest row and pair the other two ends. From the new start, through the vertical segment and the pairing, the path then returns exactly to the original row 0; the weight factor is at least $q_{a,b'}$.
* If the interval is nonempty, one of its occupied points has a vertical edge, since that point is not in the original entry row and has at most one edge to the right. Let this vertical edge have rows $r',r'+1$, where $a-1\le r'\le a+b'$. Delete the edge, keep its two vertices, and use rows $0,r',r'+1$ as left-pointing ports, with the free end of the attached fragment at row 0 and the other two ends paired. The deleted edge is replaced through this pairing; the weight factor is at least $g(r',1)$.

All $g$ used satisfy the following row-wise inequality, checked numerically in the function `intervals`:

$$
 \sum_{a-1\le r'\le a+b'}q_{a,b'}\ \le\ g(r',1)
 \qquad(1\le r'\le48). \tag{12}
$$

Each nonempty interval may choose any such vertical edge to carry its weight. Even if several intervals choose the same edge, (12) guarantees that counting once the filling that cuts this edge suffices. From the product, read off the pairing of the attached fragment among its three ends. If the paired ports are adjacent, the modification is a cut and the unpaired end is the original row 0. If they are at least two rows apart, it is a fill, and the port farthest from the unpaired end is the original row 0. This also determines the direction used, even when the two gaps are equal. Hence the original strip and the modification actually made are recovered uniquely, without recovering the choice in the assignment of weights. The multiplier summed over both sides is

$$
 \eta(g,z)=2\sum_{a,b'} q_{a,b'} . \tag{13}
$$

This step imposes no restriction on the number of crossings to the right of the original first column. The filling preserves the pairing and the positions of the right ends of the original fragment, and all of its internal cuts. The new junction is a seam, and the attached fragment itself has no internal single crossing.

### 4.3 Positions of the fragments in the whole bridge

For either pair $(h,\lambda)$ above define the constants

$$
 \beta_1=\lambda,\quad\beta_2=\lambda^2,\quad
 \beta_k=\eta(F_k^{[h]},hX)\ (3\le k\le10),\qquad
 \beta_*=\eta\left(\sum_{p=11}^{17}F_p^{[h]},hX\right).
$$

Below, $V_{17}$ is the left piece to be modified, and its rightmost seam is joined to a chain read from the right end. The pairings on the two sides must be opposite to give one path, which (3) already takes into account. Adding up the lower bounds of the terms on $x\in[hX,X]$ gives

$$
 D_h(x)=
 \beta_1[V_{17},F_7]
 +2\sum_{k=1}^{10}\beta_k[V_{17},b_{\ge7+k}]
 +\beta_*[V_{17},b_{\ge17}]. \tag{14}
$$

Here the vectors are taken at $x$ and the $\beta$ are fixed. We now show that the products counted by the three terms are pairwise disjoint and all lie outside $P$.

**Ends.** Adding $k=1,2$ columns uses Section 4.1, and adding $k=3,\ldots,10$ columns uses Section 4.2 with an attached $F_k$ of width $k$. Position $17+k$ is then a seam, and positions $7+k,\ldots,16+k$ are not. Let $j\ge7$ be the width of the chain on the right. If some position from 7 on and before this window is a seam, the last such seam is at most at $6+k$, at distance at least 11 from $17+k$, and the remaining width is at least $11+j\ge18$, so the original rule cannot finish. If there is none, the first seam is beyond 17. So every product is rejected by the original rule. Further seams before $17+k$ are allowed here.

Products in the same direction with different $k$ are distinct, because the smaller $17+k$ falls in the larger window. Given $k$, the two pieces are separated at $17+k$. For $j\ge7+k$ the mirror image is also counted. If the same bridge could also be obtained from the other end with parameter $k'$, then the total width is $W\ge24+2\max(k,k')$, so the chain read from the right end has width $j=W-17-k\ge7+k'$. The first seam of this chain at distance at least $7+k'$ from the right end is at distance at most $16+k'$ from it: if it is the first seam of the chain, this follows from $17\le16+k'$, and otherwise from the seam distances being at most 10. This contradicts the requirement of the mirror construction. Finally, the width-25 case $k=1,j=7$ is counted only once; it is the first term of (14).

**Middle.** Take a left chain of width $11\le p\le17$, attached by Section 4.2, and a right chain of width $j\ge17$. There are now two central seams, at $p$ and $p+17$, and the positions $p+7,\ldots,p+16$ are not seams. Hence among all central seams exactly one pair of consecutive seams is more than 10 apart; its right end is $p+17$, and its left end $\ell$ lies in $p,\ldots,p+6$. All other seam distances are at most 10, because both sides are chains and the six unrestricted columns cannot contain another such gap. So $p$ is recovered from the product, and decoding then proceeds as in Section 4.2. The long gap actually spanned can be 11 to 17. It violates the condition of (7) on central seams.

The right end of this pair is at least 28 columns from the left end of the bridge, and its left end is $W-\ell\ge j+11\ge28$ columns from the right end of the bridge. In the end construction, if such a long gap exists, its right end must be $17+k\le27$, and in the mirror case its left end is at most 27 columns from the right end of the bridge. So the middle term is disjoint from the other two as well. Therefore, with $I_{\rm all}$ the weight sum of all irreducible bridges,

$$
 I_{\rm all}(x)\ \ge\ P(x)+D_h(x)\qquad(hX\le x\le X). \tag{15}
$$

For $h=0.999975$ we have $2\sum_{k=1}^{10}\beta_k+\beta_*\le 0.48$. At $X$, bound $b_{\ge m}$ from below by $(w-\sum_{i=7}^{m-1}F_i^+)_+$. The two end terms together exceed $0.00012273310807$ and the middle term exceeds $0.00000114523118$, so

$$
 D_{0.999975}(X)>0.00012387. \tag{16}
$$

## 5 Placing length marks in bridges of bounded span

For a nonnegative series $A(x)=\sum a_n x^n$ write $\dot A=\sum n a_n X^n$, the weight sum at $X$ with one marked vertex. Sums may first be taken in the nonnegative extended reals; the finite upper bounds below also prove that the required marked weights are summable. For $0\le x'\le x\le X$,

$$
 A(x)-A(x')\le (x-x')\dot A/X. \tag{17}
$$

Every column of each $V_i,F_i,K_d$ fragment has at least three occupied points. For a one-left–three-right strip, the rightmost column has them because of its three ports, and every other column because the cut to its right is crossed an odd number of times, but not once. Three-left–three-right strips are similar. For a fragment of $w$ columns with $n$ vertices, call the number $m=n-3w$ of vertices beyond $3w$ its excess. For an irreducible bridge of span $W\ge2$ and length $n$, any family of fragments occupying pairwise disjoint columns satisfies

$$
 \sum_\nu(t^{m_\nu}-1)\le t^{n-3W}-1 .
 \tag{18}
$$

This uses only that the excess of each column is nonnegative and that $\prod(1+x_i)\ge1+\sum x_i$. Multiply by $X^n$ and sum over all irreducible bridges of span $W$; the right-hand side becomes $t^{-3W} I_W(Y)-I_W(X)$. The two upper bounds used below are

$$
 \mathcal E_{17}=t^{-51}I_{17}^+(Y)-I_{17}^-(X),\qquad
 \mathcal E_{20}=t^{-60}I_{20}^+(Y)-\sum_{i=7}^{17}[V_i^-,F_{20-i}^-]. \tag{19}
$$

For span 20, the subtracted terms are grouped by the first seam at a position at least 7, and are pairwise disjoint.

### 5.1 End pieces

We use the inequality, for $q\ge0,c>0,u\ge1$,

$$
 q\log u\le c(u-1)+\psi(q,c),\qquad
 \psi(q,c)=
 \begin{cases}
 0 & q\le c,\\
 q\log(q/c)-q+c & q>c .
 \end{cases} \tag{20}
$$

It follows by maximizing the left side minus the first term over $u\ge1$. The remainder is nonnegative, increasing in $q$ and decreasing in $c$.

To each $V_i$ fragment attach $F_{20-i}$ on its right. If $i\le13$, also count the mark in the opposite direction. For every span-20 bridge with a central seam, this selects exactly the two pieces outside the first central seam from the left and the first central seam from the right; they share at most one cut and occupy disjoint columns. If there is no central seam, only the piece before the first seam from the left at a position between 7 and 17 is taken, and if such a seam exists then $i>13$. Therefore, in (18), $V_i$ receives the closing weight $c_iF_{20-i}$, where $c_i=2$ if $i\le13$ and $c_i=1$ otherwise. In this section only, $c_i$ denotes this multiplicity.

The explicit formulas are as follows. For a fragment vector $v$ of width $i$, to control $[\dot v,q]$, let $g$ be a lower bound for its closing vector and use the multiplier $l$ on the total of (18). Write

$$
 \mathcal M(i,v^+,q,g,l)
 =3i[v^+,q]+\frac{2}{\log t}\sum_s v^+(s)
       \psi(q(s^*),l g(s^*)).
 \tag{21}
$$

Apply (20) to each fragment with $u=t^{n-3i}$, multiply by its weight at $X$, and sum over both directions and all fragments. The first term $c(u-1)$ is controlled by (18) after closing. Therefore, for any nonnegative $q_i$,

$$
 \sum_{i=7}^{17}[\dot V_i,q_i]
 \le \frac{16\mathcal E_{20}}{\log t}+
 \sum_{i=7}^{17}\mathcal M(i,V_i^+,q_i,F_{20-i}^-,16 c_i).
 \tag{22}
$$

Similarly, for the right pieces of width $j\le6$ in (7), let $`q'_j=\sum_{i=18-j}^{17}V_i^+`$. For fixed $j$, attaching $F_j$ next to $F_{17-j}$ can be read back uniquely at the designated cut. Using (18) once for each $j$ separately,

$$
 M_E=\sum_{j=1}^6\left(\frac{\mathcal E_{17}}{10\log t}+
 \mathcal M(j,F_j^+,q'_j,F_{17-j}^-,1/10)\right)
 \ \ge\ \sum_{j=1}^6[\dot F_j,q'_j].
 \tag{23}
$$

## 6 Length between two seams

Fix $d\in\lbrace 1,\ldots,10\rbrace$. Regard a three-left–three-right fragment together with the external pairings at its two ends as one object, required to leave exactly one path after joining. The two external pairings each contribute a $U$ weight, and the fragment itself contributes $X^n$. The weight sum is $m_d=[U,Y_d]$, where $Y_d=K_d(X)U$. Below, its weight sum at a larger point is bounded above by products of single paths.

### 6.1 Three paths

Let $z_d>X$. In an infinitely high strip of width $d$, fix a starting point on the left boundary, and let $B,A$ be upper bounds for the weight sums of single self-avoiding paths ending on the opposite side, respectively on the same side, at any height. Every occupied point has weight $z=z_d$, and paths occupying a single point are allowed. The bound may also be used when the endpoint on the same side is restricted to heights on one side of the start. The weight sum of the paths to the opposite side is exactly $B_d(z)$.

A three-left–three-right fragment has no loops, so it consists of exactly three paths. Ignore for now that they avoid each other. If all three cross, the pairings must preserve order by planarity, and the external through types must be opposite. For three paths normalized by translation, the output height differences equal the input height differences plus a fixed vector determined by the paths. Extend $U$ by zero outside its box and sum over the height differences with the Cauchy–Schwarz inequality; each pair of types gives at most $\sum_s U(s)^2$, and transposition does not change this sum of squares.

If only one path crosses, then each side has one returning arc. A returning arc can only join two adjacent ends, since otherwise the crossing path could not get out. It also cannot join two ends that are paired externally, since that would close a loop. So the external state $(a,b)$ with the through end at the bottom corresponds to the internal arc gap $a$, and with this gap fixed, the weight sum over the other gap is at most $L_U=\max_a\sum_b U(a,b)$. The up–down reflected case is the same. Once the start of the crossing path is normalized, the returning arc is placed by the other gap, with no additional translation factor. Each side has two types. Altogether,

$$
 [U,K_d(z)U]\le E_d=2B^3\sum_s U(s)^2+4L_U^2 A^2 B . \tag{24}
$$

Taking the weight at $X$ of each object divided by $m_d$ as a probability, the expectation of $(z_d/X)^n$ is at most $E_d/m_d$. By concavity of the logarithm,

$$
 [U,\dot K_d U]\le
 \frac{m_d^+\log(E_d/m_d^-)}{\log(z_d/X)}
 \quad(1\le d\le10). \tag{25}
$$

### 6.2 Single paths of width 1 to 3

Take $z_1=3/5,z_2=9/20,z_3=101/250$. Bound $A,B$ above by walks without immediate reversals. Let $M$ be the tridiagonal matrix of order $d$ with off-diagonal entries $-z$ and diagonal entries $1-2z+(\deg_i-1)z^2$, where $\deg_i=2+\mathbf1_{i>1}+\mathbf1_{i<d}$. All leading principal minors are positive and the diagonal entries are at most 1; see the low-order recursion in the checking program. For a target column $j$, take $h=(1-z^2)M^{-1}e_j\ge0$. Nonnegativity also follows directly from the positive pivots of tridiagonal elimination and the nonpositive off-diagonal entries.

Extend $h$ to lattice points by column, and for adjacent lattice points $v,u$ put $g_{vu}=(h_u-zh_v)/(1-z^2)$. If they are in different columns, the equation of column $u$ and the diagonal entries being at most 1 give $h_u\ge zh_v$; in the same column this is clear; so $g\ge0$. The matrix equation gives

$$
 h_v=\mathbf1_{\operatorname{col}(v)=j}+z\sum_{u\sim v}g_{vu},
 \quad g_{vu}=h_u-zg_{uv}
 =\mathbf1_{\operatorname{col}(u)=j}+z\sum_{w\sim u,\ w\ne v}g_{uw}.
$$

By induction, the weight of non-reversing walks truncated at any number of steps is bounded by this supersolution. Adding the weight of the starting point, take $`B=z(1-z^2)(M^{-1})_{1d}`$ and $`A=z(1-z^2)(M^{-1})_{11}`$. With $D_i$ the leading principal minors and $D_0=1$, these two entries of the inverse are $z^{d-1}/D_d$ and $D_{d-1}/D_d$.

### 6.3 Single paths of width 4 to 10

Take $z_d=39/100$ throughout. In the strip of width 10, let $\mathcal B$ and $\mathcal A$ be the weight sums of single paths to the opposite side and to the same side. A returning path of width $d$ fits unchanged into the strip of width 10. A crossing path of width $d$ can be followed by any crossing path of width $10-d$, and cutting between the designated columns recovers both. Put $b_0^-=1,\ b_i^-=\sum_{j=1}^i I_j^-(X)b_{i-j}^-$. Since $X<z_d$, we may take

$$
 A=\overline{\mathcal A},\qquad B=\overline{\mathcal B}/b_{10-d}^-,
 \qquad
 \mathcal B\le\overline{\mathcal B}<1.384062,\quad
 \mathcal A\le\overline{\mathcal A}<2.431205 . \tag{26}
$$

We now construct these two rational upper bounds; the program is `wall.py`. Only one row transfer, of width 10, is used. The strip is processed row by row from bottom to top, and within a row from left to right. There is one slot for each of the ten vertical positions, one for a fixed end $O$, and one for an active end $H$ pointing right. Each occupied slot records the slot it is joined to along a path in the processed part; an empty slot is recorded as $-1$. At column $i$, the slots $i,H$ change from the incoming lower and left edges to the outgoing upper and right edges.

* If both incoming edges are empty, the vertex may be left empty, or the two outgoing edges may be paired.
* If exactly one incoming edge is present, there are two choices: its old partner is joined to either outgoing edge.
* If both incoming edges are present, they would close a loop if already paired, and this is discarded. Otherwise their two old partners are paired, and both outgoing edges are left empty.

An empty vertex has weight 1 and every other choice weight $39/100$. This exhausts the choices with vertex degree 0 or 2. Write $R_0$ for the action of a whole row. After each row, keep only the states in which $H$ is unoccupied and which are not entirely empty; call this projection $\Pi$ and set $T=\Pi R_0$. The same operator serves for no endpoint and for one fixed endpoint. To place the first endpoint on the left, first pair $O$ with $H$, then apply the whole row.

Given a source vector $a\ge0$, let $s_0=0$ and $s_{i+1}=a+\lceil Ts_i\rceil$, rounding up in units of $10^{-90}$. Take $u=2s_{200}-s_{100}$. In both uses below we check entrywise that

$$
 u\ge0,\qquad u\ge a+\lceil Tu\rceil .
 \tag{27}
$$

Then $\sum_{j=0}^k T^j a\le u$ for every $k$, by induction. This bound covers all heights. Inside a row transfer the exact integer weights 39 and 100 are used; after the whole row the result is divided by $100^{10}$ and rounded up.

Let $e$ be the unit vector of the all-empty state. First take $a=\lceil\Pi R_0 e\rceil$ and let $C_0=e+u$. It bounds everything below the row of the first endpoint: with no occupied point the empty state is counted once; otherwise, from the lowest occupied row on, the state cannot become empty again before the endpoint appears, since there would already be a closed loop. Place the left endpoint into $C_0$ and process one row; round the result up and split it into $L$, with $H$ empty, and $D$, with $H$ occupied. The latter means that the right endpoint is already in the same row. Second, take $a=L$ to get $u=L_*$, which bounds the row of the left endpoint together with any number of rows above it before a second endpoint appears. Let $L^{\rm rev}$ be the left–right reflection of $L$.

The weights of a lower and an upper half-piece are combined by a bilinear form $G$. Their sets of occupied vertical slots must be identical. Starting from $O$ of the lower half, follow the pairings alternately on the two sides; the pair is counted only if this passes through all occupied vertical slots and arrives at the other end. If some vertical slot is not reached, its component is a closed loop. Each admissible pair of half-pieces contributes the product of their weights. The upper bounds used by the program are

$$
 \overline{\mathcal B}=G(D,C_0)+2G(L_*,L^{\rm rev}),
 \qquad
 \overline{\mathcal A}=39/100+2G(L_*,L).
$$

If the two endpoints are at the same height, a path crossing the strip is cut just above the endpoint row, and a path to the same side can only be a single vertex. If they are at different heights, cut just below the row of the higher endpoint and reflect the upper half-piece up–down. The row difference of the two endpoints minus one is exactly the number of rows in between, so there is no additional translation factor. The other height order is counted by up–down reflection. This gives (26).

## 7 Combining the marked weights

Regard $J$ as the sum over seam chains of all lengths; a mark lies in an initial fragment or in a transfer fragment. By nonnegative summation and self-adjointness,

$$
 \dot b=J(\dot V+\dot K b),\qquad
 \dot{[V,b]}=2[\dot V,b]+[b,\dot K b].
 \tag{28}
$$

This can also be obtained by marking vertex by vertex on each finite chain and then summing by class, so the derivatives need not be known to be finite beforehand. Normalizing the irreducible bridges of width at most 17, width by width, by their weights at $X$, and applying concavity of the logarithm to the expectation of $t^n$, gives the upper bound

$$
 M_I=\sum_{i=1}^{17} I_i^+(X)\frac{\log(I_i^+(Y)/I_i^-(X))}{\log t} .
$$

In (14) for $h=0.999975$, treat all coefficients as constants. Since $F_7+b_{\ge8}=b$, the right pieces multiplied by $\beta_1$ add up to $F_7+2b_{\ge8}\le 2b$, and this inequality holds coefficientwise. All other right pieces are subsets of $b$. So (14) is, coefficientwise, at most $R[V_{17},b]$ with $R=0.48$. For the estimate of $P$ alone take $R=0$. By (9) and (28),

$$
 [V_{17},\dot b]\le\rho [b,\dot V]+\rho [b,\dot K b].
$$

This gives the values in (22)

$$
 q_i=C\left(2+R(\rho+\mathbf1_{i=17})\right)U+
 \sum_{j=18-i}^{6}F_j^+ ,
$$

where an empty sum is zero; the program also rounds up entrywise. Write $M_V(R)$ for the right-hand side of (22). Removing the width restriction in the last term of (7) only increases the marked weight. So (7), (14), (23) and (28) give the total upper bound

$$
 N(R)= M_I+M_E+M_V(R)+C^2(1+\rho R)M_K^+ , \tag{29}
$$

where $M_K^+$ is the sum of the upper bounds (25) over the ten widths. The table lists values rounded up; the program uses finer rationals.

| Marked term | Upper bound |
|---|---:|
| $M_I$ | 6.184878 |
| $M_E$ | 0.585431 |
| sum of (25) over $1\le d\le3$ | 1.430338 |
| sum of (25) over $4\le d\le10$ | 2.333853 |
| $M_V(0)$ | 12.363177 |
| $M_V(0.48)$ | 13.498532 |
| $N(0)$ | 23.080525 |
| $N(0.48)$ | 24.613741 |

In particular $\dot P<23.081$ and $\dot P+\dot D_{0.999975}<24.7$.

## 8 The two strict inequalities

Since $0.999975X<Z<X$, (11), (15), (16), (17) and (29) give

$$
 I_{\rm all}(Z)>1.00049558+0.00012387-24.7(1-Z/X)>1 .
$$

Replacing the lower bounds for $P(X),D_h(X)$ and the upper bound for $N(0.48)$ by the unrounded rationals of the program gives $I_{\rm all}(Z)>1.00001179$.

To compare with the actual critical value of the original rule: $P$ is finite and continuous on $[0,X]$ and strictly increasing because of the term $I_1$, so by (11) the unique positive root of $P(r)=1$ lies in the interior of this interval. Put $a=24997/25000$. Using that every column has at least three occupied points,

$$
\begin{aligned}
 P(X)-P(aX)\ge\;& B_1(X)-B_1(aX)
  +\sum_{j=2}^{17} I_j^-(X)(1-a^{3j})\\
 &+\left(P_{\rm lo}-\sum_{j=1}^{17}I_j^+(X)\right)(1-a^{54}),
\end{aligned}
$$

where $P_{\rm lo}$ is $P_{\rm cert}$ of Section 3 plus the lower correction from (10). This and the upper end of (10) give $P(aX)<0.999984$, so $r>aX$.

Let $\epsilon=1/500000$ and $r'=r/(1+\epsilon r)$. Then $r-r'\le\epsilon X^2$, so $r'/X\ge a-\epsilon X>0.999879$. With the multipliers for $h=0.999879$, bound each $b_{\ge m}$ in (14) from below by $\sum_{i=m}^{17}F_i^{[h]}$, and $V_{17},F_7$ by $V_{17}^{[h]},F_7^{[h]}$. This gives

$$
 D_h(r')>0.00001885,\qquad
 P(r)-P(r')\le\epsilon X N(0)<0.00001754.
$$

So $I_{\rm all}(r')>1$. Arbitrary concatenations of bridges selected by the original rule have generating function $\sum_{k\ge0}P(x)^k$, which converges for $0\le x<r$ and diverges at $r$. Hence $1/r$ is exactly the growth rate obtained from concatenations under the original rule, and the strict increment in (2) comes from bridges outside the rule.

Finally, the passage from weight sums to the connective constant. If $I_{\rm all}(x)>1$, then the polynomial of some finite set of irreducible bridges exceeds 1 at $x$, and by continuity it still exceeds 1 at some $0<u<x$. Every concatenation of bridges from this finite set is a self-avoiding walk, and every junction is exactly a single crossing, so the decomposition is recovered uniquely. Hence $\sum_n c_n u^n$ dominates a divergent geometric series. Cutting walks gives $c_{m+n}\le c_m c_n$; fixing $m$, writing $n=km+j$ with $0\le j<m$ and taking the lim sup gives $\lim c_n^{1/n}=\inf_m c_m^{1/m}$. By the root test, $\mu\ge1/u>1/x$. Taking $x=Z$ and $x=r'$ proves (1) and (2).

## 9 Integer checks and numerical input

The programs `strip_data.py`, `wall.py` and `check_bound.py` in this directory use only the Python 3 standard library. The command is

```sh
python3 -B check_bound.py
```

The local file names of the ZIP and the JSON below may be given as arguments, in this order; with both arguments no network access is needed.

* [Jandhyala's version 3 archive](https://zenodo.org/api/records/25169303/files/saw-three-crossing-seams-v3.zip/content). It uses `certificate/trial48.txt`, `rawB,rawC` of `lean/SawBound/Tables.lean`, and `imageA0` to `imageA21` of `lean/SawBound/RawImages.lean`. `strip_data.py` rounds the raw $B,C$ intervals, given in units of $2^{-57}$, outward to $2^{-56}$, and computes all the finite fragment quantities needed in (4), (5). For the raw results of $A_d$, the input of index 0 is $U$, of indices 1 to 10 is $K_jU$, and of indices 11 to 21 is $V_7,\ldots,V_{17}$. Each time, both endpoint vectors used as input are checked and compared with the original tables `freeF,vec`. The original strip computations are described in the sections "The common vertex rule", "Computing B and C" and "Computing A" of `proof.md` in that archive and in `programs/triple.cpp`, `programs/kernel.cpp`; `programs/replay.sh` is the entry point for recomputing the strips. (8) uses the $10i+20$-row setting of the lower computation; see `programs/collect.py`.
* [Du's integer table at a fixed commit](https://raw.githubusercontent.com/math-optimization-problems/c38a-connective-constant/19738a21e918d8fcfc4a297410e9de1b97db4e6d/cert_c38a_span20.json). Only the 20 integer pairs of `B_s_exact_int_scale_2p52` are used; they are converted to the same unit and two-sided bounds for irreducible bridges are recomputed. The original strips and the infinite-height remainder are derived in [Sections 2 to 4 of the proof at that commit](https://github.com/math-optimization-problems/c38a-connective-constant/blob/19738a21e918d8fcfc4a297410e9de1b97db4e6d/PROOF.md), and the original computation is `c38a_transfer_cpu.c`. The CPU replay accompanying that version covers spans up to 14; for spans 15 to 20 the published two-sided intervals are used here.

These two public integer strip bounds are the numerical input of this proof. The checking program starts from them and does not recompute the native strip transfers of either source. The row operator and the two supersolutions of Section 6.3 are built and checked on the spot by `wall.py`. All later comparisons are in integers or rationals. For a logarithm, first split off an integer power of 2 so that the remaining ratio $v$ lies in $[1,2]$, and use $u=(v-1)/(v+1)$ and

$$
 \log v=2\sum_{j=0}^{23}\frac{u^{2j+1}}{2j+1}+\mathcal R,\qquad
 0\le\mathcal R\le 3\cdot3^{-49}.
$$

The remainder bound is a geometric series, since $0\le u\le1/3$. Every rounding, up or down, is in units of $2^{-70}$, and $\log 2$ is computed the same way. Displayed decimals are truncated downward and are not used in any decision. The last line printed by the program is `PASS 526569/200000 1/500000`.
