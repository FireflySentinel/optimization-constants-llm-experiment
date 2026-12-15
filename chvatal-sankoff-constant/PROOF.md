# A strict upper bound for the binary Chvátal–Sankoff constant

Let $`X,Y`$ be independent, each uniformly distributed on $`\{0,1\}^n`$, and let $`L_n`$ be the length of their longest common subsequence. Logarithms are natural. Concatenating common subsequences of two segments shows that $`\mathbb E L_n`$ is superadditive. Since $`0\le L_n\le n`$, the limit $`\gamma_2=\lim_{n\to\infty}\mathbb E L_n/n`$ exists.

**Theorem.** Let

```math
h=13,\quad z=\frac{223}{625},\quad
\lambda=\frac{8116075413730513074}{2^{64}},\quad
r=\frac{z^2}{\lambda(1-z)},\quad q=\frac zr,
```

```math
v_*=\frac{q}{1+z},\qquad
\theta=q\left(q-(1-q)\sum_{j=1}^6 v_*^j\right),\qquad
H=\frac1{1-r}-\frac{\theta}{1-z}.
```

Then

```math
\boxed{\displaystyle
\gamma_2\le
\frac{2\log(2z)+2^{-26}\Delta}{\log\lambda}
<0.82196291938286845},
\qquad
\Delta=\log\frac H{4r}+\sum_{d=1}^\infty\frac{\theta^d}{d(2-q^d)}>0.
\tag{1}
```

For comparison, $`2\log(2z)/\log\lambda=0.82196291940285596\ldots`$. Section 7 also proves that, for every fixed memory length, this redistribution strictly improves the theoretical bound that direct counting gives after taking the infimum over the parameter and the positive vector together. The proof puts a factor on each run of the first string. When a run is shortened, whole matches may be deleted, and the two edges of the true dynamic-programming table are used to prove that the same automaton accepts the shorter path. Distributing the weights of paths of different lengths onto these shorter paths, the run distribution of fair binary strings gives the strict gain in (1).

## 1. Paths and the known certificate

We use the definitions of [Tomar, *Certified upper bounds for the Chvátal–Sankoff constant*, Sections 2–5](https://hexagonmath.org/pdf/2611.00467v2). Write $`\bar c=1-c`$. Each block is

```math
(\bar c^a c,c)\quad\text{or}\quad(c,\bar c^a c),\qquad a\ge0.
```

and for $`a=0`$ the two are counted once. A path $`\pi`$ is a sequence of such blocks; its two projections are written $`X_\pi,Y_\pi`$, its number of blocks $`m(\pi)`$, and its weight is

```math
w(\pi)=z^{|X_\pi|+|Y_\pi|}\lambda^{-m(\pi)}.
```

The true prefix table has the first string along the rows and the second along the columns. Row 0 and column 0 are zero. For equal letters take the upper-left cell plus one; for unequal letters take the maximum of the upper and the left cell. The traceback prefers moving up when the value is kept, then moving left when the value is kept, and otherwise moves diagonally. Cutting a block at each diagonal step, in forward order, gives a canonical path; its two projections are prefixes of the original strings and its number of blocks is $`L_n`$. Prepend $`0^h`$ to both strings and call the resulting true table $`F`$; the original prefix table, shifted by $`h`$ in both coordinates, has its values increased by $`h`$. Starting from $`(h,h)`$, the start and end points $`(I,J),(I',J')`$ of each block satisfy

```math
F(I',J')=F(I,J)+1,\qquad
F(I'-1,J')=F(I',J'-1)=F(I,J).
\tag{2}
```

If $`I'=I+1`$, then $`F(I-1,j)< F(I,J)`$ for $`J< j< J'`$. This comes from the priority of upward moves, and it also holds for the first block because of the zero padding. For all this see Lemmas 2.2 to 2.4 of that paper.

The machine $`M_h`$ truncates the $`a`$ of each block to $`\min(a,h-1)`$. It starts from the corner after the padding and stores the last $`h`$ letters of each string and the last $`h`$ increments of the current last row and last column. Write $`W`$ for the stored table values, rows and columns each indexed $`0,\ldots,h`$. Initially the values on both edges are $`0,1,\ldots,h`$. When a truncated block is read, row 0 is extended to the right and column 0 downward by constants, and the new region is filled by the recurrence above. If the traceback from the new corner by the same rule returns to the old corner, the block is accepted and the two new edges are cut out. The absolute value at the corner is kept here; adding a constant to everything does not affect the recurrence or the decision.

An original path that, after truncation, is accepted from the initial state is called an accepted path. There is a constant $`C<\infty`$ such that for all $`m\ge0`$

```math
\sum_{\pi\ \text{accepted},\ m(\pi)=m} w(\pi)\le C.
\tag{3}
```

Concretely, the $`h=13`$ certificate in Table 1 of Section 5 of Tomar, together with Lemma 4.2 there, gives a positive vector $`v`$ on a closed set of states such that the matrix of (4.1) satisfies $`A_zv\le\lambda v`$. The [exact parameters](https://github.com/tejasvi/chvatal-sankoff-certificates/blob/e921137f4ec5d6e964de75ebb85031718da03198/paper/main.tex#L33-L41) and the [conclusion of the integer certificate](https://github.com/tejasvi/chvatal-sankoff-certificates/blob/e921137f4ec5d6e964de75ebb85031718da03198/paper/main.tex#L332) give exactly the $`z,\lambda`$ above. The matrix weight of each truncated input is the sum of $`z^{a+2}`$ over all its preimages; see (3.2) there. So the left side of (3) equals $`\lambda^{-m}(A_z^m\mathbf 1)(q_0)`$, and one can take $`C=v(q_0)/\min v`$. Below, lengths and runs are always counted before truncation.

## 2. A covering lemma for shortened runs

A maximal segment of equal letters in the first projection is called a run. Every $`c`$ run consists of $`p`$ matched positions followed by $`s`$ skipped positions; $`p=0`$ is allowed. If $`s>0`$, these $`s`$ positions lie in the block $`(c^s\bar c,\bar c)`$ of the $`\bar c`$ that immediately follows. The last run has $`s=0`$. If $`p>0`$, every match block of the run except the first has the form $`E_d=(c,\bar c^d c)`$.

**Lemma.** The following shortenings can be applied simultaneously to the runs of a true canonical path, and the resulting path is an accepted path.

1. Reduce $`s`$ to any integer between $`0`$ and $`s`$, keeping the last letter of the block.
2. If $`p\ge b=2h-1`$, reduce the number of matches to $`p'`$, where $`h\le p'< p`$. Let $`w=p-p'`$. Delete the match blocks number $`h+1`$ to $`h+w`$. Change the gap $`d_i`$ of the original $`i`$-th match block to

```math
e_i=\min(d_i,d_{i+w})\qquad (p'-h+2\le i\le h).
\tag{4}
```

Indices refer to the order of the matches within the run. If this range is empty, nothing is replaced.

**Proof.** First the general comparison. Suppose that $`e`$ match blocks have been deleted up to the current true corner $`(I,J)`$. The two edges of the machine carry strictly increasing labels $`\phi,\psi`$ by true coordinates, with last labels $`I,J`$; at positive indices the letters agree with the letters at the labels; and

```math
W(a,h)+e\le F(\phi(a),J),\qquad
W(h,b)+e\le F(I,\psi(b))
\quad(0\le a,b\le h),
\tag{5}
```

with equality at the corner. Initially the identity labels will do. For the next retained block, including a block whose gap was shortened by operation 1 or by (4), label the letters added to the machine by the corresponding suffixes of the two sides of the true block. Then $`W(a,b)+e\le F(\phi(a),\psi(b))`$ still holds for all new cells: by monotonicity where the edges are extended by constants, because the true coordinates advance by at least one where the letters are equal, and by the max recurrence at the other cells.

By (2), the upper and the left neighbour of the new corner of the machine are at most the old corner value, and by monotonicity at least that value. So the traceback from the new corner first moves diagonally. If the first string has skipped positions, it then moves straight up to the old corner. If the second string has skipped positions, then while tracing back leftward along the row of the old corner, the upper neighbour of each intermediate cell is strictly smaller than the old corner value by $`F(I-1,j)< F(I,J)`$, so the traceback keeps moving left. After acceptance, cutting out the two edges restores (5). This comparison is the same recursion as in Lemma 3.1 of Tomar.

Now operation 2. The first $`h`$ match blocks have already been processed according to (4). Let the true start and end corners of the deleted region be $`(i,j)`$ and $`(i+w,j')`$. Here, in the $`X`$ direction, the first $`h`$ matches, the $`w`$ deleted matches and the following $`p'-h`$ matches read consecutive letters $`c`$. The last letters of the first $`h`$ matches are consecutive in the first string, so the original labels satisfy $`\phi(a)=i-h+a`$ for $`a\ge1`$, and $`\phi(0)\le i-h`$. The machine stays where it is, and the rows of the column edge are relabelled $`\phi'(a)=i+w-h+a`$. Then

```math
W(a,h)+e+w\le F(\phi(a),j)+w\le F(\phi'(a),j').
\tag{6}
```

The last step holds because $`w`$ pairs of $`c`$ can be appended on both sides, with equality at the corner. The rows with positive index are still labelled by $`c`$.

The old columns of the row edge must be kept for a while. Take the old last column as a divider. In the next $`p'-h`$ blocks, the divider and the columns to its left keep the original $`\psi`$ and the offset $`e`$, while the divider and the columns to its right use the new last column $`j'`$, the subsequent true column labels and the offset $`e+w`$. Concretely, after the next $`t`$ letters of the first string have been read, the old-column part is controlled by the true row $`i+t`$, and the new-column part by the true row $`i+w+t`$. The old-column part follows from (5) row by row, since these $`t`$ letters are all $`c`$. As long as the divider column is still in the window, the two comparisons are joined by

```math
F(i+t,j)+w\le F(i+w+t,j')
\tag{7}
```

which pairs $`w`$ more letters $`c`$ on both sides. So the new-column part starts from (6) and follows the general comparison with (7) as its left boundary. More explicitly, each block first fills the cells where the new rows meet the old columns, switches to (7) at the divider, and then fills the cells to its right in order. The values of the new columns on the old rows are controlled by the stored column edge. If a boundary that was cut off is extended again, the constant extension is still controlled by the monotonicity of the true table. The new corner, its neighbours and the upper cells used when tracing back leftward, which are all that the traceback of a block needs, lie at or to the right of the divider; hence every block is accepted, and equality continues to hold at the corner.

At $`t=p'-h`$, if at least $`h`$ new columns have been added, the divider is at most column 0, which carries no letter, and (5) with offset $`e+w`$ already holds. Otherwise the old columns still present must be relabelled. To avoid confusion with the row coordinate $`i`$, write $`a`$ for the order of the matches in the run.

* An old match letter $`c`$ that remains among the last $`h`$ letters, with original order $`a`$, is mapped to the $`(a+w)`$-th match letter $`c`$ of the true string.
* An old gap letter $`\bar c`$ that remains there, if it lies before the $`a`$-th match, must have $`a\ge p'-h+2`$, since at least $`p'-a+1`$ letters $`c`$ follow it. The letters kept from that gap are mapped, in order, to the end of the gap before the $`(a+w)`$-th match of the true string; (4) guarantees that this gap is long enough.

Here $`p'\ge h`$, so the last $`h`$ letters do not go beyond the matched part of the run. The new labels are strictly increasing and come before the true columns to the right of the divider. For each old letter, the interval from its original label to its new label (open on the left, closed on the right) contains at least $`w`$ letters $`c`$: for a match letter one can use the matches $`a+1,\ldots,a+w`$, and for a gap letter the matches $`a,\ldots,a+w-1`$. Column 0 is relabelled as the new label of column 1 minus one; from just after the original label of column 0 up to that point there are also at least $`w`$ letters $`c`$, namely the matches $`a,\ldots,a+w-1`$, where $`a`$ belongs to column 1. As for (7), at each place the offset is made up by the $`w`$ letters $`c`$ after row $`i+t`$. So (5) is restored. Each comparison for operation 2 is completed within one run, and induction along the path proves the lemma. $`\square`$

## 3. Weights before and after shortening

Now fix $`h=13`$ and $`b=25`$. The matched part is shortened only when $`p\ge b`$, and we require $`p'\ge b-6=19`$. Write $`d=p-b`$, $`d'=p'-b`$. Let

```math
A_d=r^d\quad(d\ge0),\qquad A_{-j}=[r(1+z)]^{-j}\quad(1\le j\le6).
```

For $`d\ge-6`$ write $`\mu(d,s)=A_d z^s`$. The allowed changes are $`s'\le s`$ together with either $`d'=d`$, or $`d\ge0`$ and $`-6\le d'< d`$. Fix the complete block sequence of the output and the index of the run, and fix the parameters before and after the change. Then

```math
\sum_{\text{all preimages }\pi\text{ of this step}} w(\pi)
\le w(\pi')\,\frac{\mu(d,s)}{\mu(d',s')}.
\tag{8}
```

Indeed, the $`s-s'`$ restored positions can only be added to the immediately following $`\bar c`$ match block, so there is at most one way to restore them, with weight ratio $`z^{s-s'}`$. If $`w=p-p'`$ matches are to be restored, the blocks are inserted after the $`h`$-th match; each block $`E_a`$ has weight $`z^{2+a}/\lambda`$, and the sum over $`a\ge0`$ is $`r`$.

If $`p'=b-j< b`$ and matches are deleted, (4) involves exactly $`j`$ pairs of gaps. Since $`w\ge j`$, these pairs are disjoint, and the second member of each pair lies in the deleted region. For a fixed output gap $`e`$,

```math
\sum_{\substack{x,y\ge0\\\min(x,y)=e}} z^{x+y-e}
=z^e\frac{1+z}{1-z}\le\frac{1+z}{1-z}.
```

so compared with $`r^w`$ there is at most an extra factor $`(1+z)^j`$, which gives (8). If $`p<19`$, only operation 1 is applied, and the weight ratio is $`z^{s-s'}`$ alone. The reverse count does not require the preimages to be canonical.

## 4. Redistribution over the runs of the first string

Let $`k=26`$ and define

```math
P_t=2^{-t-1},\quad Q_t=\frac{r^t(1-\theta q^t)}H,\quad
g_t=\frac{P_t}{Q_t}\qquad(t\ge0).
```

Both $`P`$ and $`Q`$ are probability distributions. For a run of length $`\ell< k`$ put $`g(\ell)=1`$, and otherwise $`g(k+t)=g_t`$. For a string $`A`$, let $`G(A)`$ be the product of $`g`$ over all its runs, the empty product being one. We now show that after each run is multiplied by this factor, the weight can be distributed by the operations of the lemma so that every output path receives total weight at most its own $`w`$.

We consider only $`\ell\ge k`$, and shorten only to $`\ell'\ge k`$. First suppose $`p\ge19`$; the parameters lie in

```math
\mathcal D=\{(d,s)\in\mathbb Z^2:d\ge-6,\ s\ge0,\ d+s\ge1\},
\qquad t=\ell-k=d+s-1.
```

In $`\mathcal D`$, call the changes allowed in Section 3 downward moves. This defines a partial order, staying in place included. On each $`t`$,

```math
\sum_{d+s=1+t}\mu(d,s)
=\sum_{d=0}^{1+t}r^d z^{1+t-d}+z^{1+t}\sum_{j=1}^6 v_*^j
=\frac{r}{1-q}\,r^t(1-\theta q^t).
\tag{9}
```

Let $`f_t=g_t-1`$. By (9), $`\sum_{\mathcal D}\mu(d,s) f_t=0`$. It suffices to prove that every upper set $`\mathcal U`$ satisfies

```math
\sum_{(d,s)\in\mathcal U}\mu(d,s)f_t\ge0.
\tag{10}
```

An upper set is one that, with each of its points, contains every point that can move down to it. Taking complements, the source mass $`\mu g_t`$ of each lower set does not exceed its target capacity $`\mu`$. For fixed $`n`$ only finite lower sets with $`p+s\le n`$ are used. The points reachable from any batch of sources form a lower set, whose capacity suffices for the mass of that batch. Hence the mass of each source can be distributed over the points reachable from it; this is the flow condition for a finite bipartite graph. Directly: in a network, put an edge from the start to each source with its mass as capacity, edges of infinite capacity from each source to the targets reachable from it, and an edge from each target to the end with the target capacity. Every finite cut has capacity at least the total source mass, so a maximum flow sends all the mass.

To prove (10), write

```math
Z(m)=\sum_{a\ge0}z^a f_{m+a},\qquad B(m)=\sum_{d\ge0}r^d Z(m+d)
\quad(m\ge0).
```

These numbers satisfy the following rational inequalities; the computation is in Section 6.

```math
f_0,f_1,f_2<0,\quad f_t>0\ (t\ge3),\quad
-0.009< Z(0)<0,\quad -0.023< Z(1)<0,\quad Z(2)>0.
\tag{11}
```

In the column $`d=0`$, the upper set takes $`s\ge l`$, where $`l\ge1`$ and $`l=\infty`$ is allowed. Hence the whole region $`d\ge0,\ s\ge l`$ is taken. Each column $`d=-j<0`$ takes at most a tail inside $`s\ge\max(l,1+j)`$.

Consider the remaining region $`d\ge1,\ 0\le s< l`$. Measured by $`\mu`$, the proportion of each diagonal $`t`$ in this region that the upper set takes is non-decreasing in $`t`$. Indeed, for given $`t`$ the weight of $`s`$ is proportional to $`q^s`$ on the range $`0\le s\le\min(t,l-1)`$. When the upper limit increases by one, the $`s`$ at the same quantile stays the same or increases by one, as the cumulative distribution $`(1-q^{s+1})/(1-q^{M+1})`$ (with upper limit $`M`$) shows directly. So $`s`$ and $`d=1+t-s`$ can both be non-decreasing. By the single sign change in (11), the contribution of the upper set in this region is at least the smaller of zero and the contribution of the whole region. Precisely, replacing all the proportions by the proportion on $`t=2`$ can only decrease the contribution or leave it unchanged.

If this region is taken entirely, the upper set misses only initial segments of the columns $`d\le0`$. Each column starts at $`t=0`$, and the weighted sum over any initial segment is non-positive, because $`Z(0)<0`$ and $`f_t`$ is first negative and then positive. So (10) follows from the total being zero.

If none of this region is taken, the upper set is empty when $`l=\infty`$. Otherwise put $`m=l-1`$ and divide the contribution by $`z^l`$; the part with $`d\ge0`$ is then exactly $`B(m)`$. In the column $`d=-j`$, the contribution of any allowed tail is at least the smaller of those of the empty tail and of the longest allowed tail, again by the sign change in (11). Hence it suffices that

```math
B(m)+\sum_{j=1}^6 v_*^j z^{-\min(j,m)}
\min\{0,Z(\max(m-j,0))\}\ge0 .
\tag{12}
```

For $`m\ge8`$ every term is non-negative. The rational bounds for the other cases are in Section 6. This proves (10).

When $`p<19`$, $`p`$ is fixed and only $`s`$ decreases; the source mass and the target capacity are $`z^s g_t`$ and $`z^s`$. As above, $`Z(0)<0`$ and the sign change ensure that every initial segment meets the capacity condition, so the mass can be distributed in the same way.

Dividing the mass that each source sends to each target by its own source mass gives the probabilities of the operations. By (8), after multiplication by the factor and redistribution, the sum of the weight ratios over all preimages with fixed output parameters is at most the mass received divided by the target capacity, hence at most one. There are no transfers between long and short runs, and the index and letter of every run are kept. The runs are processed from left to right, each time first multiplying by the $`g`$ of the run and then redistributing. The lengths of the other runs are unchanged, so the product of these factors is exactly $`G(X_\pi)`$ of the original path. Applying the bound on the sum of weight ratios run by run, every output path receives total weight at most its own $`w`$.

Let $`\mathcal C_n`$ be the set of distinct canonical paths produced by all input pairs of length $`n`$. The covering lemma ensures that the outputs are accepted, and their numbers of blocks are at most $`n`$, so by (3)

```math
\sum_{\pi\in\mathcal C_n} w(\pi)G(X_\pi)\le (n+1)C.
\tag{13}
```

## 5. Back to uniform inputs

Appending one letter to $`A`$ multiplies $`G`$ by at most $`1/(2r)`$. A new run has factor one; on first reaching length $`k`$ the factor is $`P_0/Q_0<1`$; after that, the ratio from $`\ell-1`$ to $`\ell`$ is $`(1-\theta q^{t-1})/(2r(1-\theta q^t))\le1/(2r)`$, where $`t=\ell-k`$. Since $`z< r`$ and $`2z<1`$, if a canonical path $`\pi`$ consumes $`i,j`$ letters, the total contribution to $`\mathbb E[\lambda^{-L_n}G(X)]`$ of all inputs that correspond to it is at most

```math
2^{-i-j}\lambda^{-m(\pi)}G(X_\pi)(2r)^{-(n-i)}
\ \le\ (2z)^{-2n}w(\pi)G(X_\pi).
```

Here we used only that the two given prefixes have probability $`2^{-i-j}`$. By (13) and the concavity of the logarithm,

```math
-(\log\lambda)\,\mathbb E L_n+\mathbb E\log G(X)
\le -2n\log(2z)+\log((n+1)C).
\tag{14}
```

In a fair string, a run that starts at a given position, has length exactly $`\ell`$ and touches neither end has probability $`2^{-\ell-1}`$. The expected lengths of the two end runs are uniformly bounded and $`|\log g(\ell)|=O(1+\ell)`$, so summing length by length, with the summable geometric tail as control,

```math
\lim_{n\to\infty}\frac{\mathbb E\log G(X)}n
=\sum_{\ell\ge1}2^{-\ell-1}\log g(\ell)
=2^{-k}\sum_{t\ge0}P_t\log\frac{P_t}{Q_t}.
```

The last sum is strictly positive by $`-\log x\ge1-x`$ and $`Q_0\ne P_0`$. Since $`\sum_t tP_t=1`$, expanding $`-\log(1-\theta q^t)`$ and summing the geometric series shows that this sum equals

```math
\log\frac{H}{4r}+
\sum_{d\ge1}\frac{\theta^d}d\sum_{t\ge0}P_t q^{dt}
=\log\frac{H}{4r}+\sum_{d\ge1}\frac{\theta^d}{d(2-q^d)}=\Delta.
```

Dividing (14) by $`n`$ and taking the limit gives the analytic bound in (1).

## 6. Rational bounds

The script [check.py](check.py) in this directory recomputes every bound of this section in exact rational arithmetic.

Substituting the parameters gives $`0.44985< r<0.44987`$, $`0.79313< q<0.79314`$, $`0.40741<\theta<0.40742`$. Comparing the values of $`g_t`$ at $`t=0,1,2,3`$ directly gives

```math
0.999< g_0<1,\quad 0.972< g_1<0.973,\quad
0.983< g_2<0.984,\quad 1.020< g_3<1.021 .
```

Since $`g_{t+1}/g_t`$ is increasing, $`g_t>1`$ for $`t\ge3`$. Taking the first 15 terms of $`Z(m)`$, the remainder for $`m=0,1,2`$ lies between zero and

```math
\frac{H}{2(2r)^m(1-\theta)}
\frac{(z/(2r))^{15}}{1-z/(2r)}
```

which gives (11). Next let $`c_0=9/1000,\ c_1=23/1000,\ c_i=0`$ ($`i\ge2`$), and let

```math
B_0(m)=\sum_{i=0}^{14}\frac{r^{i+1}-z^{i+1}}{r-z} f_{m+i},
\qquad
C_0(m)=\sum_{j=1}^6 v_*^j z^{-\min(j,m)}c_{\max(m-j,0)} .
```

Regrouping the series of $`B(m)`$ by $`d+a=i`$, the omitted terms are all positive, so the left side of (12) is at least $`B_0(m)-C_0(m)`$. The two rows below are bounds obtained by rounding these two rational expressions down and up, respectively.

```math
\begin{array}{c|rrrrrrrr}
m&0&1&2&3&4&5&6&7\\\hline
\lfloor 1000B_0(m)\rfloor&16&54&171&347&574&848&1171&1543\\ 
\lceil 1000C_0(m)\rceil&13&35&92&146&227&335&446&445
\end{array}
```

Finally, take the first 30 terms of the series in (1); the remainder lies between $`0`$ and $`\theta^{31}/(31(1-\theta))`$. For $`x=2z,\lambda,H/(4r)`$ put $`v=(x-1)/(x+1)`$ and use

```math
\left|\log x-2\sum_{j=0}^{25}\frac{v^{2j+1}}{2j+1}\right|
\le \frac{2|v|^{53}}{53(1-v^2)}.
```

Substituting the rational lower and upper endpoints obtained in this way gives

```math
0.00110129491822<\Delta<0.00110129491828,
\qquad
0.82196291938286844<
\frac{2\log(2z)+2^{-26}\Delta}{\log\lambda}
<0.82196291938286845 .
```

This proves the theorem. $`\square`$

## 7. Strictness for every fixed memory length

**Corollary.** Fix any $`h\ge2`$. For the same machine $`M_h`$, even when the parameter $`0< z<1/2`$ and the positive-vector certificate $`A_zv\le\lambda v`$ ($`0<\lambda<1`$) are optimized together, the infimum of the direct-count bound $`2\log(2z)/\log\lambda`$ is strictly lowered by the above redistribution over runs.

**Proof.** For $`0< z<1`$ let

```math
S_m(z)=\sum_{\pi\ \text{accepted},\ m(\pi)=m} z^{|X_\pi|+|Y_\pi|},
\qquad \Lambda(z)=\limsup_{m\to\infty} S_m(z)^{1/m}.
```

There are only finitely many truncated inputs, and the total weight of each is strictly positive and continuous in $`z`$. When $`z`$ changes, the ratio of the values of $`S_m`$ lies between the $`m`$-th powers of the smallest and the largest weight ratio of the inputs, so $`\Lambda`$ is continuous. By (3), every certificate has $`\lambda\ge\Lambda(z)`$. Conversely, for any $`\lambda>\Lambda(z)`$, $`v=\sum_{m\ge0}\lambda^{-m}A_z^m\mathbf 1`$ is finite on the reachable states. Indeed, prefixing a fixed path of positive weight from the initial state to a given state bounds the series at that state by a constant multiple of the series at the initial state. Then $`A_zv=\lambda(v-\mathbf1)`$.

We first prove

```math
B:=\frac{2z^2}{1-z}<\Lambda(z)\le\frac{2z^2(1+z)}{1-z}.
\tag{15}
```

The right side is the total weight of all single blocks. For the left side, consider the states in which all increments of the last row are one and the last increment of the last column is one; the initial state is of this kind. Every block $`(\bar c^a c,c)`$ can be appended and keeps the state in this class. Indeed, since all increments of the last row are one, each new row copies the previous row cell by cell on the old columns. The value of the new column on the row of the old corner is still the old corner value, because the last increment of the last column is one. The following letters $`\bar c`$ differ from the letter of the new column, and only the final $`c`$ adds one, so the traceback returns to the old corner. The total weight of these blocks is $`B`$.

One more path, of $`N=4h+1`$ blocks, can be added. First match $`0^h1^h`$ letter by letter synchronously in the two strings, then append $`(0,10)`$, then the same synchronous matching of $`0^h1^h`$. When the last increments on both sides are one, every synchronous match is accepted and keeps this property. After $`h`$ zeros, the stored letters on both sides are all zero. After $`j`$ further ones, the last $`j`$ positions are ones and all increments are one. In the induction, an added one keeps the old value on the old run of zeros because of the mismatch, and on the old run of ones because the increments are one; only the new corner increases by one. So after each round of synchronous matching of $`0^h1^h`$, all increments on both sides are one. In this state $`(0,10)`$ is accepted, because within the old rows both new columns copy the old last column, so after the diagonal step the traceback must move left. This path returns to the class of states above, and it differs from the paths that use only blocks of the first kind. Concatenating groups of $`N`$ blocks repeatedly gives $`\Lambda(z)\ge (B^N+z^{2N+1})^{1/N}>B`$.

So the infimum of all direct-count bounds equals

```math
\inf_{\substack{0< z<1/2\\\Lambda(z)<1}}
\frac{2\log(2z)}{\log\Lambda(z)}.
```

By (15), this ratio tends to one as $`z\downarrow0`$ and is less than one for $`0< z<1/3`$. Moreover $`\Lambda(1/2)>1`$, so the feasible region stays away from $`1/2`$, and at the boundary where $`\Lambda(z)\uparrow1`$ the ratio tends to $`+\infty`$. Hence the infimum is attained at an interior point. Taking $`\lambda=\Lambda(z)`$ there, we have $`\lambda<4z^2< z/(1-z)`$, while (15) gives $`\lambda>2z^2/(1-z)`$; together, $`z< r<1/2`$.

In this case the right side of (3) is replaced by $`C_\epsilon\exp(\epsilon m)`$, valid for every $`\epsilon>0`$; after dividing (14) by $`n`$ this adds at most $`\epsilon`$, which is finally sent to zero.

For general $`h`$ only the case of Section 2 in which (4) is empty is needed. Take $`b=2h-1`$ and $`k=b+a-1`$, with the positive integer $`a`$ so large that $`\theta=q^a`$ satisfies $`H/(1-\theta)<2`$. This is possible because $`H=1/(1-r)-\theta/(1-z)`$, $`q<1`$ and $`1/(1-r)<2`$. The $`P_t,Q_t,g_t`$ of Section 4 are used again. Now $`Q_0>P_0`$ and $`Q_{t+1}/Q_t`$ decreases to $`r<1/2`$, so $`\sum_{i\le t} Q_i\ge\sum_{i\le t}P_i`$, and $`P`$ can be moved down onto $`Q`$ by matching quantiles.

Concretely, take only the region $`p\ge b`$, with $`d=p-b\ge0`$ and $`\mu=r^d z^s`$. On $`p+s=k+t`$ the sum of $`\mu`$ is $`r^{a-1}r^t(1-\theta q^t)/(1-q)`$. For $`\mu g_t`$, first choose the shorter length by the redistribution above, and then choose the two coordinates according to the distribution of $`\mu`$ at that length. The second step is also a downward move: each time the length decreases by one, the distribution of $`s`$ is the geometric distribution with weights $`q^s`$ with its last term removed, so at the same quantile $`s`$ stays the same or decreases by one, and hence $`d`$ does not increase. For $`p< b`$, only $`s`$ is shortened. Here $`g_t-1`$ is first negative and then positive, with $`Q_t`$-weighted total zero, and $`z^t/Q_t`$ is decreasing, so the $`z^t`$-weighted sum over any initial segment is non-positive. This gives the redistribution on both regions. The quantity $`2^{-k}\sum_t P_t\log(P_t/Q_t)`$ obtained as in Section 5 is strictly positive, so the infimum of the direct-count bound is strictly lowered. $`\square`$
