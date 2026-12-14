# A general upper bound for the subtour LP of metric TSP

## 1. Result and notation

**Theorem.** Let $n\ge3$ and let $c$ be any nonnegative symmetric metric on $n$ points. Let $\operatorname{SEP}(c)$ be the minimum cost of the subtour LP on the complete graph: nonnegativity, degree $2$ at every vertex, and capacity at least $2$ across every nontrivial cut. Then

$$
\operatorname{TSP}(c)\le
\left(\frac32-4.90\cdot10^{-18}\right)\operatorname{SEP}(c).
$$

Hence the supremum of [constant 75a of Tao's table](https://teorth.github.io/optimizationproblems/constants/75a.html) satisfies the same upper bound. The saving is strictly larger than the $371494773516081479041/133333333517622666730346463630000000000$ of Song's Lemma 4.58.

Throughout, [K1](https://arxiv.org/pdf/2007.01409v6) and [K2](https://arxiv.org/pdf/2105.10043v3) are the algorithm paper and the integrality-gap paper of Karlin, Klein and Oveis Gharan, and [S](https://arxiv.org/pdf/2609.34600v1) is Song's paper. Citations refer to the linked versions. All decimals denote exact rationals.

Take an optimal LP solution and split one vertex into $u_0,v_0$: each copy receives half of the value of every edge originally incident to the vertex, at unchanged cost, and an edge $e_0$ of value $1$ and cost zero is added between the two copies. Write $x^0$ for the solution after splitting. For a side containing exactly one copy, the cut capacity outside $e_0$ is the average of the two capacities obtained before splitting by putting the vertex on either side, so it is at least $1$ (if one of these two cuts is empty, the other is a singleton cut and the average is exactly $1$). All other cuts are unchanged. Let $V$ be the new vertex set, $E=\operatorname{supp}(x^0)\setminus\{e_0\}$, $x=x^0|_E$, $R=V\setminus\{u_0,v_0\}$ and $L=c\cdot x=\operatorname{SEP}(c)$. Below, sums of edge vectors are restricted to $E$, $z(D)=\sum_{e\in D}z_e$ and $D_T=|D\cap T|$. We write $\delta S$ for a cut and $E(X,Y)$ for the set of edges between two disjoint sets.

By K2 §2.1, Fact 2.2, $x$ lies in the spanning tree polytope. Let $T$ be the maximum-entropy tree with marginals exactly $x$; it exists because the distributions with these marginals form a nonempty compact slice of a finite-dimensional probability simplex. Each copy has degree at least one in $T$ and expected degree exactly one, so both copies are almost surely leaves, and $(\delta R)_T=2$. Let $J(T)$ be the minimum cost of an $O$-join on $E\cup\{e_0\}$, where $O$ is the set of odd-degree vertices of $T$. By the $O$-join polytope of K2 Proposition 2.4 and linear programming duality, there are nonnegative weights $\lambda_T(S)$, placed only on cuts with $\varnothing\ne S\subseteq R$ and $(\delta S)_T$ odd, such that

$$
J(T)=\sum_S\lambda_T(S),\qquad
\sum_{S:e\in\delta S}\lambda_T(S)\le c_e.
$$

Cuts crossing $e_0$ receive no positive weight, and for every other cut we take the side that does not contain both copies. Fix one optimal family of weights for each tree. Write $\epsilon_S=x(\delta S)-2$ and define

$$
d_T^t(e)=\sum_{\substack{S:e\in\delta S\\\epsilon_S<t}}\lambda_T(S),
\qquad F(t)=\mathbb E\langle x,c-d_T^t\rangle .
$$

Integrating each cut separately gives

$$
\frac L2-\mathbb E J(T)
=\int_0^\infty\frac{F(t)}{(2+t)^2}\,dt. \tag{1}
$$

Indeed, $\int_{\epsilon_S}^{\infty} x(\delta S)(2+t)^{-2}\,dt=1$. This lets us compare, at each $t$ separately, how two trees cover the same edge costs.

## 2. Comparing two trees

Fix $0<t\le H=1.97\cdot10^{-9}$. Following K2 Definitions 4.12–4.14, split the cuts with $\epsilon_S<t$ into the family $\mathcal D$ of cuts crossed on both sides and the family $\mathcal A$ of the others, which includes the cuts that are not crossed at all. Near-min cuts are always taken on the side that contains no copy. Let

$$
Y=\mathbb E\sum_{S\in\mathcal D}\lambda_T(S)x(\delta S).
$$

By S Lemma 4.52 with amplitude $1$ there is a nonnegative random vector $r$ with $r(\delta S)\ge1-t$ on every odd near-min cut crossed on both sides and $\mathbb E r_e\le5tx_e$. The lemma allows $t\le1/10$ and requires only that the spanning tree distribution have marginals $x$. Applying the price constraints tree by tree,

$$
Y\le\frac{2+t}{1-t}\mathbb E\langle c,r\rangle
\le\frac{5t(2+t)}{1-t}L. \tag{2}
$$

Below we construct an edge set $B$ and a random edge vector $w=w(T)$, possibly using auxiliary randomness. Let $x_B$ equal $x$ on $B$ and zero elsewhere. The properties we need are

$$
\begin{aligned}
&w\le x,\qquad g:=\mathbb E w-5.1t x_B\ge0,\\
&g(\delta S)\ge k x(\delta S)
 \quad(S\in\mathcal A,\ S\ne R),\qquad k=1.98\cdot10^{-8},
\end{aligned} \tag{3}
$$

$$
\mathbb E\sum_{S\in\mathcal A}\lambda_T(S)w(\delta S)
 \le5.1t\langle c,x_B\rangle . \tag{4}
$$

Let $T'$ have the same distribution as $T$, independent of $T$ and of its auxiliary randomness. Pricing the vector of $T$ with the cut weights of $T'$, independence and (3) give

$$
\begin{aligned}
\langle c,g\rangle
&\ge \mathbb E\langle d_{T'}^t,w(T)-5.1t x_B\rangle\\
&\ge k(L-F(t)-Y).
\end{aligned}
$$

Now use the cut weights of $T$ itself. The uncovered part $\langle c-d_T^t,w(T)\rangle$ has expectation at most $F(t)$, the part on $\mathcal D$ is at most $Y$, and the rest is paid for by (4). Hence $\langle c,g\rangle\le F(t)+Y$. Combining the two estimates,

$$
F(t)\ge \left(\frac{k}{1+k}-\frac{5t(2+t)}{1-t}\right)L. \tag{5}
$$

It remains to prove (3) and (4). The dual constraint on each edge allows the cost of a single edge to be split arbitrarily.

## 3. Hierarchy and payment vector

Build a hierarchy for $\mathcal A$ with K2 Appendices A and B (Lemma A.1, Theorem 6.2, Definition B.1, Fact B.4). The root is $R$. Take the connected components of the crossing relation between cuts, keeping single-cut components. Every component with two or more cuts can be represented by a polygon without interior atoms. Call its root atom $a_{\mathrm{root}}$ and the other atoms, in order, $a_1,\ldots,a_{m-1}$, with $m\ge4$. The hierarchy inserts $P=\bigcup_{i=1}^{m-1}a_i$ with these atoms as its direct children. The component cuts are proper intervals of the children. A node with exactly two children is also treated as a polygon and called a triangle. The other internal nodes are called degree nodes.

Take $d=7t$ and $d_0=2\cdot10^{-8}$. Every cut of the hierarchy has capacity at most $2+d$. For a polygon $P$, let $A_P,B_P$ be the edge sets from its first and its last child to $V\setminus P$, and $C_P$ its remaining outgoing edges. The two end edge sets and the edge sets between adjacent children all have capacity at least $1-d$, and $x(C_P)\le d$. These are direct estimates of K2 Theorem 6.2; the single-cut components that are kept have excess less than $t$. In a triangle $C_P=\varnothing$, and the three edge sets have capacity at least $1-d/2$, obtained by adding two of the three cut capacities, subtracting the third, and dividing by two. Here $7H<d_0$, so this is a hierarchy with error at most $d_0$ as required in S Lemma 4.47. We use the geometric bounds above directly, together with the payment lemmas that hold for every such hierarchy. The threshold range under which S takes $d=14t$ (S §3.1 and the paragraph after the proof of Lemma 4.49) is used only in that paper's combinatorial steps; S Lemmas 4.47 and 4.48, which are used here, make their own assumption on the hierarchy error.

Edges with neither endpoint a copy are classified by the least common ancestor of their endpoints. If it is a polygon the edge is a bottom edge, and $B$ is the set of all bottom edges. If it is a degree node the edge is a top edge. All top edges between two distinct children of a degree node form a bundle. For a child $v$, the edges from $v$ that leave the parent are upward edges, with total $x$-mass $U_v$; the edges from $v$ to a sibling are horizontal edges. By the cut identity for the parent, $v$, and the parent minus $v$, $U_v\le1+d$.

Fix all parameters of row 3 of S Definition 4.2, with payment amplitudes $\beta=\tau=1$. That paper also has a parameter called $t$, which is always $1$ and is unrelated to the threshold here. The values and abbreviations used in this proof are

$$
\begin{gathered}
h=0.00471839213351,\quad r_0=0.00194637284476,\quad
q=5.37792621474281,\\
p=0.00001028003047,\quad s=1.75743198589334,\quad
\alpha=2d_0,\quad V_*=\tfrac12+qh,\\
f=1-\frac{2((q+1)h+2d_0h)}{1+2qh}-10^{-11},\\
\vartheta=\frac{(1-r_0)(1-2r_0-2d_0)}{1+d_0}-10^{-9},
\quad\chi=\vartheta r_0,\quad \gamma=1-\chi,\quad
\sigma=\chi+2\chi^2+d_0,\\
\rho=1-\frac{\sigma+5d_0+2d_0\sigma+6d_0^2}{1-\sigma-2d_0},\qquad
a=p r_0(\vartheta\rho-2d_0/r_0-10^{-9}),\\
a_b=p\big[s-(1+d_0)(7/4+h/2+3d_0/2)-2d_0s\big].
\end{gathered}
$$

Here $q,r_0,f$ are S's $k_{\rm good},r,1-\epsilon_B$. Direct substitution, after clearing positive denominators, gives

$$
\begin{gathered}
a>a_0:=1.985\cdot10^{-8},\qquad p(1-\gamma(1+\alpha))\ge a,\qquad
a_b>5.214\cdot10^{-8},\\
a_b-5.1H>b_0:=4.20\cdot10^{-8},\qquad
\gamma f>0.94,\quad \gamma>0.998,\quad
0.942<f<0.943,\quad V_*<0.526,\quad sp<1.9\cdot10^{-5}.
\end{gathered} \tag{6}
$$

We use the good/bad classification, the events and the payment formulas of S Lemmas 4.31, 4.39, 4.43, 4.45, 4.47 and 4.48, and state below the properties used and the choice of matching. All bottom edges are good, and every edge meeting a copy is bad. Under a given degree node the bad horizontal bundles form a matching, every bad bundle has capacity at most $1/2+h$, and each of its endpoints $v$ has $U_v\le V_*$. A degree node with three children has no bad horizontal bundle (S Lemmas 4.22, 4.23 and 4.39). For a degree node with $n$ children set

$$
f_v=\begin{cases}
 f & v\text{ meets a bad horizontal bundle and }0.1\le U_v\le0.9,\\
 1 & \text{otherwise},
\end{cases}
\qquad
Z_v=1+\mathbf 1_{\{n\ge4,\ U_v\le0.1\}} .
$$

The matching we need consists of nonnegative numbers $m_{ev}$, where $e=uv$ ranges over the good horizontal bundles. In a bundle subscript, $x_e=x(e)$ is the capacity of the whole bundle. The matching conditions are

$$
\sum_{e\ni v}m_{ev}=Z_vU_v,\qquad
f_um_{eu}+f_vm_{ev}\le(1+\alpha)x_e. \tag{7}
$$

Let $w$ be the negative of the payment vector $s^{\rm pay}$ of S Lemma 4.47, before any correction is added. Concretely, $w$ is the reduction vector $r^{\rm red}$ minus the payment increments (K1 §7, equations (32)–(34)). The reduction of a good top edge is its capacity times the average of the indicators of the events at its two ends, each of which has probability $p$. The reduction of a bottom edge $i$ whose least common ancestor is the polygon $P$ is $x_i\mathbf1_{M_P}$, where $\Pr(M_P)=sp$. Bad edges are always zero. Increments are nonnegative. The matching and the classification are fixed before the tree is drawn. By the lemmas above, for every matching satisfying (7):

* $w_i\le x_i$; $\mathbb Ew_i\ge a x_i$ on good top edges and $\mathbb Ew_i\ge a_b x_i$ on bottom edges.
* If a child $v$ of a degree node is an odd cut, then $w(\delta v)\le0$.
* If the polygon $P$ fails the left condition "$(A_P)_T$ is odd and $(C_P)_T=0$", then for every edge set $D$ between distinct children of $P$ with capacity at least $1-d/2$,

$$
w(A_P)+w(D)+\sum_{i\in C_P}\max(w_i,0)\le0.
$$

The same holds on the right.

Condition (7) is all that the payment proof requires of the matching. In the next section the original matching is kept for degree nodes with three children; in the other cases the expected bounds on top edges are also checked directly from the increment formulas. The reductions and increments of bottom edges do not depend on the matching.

## 4. Reserving capacity for some children

For each degree node let

$$
z_v=0.002\,\mathbf 1_{\{v\text{ meets a bad horizontal bundle},\ U_v<0.48\}} .
$$

We may additionally choose $l_{ev}\ge0$ in (7) with

$$
\sum_{e\ni v}l_{ev}=z_v,\qquad
f_um_{eu}+f_vm_{ev}+l_{eu}+l_{ev}\le(1+\alpha)x_e. \tag{8}
$$

To see this, let each good bundle supply total capacity $(1+\alpha)x_e$ to its two ends, and give each endpoint $v$ demand $f_vZ_vU_v+z_v$. Once all demands are met, take $z_v$ out as $l$ and divide the rest by $f_v$ to obtain $m$. By max-flow min-cut it suffices that for every set of children the total demand is at most the total supply of the good bundles meeting it.

First let $W$ be a nonempty proper subset, $j$ the number of distinct bad horizontal bundles meeting $W$, and $w_0=|W|$. For each of these bad bundles choose one endpoint in $W$; the chosen endpoints are distinct. Each chosen endpoint has demand at most $V_* f$: for $U_v\le0.1$ the demand is at most $0.202$, for $0.1<U_v<0.48$ at most $0.482$, and otherwise at most $V_* f$. By the definition of the parameters,

$$
V_* f=\tfrac12-h-2d_0h-10^{-11}V_*>0.495 .
$$

Unchosen children have demand at most $1+d$. All horizontal bundles meeting $W$ have total capacity at least $w_0-d/2$, since twice this capacity equals the sum of the cut capacities of the children in $W$ plus the cut capacity of the union of the other children, minus the capacity of the parent cut. So supply minus demand is at least

$$
\begin{aligned}
&(1+2d_0)\big(w_0-d/2-j(1/2+h)\big)
-j V_* f-(w_0-j)(1+d)\\
&=(2d_0-d)(w_0-j)+j(d_0+10^{-11}V_*)-(1+2d_0)d/2>0 .
\end{aligned}
$$

The last step uses $w_0\ge1$ and $d\le d_0$.

For the set of all children: if $n=3$ no reservation is needed, and we take the matching of S Lemma 4.39 directly. If $n\ge5$, the good bundles have total capacity at least $n-1-d/2-(n/2)(1/2+h)$ and the demand is at most $2+d+0.102n$; the former is already larger at $n=5$ and grows faster. If $n=4$ with at most one bad bundle, the supply is at least $3-d/2-(1/2+h)$ and the demand at most $2+d+0.408$. If $n=4$ with two bad bundles, every child meets a bad bundle and $U_v\ge2-3V_*>0.1$, so the demand is at most $f(2+d)+0.008$, less than the lower bound $2-2h-d/2$ on the supply. Here we used that $\sum_v U_v$ equals the capacity of the parent cut. This proves (8).

## 5. Lower bound when pricing with the other tree

By (6), $g_i$ is at least $a_0x_i$ on good top edges, at least $b_0 x_i$ on bottom edges, and zero on bad edges. To control a whole cut we also need the capacity reserved in (8) and the actual types of the upward edges.

For a child $v$ of a degree node, let $G_v,b_v^{\uparrow},D_v$ be the capacities of the good top edges, the bottom edges and the bad edges among its upward edges, so that they sum to $U_v$. Let $I_v$ be the total capacity of its good horizontal bundles. Set

$$
Q_v=\frac1p\mathbb E\!\left[
\mathbf1_{\{(\delta v)_T\ {\rm odd}\}}\,r^{\rm red}(\text{upward edges of }v)\right],
\qquad
\ell_v=\frac{Q_v}{U_vZ_v},
$$

with $\ell_v=0$ when $U_v=0$, the corresponding allocation term in the increments then being zero as well. By K1 equations (33), (34), (37), every good horizontal bundle $e=uv$ satisfies

$$
g(e)=\mathbb Ew(e)=p(x_e-m_{eu}\ell_u-m_{ev}\ell_v). \tag{9}
$$

S Lemma 4.45 and its proof give the following estimates.

1. $Q_v\le U_v-D_v$. Per unit of good top edge the conditional odd probability is at most $1$; on bottom edges the conditional odd probability times $s$ is at most $s q_0<1$; bad edges have no reduction (S pp. 62–63).
2. If $U_v\ge\sigma$, then $Q_v\le\gamma f_v U_v$. Hence always $\ell_v\le f_v$, and for $n\ge4$ even $\ell_v\le\gamma f_v$: when $U_v<\sigma<0.1$ we have $f_v=1$, and $Z_v=2$ if $n\ge4$.
3. If $v$ meets a bad horizontal bundle and $0.48\le U_v\le V_*$, then $Z_v=1$, $f_v=f$ and

$$
Q_v\le0.92 G_v+\gamma f b_v^{\uparrow}. \tag{10}
$$

These are the two estimates given separately on S pp. 65–66 in the case $0.1\le U_v\le0.9$: a good top edge has conditional odd probability at most $0.92$ under the reduction event at either endpoint, and on bottom edges Lemma 4.42 gives $s q_{\rm bad}\le(1-\chi)(1-\epsilon_B)$.

For $n\ge4$, (8), (9) and the second estimate directly give $g(e)\ge p(1-\gamma(1+\alpha))x_e$; payments within a bundle are proportional to capacity, so the bound holds edge by edge. Summing over the good horizontal bundles at $v$ and keeping the two slack terms at the end $v$,

$$
\sum_{e\ni v\ {\rm good}}g(e)\ge
a_0 I_v+p\gamma z_v+p(\gamma f_v Z_vU_v-Q_v).
\tag{11}
$$

This follows by substituting $\gamma$ times the capacity inequality of (8) into (9) and dropping the nonnegative slack at the other end.

If $v$ meets a bad horizontal bundle, then $n\ge4$ and $I_v\ge1.5-h-U_v$. If $U_v<0.48$, the last term of (11) is nonnegative, and the horizontal gain alone gives

$$
g(\delta v)\ge a_0(1.5-h-0.48)+0.002p\gamma>3.961\cdot10^{-8}.
$$

If $U_v\ge0.48$, by (10) the last term of (11) is at least $p((\gamma f-0.92)G_v+\gamma fD_v)$. Since $p(\gamma f-0.92)> b_0-a_0$ and $p\gamma f>b_0$, adding the contribution $a_0G_v+b_0 b_v^{\uparrow}$ of the upward edges themselves gives at least $b_0 U_v$ for these terms together. Hence

$$
g(\delta v)\ge a_0(1.5-h)+0.48(b_0-a_0)>3.961\cdot10^{-8}.
$$

If $v$ meets no bad horizontal bundle, $n=3$ is allowed, and we use $\ell_u\le f_u$. On the one hand $g(\delta v)\ge a_0(2-D_v)$. On the other hand, summing (7) and (9) at $v$ and using $f_v=1$,

$$
g(\delta v)\ge p(Z_vU_v-Q_v-\alpha I_v)
\ge p\big(D_v-\alpha(2+d_0)\big).
$$

Multiplying these two lower bounds by $p$ and $a_0$ respectively, adding, and dividing by $p+a_0$,

$$
g(\delta v)\ge
\frac{a_0(2-\alpha(2+d_0))}{1+a_0/p}>3.961\cdot10^{-8}.
$$

The remaining non-root cuts $S$ in $\mathcal A$ are children of a polygon $P$ or component intervals. The edges $E(S,P\setminus S)$ are all bottom edges, with capacity at least $1-d/2$, since twice their capacity equals $x(\delta S)+x(\delta(P\setminus S))-x(\delta P)$. So $g(\delta S)\ge b_0(1-d/2)$. Each of these lower bounds exceeds $k(2+H)$, which proves (3).

## 6. Upper bound when pricing with the same tree

If the parent of an odd cut $S$ is a degree node, Section 3 already gives $w(\delta S)\le0$. Consider the component cuts under a polygon $P$ and the children of $P$ that belong to $\mathcal A$, together called relevant cuts. Write

$$
D_S=E(S,P\setminus S),\qquad O_S=E(S,V\setminus P),\qquad
L_i=E(a_{i-1},a_i)\quad(2\le i\le m-1).
$$

For a triangle take $m=3$. Each $L_i$ has capacity at least $1-d$, and the edge sets used by different polygons are pairwise disjoint, because the least common ancestor is unique. By the reduction formula for bottom edges,

$$
w(\delta S)\le x(O_S)+(2+t)\mathbf1_{M_P}. \tag{12}
$$

**Inner and outer trees.** Let $\mathcal T_P$ be the event that $T[P]$ is connected, and $\mathcal T_X$ likewise for other sets $X$. For every nonempty $X\subseteq R$, the forest identity gives

$$
\Pr(\mathcal T_X^c)\le |X|-1-x(E(X))=\epsilon_X/2,
$$

where $E(X)$ is the set of edges with both ends in $X$. Conditioned on $\mathcal T_P$, $T[P]$ is independent of the tree obtained by contracting $P$. Indeed, every combination of an inner tree and an outer tree is again a spanning tree on which $\mathcal T_P$ holds. Replacing this conditional joint distribution by the product of its two conditional marginals leaves all marginals unchanged and, unless they were already independent, strictly increases entropy. The argument also applies when $x$ is on the boundary of the polytope. The constructions of K1 Definition 5.8, S Lemma 4.31 (p. 41) and S Lemma 4.42 (p. 59) require $M_P\subseteq\mathcal T_P$, afterwards look only at the boundary of the outer tree and at independent coins, and require $(C_P)_T=0$. Therefore every event $H'$ that depends only on $T[P]$ satisfies

$$
\Pr(M_P\cap H')=sp\Pr(H'\mid\mathcal T_P)
\le \frac{sp}{1-d/2}\Pr(H')\le2\cdot10^{-5}\Pr(H') \tag{13}
$$

using (6).

**Boundary intervals.** If $S$ contains the first child but not the last one, then $O_S$ contains $A_P$ and its other edges lie in $C_P$. If $P$ fails the left condition, then, since $x(D_S)\ge1-d/2$, the inequality of Section 3 gives $w(\delta S)\le0$. If $P$ satisfies it, $(O_S)_T$ is odd, so an odd cut $S$ must have $(D_S)_T\ne1$. The case of the last child is symmetric.

Assign each such interval to its unique interior endpoint $i$; then $L_i\subseteq D_S$. For a given $i$ there is at most one prefix and one suffix, they are complements of each other in $P$, and they have the same $D_S$. So a single event $H_i=\{(D_S)_T\ne1\}$ suffices. For every $i$ that has an assigned interval,

$$
\Pr(H_i)\le5t. \tag{14}
$$

To prove (14), let $S'=P\setminus S$. If $S,S',P$ all induce trees, then $D_S$ contains exactly one tree edge, so

$$
\Pr(H_i)\le(\epsilon_S+\epsilon_{S'}+\epsilon_P)/2.
$$

For a polygon that is not a triangle we show $\epsilon_P,\epsilon_{S'}\le2t$. By the one-sidedness after K2 Lemma A.1 and the interval structure of K1 Lemmas 4.13–4.16, the component cuts split into a left family, crossed only on the right, and a right family, crossed only on the left. Each family has a unique maximal interval; the two cross, and their union is $P$. Submodularity of the cut function and the lower bound on the cut of their intersection give $\epsilon_P\le2t$.

Let $S$ be a prefix and $J$ the maximal interval of the right family, which is a suffix. If $S$ is a component cut, it is crossed by some interval of the right family and therefore also crosses $J$. Then $S'=J\setminus S$, and since for two crossing cuts the capacities of the cuts of the two differences sum to at most the sum of the two capacities, $\epsilon_{S'}\le2t$. If $S=a_1$ and $J$ starts at $a_2$, then $S'=J$. Otherwise some component cut $I$ starts at $a_2$, because some cut separates $a_1$ from $a_2$ and a single atom cannot be a cut of a crossing component. $I$ is not contained in $J$, so it belongs to the left family; it is crossed by some interval of the right family contained in $J$, and it does not contain the last atom, so it crosses $J$. Then $S'=I\cup J$, and again $\epsilon_{S'}\le2t$. The case of a suffix is symmetric.

In a triangle $\epsilon_P\le7t$ and $\epsilon_{S'}\le2t$. This is because the direct parent of a non-root atom newly added to the hierarchy is a polygon with at least three children (the proof of K1 Fact 4.34, K2 Fact B.4), so the children of a triangle are either original near-min cuts or unions of non-root atoms of the non-triangle polygons above. Since $\epsilon_S<t$, (14) holds for triangles and non-triangles alike.

Since $x(O_S)\le 1+t+d/2$, by (12) every boundary odd cut assigned to $i$ satisfies

$$
w(\delta S)\le Z_i:=(1+t+d/2)\mathbf1_{H_i}
 +(2+t)\mathbf1_{H_i\cap M_P}.
$$

If nothing is assigned to $i$, put $Z_i=0$. Since $H_i$ is an inner-tree event, (13) and (14) give

$$
\mathbb E Z_i\le 5t\big(1+t+d/2+(2+t)\,2\cdot10^{-5}\big).
\tag{15}
$$

**Interior intervals.** A remaining interval $S$ contains neither the first nor the last child, so $O_S\subseteq C_P$. Let $H_S$ be the event that $(\delta S)_T$ is odd. By K2 Lemmas A.9 and A.10, $\Pr(H_S)\le21t$. On $M_P$ this event coincides with $H'_S=\{(D_S)_T\text{ odd}\}$, and $\Pr(H'_S)\le21t+d$ because $\Pr((C_P)_T>0)\le d$. By (12) and (13), every such odd cut satisfies

$$
\begin{aligned}
w(\delta S)&\le Z_S:=d\mathbf1_{H_S}+(2+t)\mathbf1_{H'_S\cap M_P},\\
\mathbb E Z_S&\le21dt+(2+t)\,2\cdot10^{-5}(21t+d).
\end{aligned} \tag{16}
$$

By K2 Lemma A.8, assign each interior interval to an endpoint $i$ with $L_i\subseteq\delta S$, keeping one if two are available. Each $i$ receives at most four interior intervals. Boundary intervals are already accounted for by the separate $Z_i$.

**Combining over edge costs.** Let $C_i=\sum_{e\in L_i}x_ec_e$. For each tree, the weights of the intervals assigned to $i$ sum to at most $C_i/x(L_i)$, because every edge of $L_i$ is crossed by all of these cuts. Their weighted cost is therefore at most

$$
\frac{C_i}{1-d}\left(Z_i+\sum_{S\text{ interior interval assigned to }i} Z_S\right).
$$

This holds however the cut weights and the events are correlated. By (15) and (16), the expectation of the bracket, divided by $1-d$, is at most

$$
t\,\frac{5(1+t+d/2+(2+t)\,2\cdot10^{-5})
 +4(21d+(2+t)\,2\cdot10^{-5}\cdot28)}{1-d}
<5.1t .
$$

The $L_i$ are pairwise disjoint sets of bottom edges, so $\sum_i C_i\le\langle c,x_B\rangle$. Summing gives (4).

## 7. Integration and the tour

For $0<t\le H$ we have $k/(1+k)>1.9799999\cdot10^{-8}$ and $5(2+t)/(1-t)<10.000001$, so the resulting linear lower bound in (5) is positive on the whole interval. By (1) and $F(t)\ge0$,

$$
\frac L2-\mathbb E J(T)
\ge L\,\frac{1.9799999\cdot10^{-8}H-10.000001H^2/2}{(2+H)^2}
=\frac{392029921791}{80000000157600000077618000000}L
\ge 4.90\cdot10^{-18}L .
$$

The tree has expected cost $L$. The tree together with its minimum $O$-join is a connected spanning Eulerian multigraph, so some realization costs at most the bound of the theorem. Following an Eulerian circuit, merging the two copies and shortcutting repeated visits by the triangle inequality gives a tour on the original $n$ points at no greater cost. This completes the proof.
