# An upper bound 28/23 for the Conway thrackle constant (Tao 78a)

14 December 2026

**Theorem.** Let a finite simple graph $G$ with $n\ge1$ vertices and $m$ edges be drawn in the plane as a thrackle: every edge is a simple arc, and every two edges meet exactly once, adjacent edges at their common endpoint and independent edges at a proper crossing of their interiors. Then

$$
23m\le 28n,\qquad 23m\le 28n-30\quad(n\ge6).
$$

If $G$ is bipartite and $n\ge12$, then $23m\le 28n-60$. Hence the constant $C_{78}=\sup_G m/n$ of [Tao's table, 78a](https://teorth.github.io/optimizationproblems/constants/78a.html) satisfies

$$
C_{78}\le \frac{28}{23}=\frac{50}{41}-\frac{2}{943}.
$$

The comparison is with the general upper bound of [Daley, Theorem 1](https://github.com/brian-egra/conway-thrackle-50-41/blob/07fa52c1f785e1fd7c8ef0927478accece24592b/paper/paper.tex#L88-L95). The proof cuts the drawing along even cycles and divides the short cycles into segments at the endpoints of the paths that return to them. Every additional segment needs a contribution from the degree of a branch vertex. This lets us count the length that the short cycles occupy on the neighbouring closed walks together with the degree sum of the whole graph.

## 1. Known finite forbidden graphs

We use the following two existing computer-assisted results.

1. [Filković, Theorem 1.1](https://arxiv.org/pdf/2612.01414#page=2) states that a thrackle on at most 16 vertices has at most as many edges as vertices. Hence a connected subgraph with at most 17 edges contains at most one cycle; otherwise its number of vertices would be at most its number of edges minus one.
2. Write $\Theta(a,b,c)$ for the union of three internally vertex-disjoint paths of lengths $a,b,c$ between the same pair of endpoints. Write $D(s,t,\ell)$ for the union of two disjoint cycles of lengths $s,t$ and a path of length $\ell$ joining them whose interior avoids both cycles; $\ell=0$ means that the two cycles share exactly one vertex. The graphs used from [the table of forbidden graphs in §2 of Daley, with its proofs](https://github.com/brian-egra/conway-thrackle-50-41/blob/07fa52c1f785e1fd7c8ef0927478accece24592b/paper/paper.tex#L108-L169) are listed below; the triples are the parameters of the corresponding column.

| edges | $\Theta$ | $D$ |
|---|---|---|
| 18 | $(2,4,12),(2,6,10),(2,8,8),(4,4,10),(4,6,8)$ | $(6,6,6),(6,8,4),(6,10,2),(6,12,0),(8,8,2),(8,10,0)$ |
| 19 | $(1,7,11),(1,9,9),(3,7,9)$ | $(6,10,3),(8,10,1)$ |

None of these graphs can be drawn as a thrackle; see the [proof manifest](https://github.com/brian-egra/conway-thrackle-50-41/blob/07fa52c1f785e1fd7c8ef0927478accece24592b/verifier/manifest.json) and the [certificates](https://github.com/brian-egra/conway-thrackle-50-41/tree/07fa52c1f785e1fd7c8ef0927478accece24592b/verifier/proofs) of the same version. Two 10-cycles sharing a vertex are allowed below.

A 4-cycle is impossible as well. Going around a 4-cycle, the two crossings occur in the order $x,y,x,y$. At $x$, separate the two pieces between the two passes through $x$ and close each of them up into a closed curve; this can be done without crossings inside a small neighbourhood. The two closed curves then cross transversally only once, at $y$, contradicting the parity of the number of crossings of two closed curves in the plane.

## 2. Sectors of the drawing and closed walks

First assume that $G$ is connected and $m>n$. Delete leaves repeatedly; $m-n$ does not change, and the remaining graph is connected, has minimum degree at least two and is not a single cycle. Until §6, $m,n$ denote the numbers of edges and vertices of the remaining graph. A multiple interior crossing point can be split inside a small disc, keeping every pair of edges through it crossing exactly once.

At every vertex, take the sectors between consecutive half-edges in the cyclic order; each sector is a vertex of an auxiliary graph. At a vertex of degree two the two sectors are different vertices. Orient an edge $uv$ temporarily from $u$ to $v$, and read left and right with respect to this direction of travel. Join the sector on the left at the start to the sector on the right at the end, and the sector on the right at the start to the sector on the left at the end. Reversing the orientation does not change these two links. Every sector lies on two links, so the auxiliary graph is a disjoint union of cycles. Let $f$ be the number of these cycles; projecting them to the original graph gives $f$ closed walks. They have no immediate reversals, and their total length is $2m$. When a walk passes through a vertex it turns within one sector, and the side of the sector relative to the direction of travel does not change; along an edge the side switches. Hence every closed walk has even length.

We prove

$$
 f\ge m-n+1,\qquad f\ge m-n+2\quad(G\text{ bipartite}).
 \tag{1}
$$

Take any edge set $Z$ with an even number of edges in which every vertex has even degree. Subdivide the drawing at the crossings of edges of $Z$; the resulting plane graph has all degrees even, so its complementary regions can be coloured black and white alternately, for example by decomposing it into simple closed curves and adding modulo two the colourings by inside and outside of these curves. Every sector at a vertex of the original graph thereby receives a colour.

The number of crossings of the interior of an edge $e=uv$ with other edges of $Z$ is

$$
 |Z|-\deg_Z(u)-\deg_Z(v)+\mathbf 1_{\{e\in Z\}}.
$$

Walking closely along one side of $e$, the colour therefore flips an odd number of times in total exactly when $e\in Z$. Switching to the other side at the end changes the colour again exactly when $e\in Z$. So the two ends of every link above have the same colour, and every closed walk has a single colour. Whether the edge of a half-edge belongs to $Z$ can be recovered by checking whether the two sectors on either side of the half-edge have different colours. Hence there are at most $2^{f-1}$ such sets $Z$, a global swap of the colours being counted as the same colouring. The binary cycle space of a connected graph has dimension $m-n+1$; requiring an even number of edges adds at most one linear condition, and in a bipartite graph this condition holds automatically. This proves (1).

Among these closed walks, those of length at most 16 are simple cycles. The subgraph such a walk spans is connected and has minimum degree at least two, so by §1 it contains at most one cycle, and hence it is a single cycle. Each edge is used exactly twice in total. If one walk went around the cycle twice, every pair of consecutive half-edges on the cycle would have to be joined in two different sectors, forcing all vertices of the cycle to have degree two, which contradicts that the graph is connected and not a cycle. In the same way two such closed walks cannot give the same cycle. Together with the exclusion of 4-cycles, a closed walk of length less than 12 can only be a 6-, 8- or 10-cycle; we call these short cycles.

## 3. Paths returning to a short cycle

Let $C$ be a simple cycle of length $s\in\{6,8,10\}$ and $L$ another simple even cycle of length $d\le16$. If they share $a>0$ edges, their intersection must be connected. Otherwise, cut the part of $L$ outside $C$ at each visit to $C$; there are at least two nonempty returning paths, and the shortest of them has length at most $\lfloor(d-a)/2\rfloor$. Together with $C$ it gives two cycles on at most $10+7=17$ edges, a contradiction.

So the intersection is a path, and the union of the two cycles is $\Theta(a,s-a,d-a)$, with $s+d-a$ edges. This number cannot be less than 18. If it equals 18, the three legs have the same parity and an even sum, so all of them are even. The two shortest legs have sum at most 10, and after sorting the only possibilities are the five 18-edge graphs $\Theta$ of the table in §1 or graphs containing a 4-cycle. If $d\le12$ and $s+d-a=19$, then $(s,d,a)$ can only be $(8,12,1),(10,10,1),(10,12,3)$, which give exactly the three 19-edge graphs $\Theta$ of the table.

Hence $s+d-a\ge19$ whenever the two cycles share an edge, and $s+d-a\ge20$ when $d\le12$. In particular, short cycles are pairwise edge-disjoint. The number of edges a short cycle shares with a simple even cycle of the following lengths is at most:

| $s$ | $d=12$ | $d=14$ | $d=16$ |
|---|---:|---:|---:|
| 6 | 0 | 1 | 3 |
| 8 | 0 | 3 | 5 |
| 10 | 2 | 5 | 7 |

This table holds for every such simple even cycle, in particular also for cycles assembled separately.

If two different short cycles have at least two common vertices, then along one of them there is a returning path of length at most 5, and joining it with the other cycle gives a contradiction. If they have one common vertex or are disjoint, a shortest connecting path gives $D(s,t,\ell)$. By §1 their distance is at least $7,5,4,3,2,0$ for the pairs of lengths $(6,6),(6,8),(6,10),(8,8),(8,10),(10,10)$ respectively.

## 4. Branch vertices and segment lengths

Call a vertex of degree at least three a branch vertex. Cut every short cycle $C$ at its branch vertices into $b_C$ segments. The graph is connected and not a cycle, so $C$ contains at least one branch vertex; if there is exactly one, the whole cycle counts as one segment. Let $b=\sum_C b_C$. Short cycles are edge-disjoint, so at most $\lfloor k/2\rfloor\le k-2$ of them pass through a vertex of degree $k\ge3$, and therefore

$$
 b\le\sum_v(\deg(v)-2)=2(m-n).
 \tag{2}
$$

Every edge occurs twice in total in the closed walks formed by the sectors. The interior vertices of a segment have degree two, so the other occurrences of all edges of the segment must follow one another consecutively in a single closed walk. Since short cycles are edge-disjoint, and by the uniqueness in §2, this walk has length $d\ge12$. At both ends of the segment this pass must turn away from the cycle, because at a branch vertex the two half-edges of the short cycle have only one sector in common, and that sector is already used by the short cycle.

For every closed walk $W$ of length $d\ge12$, mark the segments that land on it in this way. To a segment of length $e$ coming from a cycle of length $s$ assign two numbers: $q$ includes the gaps needed at both ends, and $c$ is used to offset the deficit of the short cycle below 12 against the excess of the long walk over 12.

| $s$ | $q$ | $c$ | $c$ for $e=1,\ldots,s$ |
|---|---|---|---|
| 6 | $e+7$ | $5e-2$ | $3,8,13,18,23,28$ |
| 8 | $e+3$ | $3e-2-2\lfloor e/3\rfloor$ | $1,4,5,8,11,12,15,18$ |
| 10 | $e$ | $\max(0,e-2)$ | $0,0,1,2,3,4,5,6,7,8$ |

First,

$$
 \sum_{\text{segments on }W}q\le d.
 \tag{3}
$$

Let $z_6=7$, $z_8=3$, $z_{10}=0$. If two consecutive segments come from different short cycles, the gap between them is at least $(z_s+z_t)/2$, by the distance bounds of §3. If they come from the same short cycle, at least $18-s$ edges are traversed between leaving it and first returning to it. Otherwise this stretch and the short cycle use at most 17 edges together, so their support is the short cycle with some trees attached, and a walk without immediate reversals in its interior cannot enter a tree and come back. So the gap between segments of the same cycle is also at least $z_s$. Summing cyclically along $W$ gives (3), even if $W$ passes through some vertices more than once. If there is only one segment, the table of §3 and $e\le s$ give (3) directly.

Second, for every original short cycle,

$$
 \sum_{\text{segments of }C}c\ge 5(12-s)-2b_C.
 \tag{4}
$$

For 6-cycles this is an equality. For 8-cycles use $\sum\lfloor e/3\rfloor\le\lfloor8/3\rfloor=2$, and for 10-cycles use $c\ge e-2$.

## 5. The bound for each long closed walk

We prove

$$
 \sum_{\text{segments on }W}c\le5(d-12).
 \tag{5}
$$

Below, $(s,e)$ denotes a segment. Every comparison of $c$ and $q$ below can be read off from the table of §4.

**$d=12$.** Only segments of 10-cycles of length at most two occur, so $c=0$.

**$d=14$.** By the bound on shared edges, every segment has $c\le5$. If at most two segments have positive $c$, the sum is at most 10. Otherwise, consider only the segments with $c>0$: each has $q-c\ge1$, with equality only for $(8,2)$ and $(8,3)$, both of which have $q\ge5$. By (3), three segments cannot all attain equality, so the sum of $q-c$ over these segments is at least 4, and the sum of $c$ is at most $14-4=10$.

**$d=16$.** Except for $(6,3)$ and $(8,5)$, every segment has $c\le5q/4$. If $(6,3)$ occurs, it takes $q=10$ and contributes 13; the other segments have total $q$ at most 6 and each has $c\le q$, so the total is at most 19.

There cannot be two segments $(8,5)$. Otherwise they belong to two different 8-cycles. These two cycles are at distance at least three, so on the simple 16-cycle $W$ the two connecting paths between the two segments each have length three, with interiors avoiding both cycles and disjoint from each other. Joining the remaining three-edge arcs of the two 8-cycles with these two paths gives a simple 12-cycle that shares three edges with each 8-cycle, which violates the bound on shared edges in §3.

If there is one segment $(8,5)$, it takes $q=8$ and contributes 11. The other segments have total $q$ at most 8; among them only $(8,4)$ can have $c>q$, in which case $q=7$ and $c=8$, and it occurs at most once. Hence the total is at most $11+8+1=20$.

**$d=18$.** First we exclude $(6,6)$. If a whole 6-cycle is one segment, the remaining twelve steps leave a branch vertex and return to it. By the lower bound on first returns in §4, their interior does not meet the 6-cycle again. If an edge is repeated, these twelve steps and the 6-cycle use at most 17 distinct edges, which again contradicts the argument about trees in §4. Otherwise the twelve steps form a closed trail whose support contains at most one cycle, so they form a simple 12-cycle, which gives the forbidden $D(6,12,0)$.

Of the remaining segments, all except $(6,5)$ have $c\le5q/3$. If $(6,5)$ occurs, it takes $q=12$ and contributes 23; the other segments have total $q$ at most 6 and each has $c\le q$. The total is at most $29\le30$.

**$d=20$.** All segments except $(6,6)$ have $c\le2q$. If $(6,6)$ occurs, it takes $q=13$ and contributes 28; the other segments have total $q$ at most 7, each has $c\le q$ except that one $(8,4)$, with $c=q+1$, may occur. The total is at most $28+7+1=36\le40$.

**$d\ge22$.** Every segment has $c\le(28/13)q$, and $(28/13)d\le5(d-12)$. Together with (3) this gives (5).

## 6. Summation

Each segment appears once in (4) and once in (5). The lengths of the closed walks add up to $2m$, so (2), (4) and (5) give

$$
 60f-10m=\sum_W5(12-|W|)\le2b\le4(m-n),
$$

where the sum is over all closed walks. Substituting (1) gives $46m\le56n-60$, and $46m\le56n-120$ for bipartite graphs. Restoring a leaf together with its edge increases $28n-23m$ by 5, so the original connected graph with $m>n$ satisfies $23m\le28n-30$, and $23m\le28n-60$ if it is bipartite.

For a general graph with $m>n$, at least one component has more edges than vertices; the bound just proved applies to it, every other component satisfies $23m_i\le28n_i$, and adding gives the claim. If $m\le n$, then $28n-23m\ge5n$, which is at least 30 for $n\ge6$ and at least 60 for $n\ge12$. Every $n\ge1$ satisfies $23m\le28n$. $\square$
