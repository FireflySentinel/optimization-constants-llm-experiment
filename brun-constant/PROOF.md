# A lower bound for Brun's constant (Tao 81a)

14 December 2026

**Theorem.** Let

$$
B(Y)=\sum_{\substack{p\le Y\\p,\ p+2\in\mathbb P}}
\left(\frac1p+\frac1{p+2}\right),\qquad B=\lim_{Y\to\infty}B(Y).
$$

Here $\mathbb P$ is the set of primes, and $(3,5),(5,7)$ are each counted once. Then

$$
\boxed{B\ \ge B(10^{19})>1.84180169665638.}
$$

The lower bound recorded in [Tao's table, 81a](https://teorth.github.io/optimizationproblems/constants/81a.html) is $1.840503$. Below we keep the cutoff $10^{19}$ and use the known totals of the primes of all pairs to constrain the relative positions of the blocks. Only in the last step does the proof use that the terms beyond the cutoff are nonnegative.

## 1　Finite input

Write $x=p+1$ for the centre of each pair. We use [Chaffin](https://benchaffin.com/prime-races/prime-races.html)'s corrected block counts; the [table file](https://zenodo.org/records/24686577) is `verification/certificates/chaffin-twin-blocks.txt.xz` in the attachment `Brun_Constant_v1_Lean.zip`. The last three entries $a,h,n$ of each line say that $n$ pairs have their larger prime in $[a,b)$, where $b=a+h$. Both ends are even, so $a\le x\le b$. The segment boundaries and cutoffs used below are all among $10^k,2\cdot10^{16},4\cdot10^{18}$ with $16\le k\le19$. At each of them, one of the two adjacent odd numbers is a multiple of 3 greater than 3, so no twin pair straddles these boundaries.

Let $M(Y)$ be the sum of both primes over all pairs up to $Y$, so that each pair counts $2x$. [A007508](https://oeis.org/A007508/b007508.txt) and [A118552](https://oeis.org/A118552/b118552.txt) give the following table.

| $Y$ | cumulative number of twin prime pairs | $M(Y)$ |
|---:|---:|---:|
| $10^{16}$ | 10304195697298 | 100030975748840936049471331988 |
| $10^{17}$ | 90948839353159 | 8845932851606583870445087810664 |
| $10^{18}$ | 808675888577436 | 787856580445094973890123224025552 |
| $10^{19}$ | 7237518093734545 | 70616429955273062262709840557248156 |

The main bound uses $B(10^{17})\approx1.8347006694414$ from [Sorenson and Webster, last row of the table in Section 4.1 and note (2)](https://arxiv.org/pdf/1807.08777#page=14) (reported to 14 significant digits). Even after giving up one unit $10^{-13}$ in the last place, we may take the lower bound $1.834700669441$. Two computations that do not use this value are also given.

## 2　Restriction on positions within a block

Let $\mathcal L$ be the set of the 14 primes from 5 to 53, and let

$$
P=\prod_{\ell\in\mathcal L}(\ell-2),\qquad
Q=6\prod_{\ell\in\mathcal L}\ell,\qquad E=3^{14},\qquad
W(n)=Q\max(n-E,0)^2.
$$

In all blocks used, $x-1,x+1$ are primes greater than 53, so $x$ is even and $x\not\equiv\pm1\pmod 3$; hence $6\mid x$. Likewise $x\not\equiv \pm1\pmod\ell$ for every $\ell\in\mathcal L$. Any closed interval of length $t$ contains at most $(P/Q)t+E$ such centres. Indeed, expand

$$
\mathbf{1}_{6\mid x}\prod_{\ell\in\mathcal L}
(1-\mathbf{1}_{x\equiv1\bmod\ell}-\mathbf{1}_{x\equiv-1\bmod\ell}).
$$

By the Chinese remainder theorem, each term is a single residue class with a sign. The number of elements of a class modulo $d$ in the interval differs from $t/d$ by at most 1. Combining the main terms gives $(P/Q)t$, with an error of at most $3^{14}$.

Fix an end $e\in\{a,b\}$ of the block, and let $d_i$ be the distances of the centres in the block to that end. The centres at distance at most $t$ lie in a one-sided interval of length $t$, so

$$
\sum_i d_i=\int_0^\infty\#\{i:d_i>t\}\,dt
\ \ge\int_0^\infty\max(n-E-Pt/Q,0)\,dt
=\frac{W(n)}{2P}. \tag{1}
$$

## 3　One common slope for a whole segment

For each pair $(A,C)$ in the table of Section 4, $C$ is a block boundary in $[A,10A)$. To bound $B(10A)-B(C)$, let $S=M(10A)-M(A)$. Add $2x/T^2$ to every pair of the whole segment, and subtract $S/T^2$ once at the end. This uses the pair count of each block and the first moment of the whole segment at the same time, and does not require $M(C)$ even when $C>A$.

Take $T=C+9A/2$, so that $[C,T]$ has the same length as the rest of the segment; the argument holds for every positive $T$. For a block with $a\ge C$, let $r=\max(a,\min(b,T))$. Each pair contributes $2x/(x^2-1)>2/x$, and

$$
\frac2x+\frac{2x}{T^2}
=\frac2r+\frac{2r}{T^2}
+2(T^{-2}-r^{-2})(x-r)+\frac{2(x-r)^2}{xr^2}.
$$

If $r=T$, the linear term vanishes. Otherwise $r$ is an end of the block, and the linear term equals $2|T^{-2}-r^{-2}|\,|x-r|$. By (1), a lower bound for the weighted block is

$$
H(a,b,n)=\frac{2nPr(T^2+r^2)+W(n)|T^2-r^2|}{Pr^2T^2}
\qquad(a\ge C). \tag{2}
$$

For a block with $a<C$ we count only $2x/T^2$, and (1) at the left end gives

$$
H(a,b,n)=\frac{2nPa+W(n)}{PT^2}\qquad(a<C). \tag{3}
$$

Hence, for each nonempty summation segment used,

$$
B(10A)-B(C)>\sum_{[a,b)\subset[A,10A)} H(a,b,n)-\frac{S}{T^2}. \tag{4}
$$

In particular, the blocks before the cutoff enter only through the first-moment constraint, so their reciprocals are not counted twice.

## 4　Integer sums and conclusion

Take $K=10^{25}$ and put $J(A,C)=\sum\lfloor KH(a,b,n)\rfloor+\lfloor-KS/T^2\rfloor$, with the sum over the same range as in (4). The negative term is also rounded down, so $J/K$ is a strict lower bound. The block counts in the table below cover the whole of $[A,10A)$.

| $A$ | $C$ | blocks | $J(A,C)$ |
|---:|---:|---:|---:|
| $10^{17}$ | $10^{17}$ | 360003 | 37477579649326260252877 |
| $10^{18}$ | $10^{18}$ | 3600004 | 33532692504549248560979 |
| $10^{16}$ | $2\cdot10^{16}$ | 36003 | 28925415272947450905283 |
| $10^{18}$ | $4\cdot10^{18}$ | 3600004 | 12912121537932179078733 |

The first two rows give

$$
\begin{aligned}
B(10^{19}) &>1.834700669441+\frac{71010272153875508813856}{10^{25}}\\
&=1.8418016966563875508813856.
\end{aligned}
$$

All terms are nonnegative, so $B\ge B(10^{19})$, which proves the theorem.

Alternatively, one can round the last row $1.83180806343237901198$ of [Nicely's table](https://web.archive.org/web/20191115020737/https://faculty.lynchburg.edu/~nicely/twins/t2_0001.htm) down to $1.831808063432$ and add the third row and the first two rows; or take $1.840503$ from [Platt and Trudgian, Section 4.1, Lemma 6](https://research-information.bris.ac.uk/ws/files/161379859/Platt_Trudgian_Brun12.pdf) and add only the fourth row. Neither computation uses the reciprocal sum of Sorenson and Webster.

In the table below, each row fixes the prefix and the blocks and lists lower bounds for $B$, all rounded down to 14 decimal places. The first numerical column uses $2n/b$ for each block; the second uses $2n/b+W(n)/(Pb^2)$, that is, the tangent at $b$ together with (1). These two columns count only blocks with $a\ge C$, and each block is likewise scaled by $K$ and rounded down. The last column uses (4).

| prefix | right end | right end with spacing | with the segment total |
|---|---:|---:|---:|
| Sorenson and Webster | 1.84180169246278 | 1.84180169314287 | **1.84180169665638** |
| Nicely | 1.84180160162937 | 1.84180160565919 | 1.84180163217468 |
| Platt and Trudgian | 1.84179421208934 | 1.84179421209693 | 1.84179421215379 |

The program `verify.py` in this directory carries out the integer sums above with the Python standard library. Running `python3 -I -B verify.py Brun_Constant_v1_Lean.zip` checks every integer in the tables. The program reads the block table and checks that the blocks are contiguous, the cutoffs, the cumulative pair counts, and that each segment total $S$ lies in the range allowed by its blocks. The published enumerations and prefix values are numerical inputs; the program does not enumerate primes again.
