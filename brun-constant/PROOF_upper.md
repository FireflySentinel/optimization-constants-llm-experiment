# An upper bound for Brun's constant (Tao 81a)

14 December 2026

**Theorem.** Summing over all twin prime pairs once each, with both pairs $(3,5),(5,7)$ counted,

$$
\boxed{\displaystyle B=\sum_{\substack{p,\ p+2\ \text{both prime}}}
\left(\frac1p+\frac1{p+2}\right)<2.076423.}
$$

The zero theorem is used here on the same basis as in [Tao's table, 81a](https://teorth.github.io/optimizationproblems/constants/81a.html). [OpenAI, Theorem 1.1 and Corollary 1.2](https://github.com/openai/math/blob/0a7d702/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf) give what is needed: the zeros of $\zeta$ and of all primitive Dirichlet $L$-functions in the open critical strip lie on the critical line. The latter is the case of finite-order Hecke characters over $\mathbb Q$.

For a prime $n$ we consider both neighbours $n\pm2$ at once. At each prime modulus the constant term is separated from the non-principal characters, and the weight varies continuously with $v=\log n$. For each primitive character, the coefficients of the whole tail sum are first combined into one function, and a weighted Cauchy inequality is then applied to the values of its transform at the zeros. The prime terms in the first factor are nonpositive as a whole, and the second factor is estimated through an autocorrelation. All logarithms are natural, and decimal constants are treated as exact rationals. $\mathbf1$ denotes an indicator function; the base of the exponential and the summation variable $e$ are distinguished by context.

## 1　Notation and normalization of the weight

Let $W=105$, let $\mathcal D$ be the set of squarefree positive integers coprime to $210$, let $\kappa(d)=\prod_{p\mid d}(p-2)$ ($d$ odd), and let

$$
\delta=\prod_{p\mid W}\frac{p-2}{p-1}=\frac5{16},\qquad
D=\frac{\varphi(210)}{210}=\frac8{35},\qquad
C=2\prod_{p>2}\frac{p(p-2)}{(p-1)^2},\qquad b=\frac\delta C.
$$

We use $1.320323<C<1.320324$ from [Platt and Trudgian, equation (9) and the bound right after it, Section 4.1, Lemmas 5 and 6](https://research-information.bris.ac.uk/ws/files/161379859/Platt_Trudgian_Brun12.pdf), and the finite prefix used later.

Let

$$
G(z)=\sum_{d\in\mathcal D}\frac{e^{-d/z}}{\kappa(d)},\qquad
A=\sum_{p\mid210}\frac{\log p}{p-1}.
$$

We first prove

$$
\left|G(z)/b-\log z-A\right|\le .91 z^{-2/5}\qquad(z\ge6440). \tag{1}
$$

Let $E(x)=\sum_{(n,210)=1} e^{-nx}/n-D(A-\log x)$. We use

$$
|E(x)|\le\min(8x^2,.15x^{2/5})\qquad(x>0). \tag{2}
$$

For the sum over odd numbers the corresponding error is $E_2(x)=\tfrac12\log((x/2)\coth(x/2))$. Since $1\le s\coth s\le\sqrt{1+s^2}$, we have $0\le E_2(x)\le\min(x^2/16,x/8)$, using $\log(1+s^2)\le s$. Inclusion–exclusion gives $E(x)=\sum_{j\mid105}\mu(j)E_2(jx)/j$. The values of $j$ with positive and with negative sign sum to 72 and 120, which gives the quadratic bound. If $x\le .2$, the absolute values of the two groups are also at most $x^2/16+3x/8$ and $15x^2/16+x/8$ respectively, which gives (2).

If $x\ge .2$, let $r(x)=e^{-x}+D(\log x-A)$. Then

$$
0\le E(x)-r(x)\le e^{-11x}/(11(1-e^{-2x})).
$$

Since $r'(x)=(D-xe^{-x})/x$, the two stationary points lie in $(.31,.32)$ and $(2.31,2.32)$. Substituting the endpoints of the intervals, and bounding the exponential and the logarithm separately at the stationary points, gives $|r|<.024,.083,.135,.162$ on $[.2,.5],[.5,1],[1,1.5],[1.5,5]$ respectively. The right-hand side of the last display is less than $.031$ for $x\ge.2$ and less than $.001$ for $x\ge.5$, so these four ranges satisfy (2). For $x\ge5$, $r$ is increasing, $r(5)>-.076$, and $D(\log x-A)x^{-2/5}\le 5De^{-2A/5}/(2e)<.096$, which again gives (2).

Read $\mathbf1_{d\in\mathcal D}/\kappa(d)$ as zero outside $\mathcal D$. It is the Dirichlet convolution of $\mathbf1_{(n,210)=1}/n$ with $c(k)$, where

$$
\sum_k c(k) k^{-s}=\prod_{p>7}\left(1+\frac{2p^{-s}-p^{-2s}}{p(p-2)}\right).
$$

At $s=0$ the right-hand side equals $b/D$, and its derivative vanishes. To bound the absolute sum, let

$$
P_\sigma=\log\left[\left(\sum_{n=1}^6 n^{-\sigma}
 +\frac{6.5^{1-\sigma}}{\sigma-1}\right)\prod_{p\mid210}(1-p^{-\sigma})\right].
$$

By convexity, integrating over half a unit on each side of each integer, together with the Euler product, $\sum_{p>7}p^{-\sigma}\le P_\sigma$. For $\sigma=1.2,1.6,2.2,2.6$ we have $P_\sigma<.5802,.1128,.0171,.0056$ in turn. Since $p/(p-2)\le1+22/(9p)$,

$$
\log\sum |c(k)|k^{2/5}
 \le P_{1.2}+2P_{1.6}+\tfrac{22}9(P_{2.2}+2P_{2.6})<.876.
$$

Hence $G(z)-b(\log z+A)=\sum c(k)E(k/z)$. Using the quadratic bound for $k=1$ and the other bound of (2) for the remaining $k$ gives (1), since $[8/6440^{8/5}+.15(e^{.876}-1)]/b<.91$.

Take

$$
\begin{gathered}
Y=10^{19},\quad L=43.749<\log Y,\quad h=.35,\quad V=L-h=43.399,\quad
c=1.54,\quad u=v+c,\quad U=V+c,\quad t=1/4,\\
z=t e^{v/4},\quad z_0=t e^{V/4}>12880,\quad E_v=e^{-(v-V)/10},
\quad\epsilon=.0037,\quad F(v)=\frac{1+\epsilon E_v}{u^3},\quad F_0=16/b^2.
\end{gathered}
$$

$F$ is used only for $v\ge V$. Let $R(v)$ be $0$ for $v\le V$ and $1$ for $v\ge L$, and $3s^2-2s^3$ in between, where $s=(v-V)/h$. Write $\eta=4(A+\log t)$; then $2.331<\eta<2.332$. By (1), for $v\ge V$,

$$
 G(z)/b\ge(v+\eta)/4-.0207 E_v,\qquad
 G(z/2)/b\le(u-1.98+.11 E_v)/4. \tag{3}
$$

In this range $v(v+2.331)^2\ge(v+c)^3$ (the quadratic obtained by subtracting is positive and increasing at $V$). Moreover $(1-4\cdot .0208/(V+2.331))^{-2}<1+\epsilon$; for $E_v\in[0,1]$ use the chord of a convex function. Therefore

$$
 vF_0F(v)\big[G(z)-.0001 b E_v\big]^2\ge1. \tag{4}
$$

## 2　A cover built directly by conductor

For $\tau=\pm1$ and each odd prime $\ell$, let $k=\ell-2$ and

$$
T_\ell=-\sum_{\substack{\chi\bmod\ell\\\chi\ne\chi_0}}
 \overline{\chi(2\tau)}\chi(n).
$$

On units this is $1-(\ell-1)\mathbf1_{n\equiv 2\tau\bmod\ell}$, and it is $0$ when $\ell\mid n$. Let $\mathcal D_N=\{d\in\mathcal D:d\le N\}$ and define

$$
S_{\tau,N}(n)=\delta\prod_{\ell\mid W}(1+T_\ell/k)
\sum_{d,e\in\mathcal D_N}e^{-(d+e)/z}
\prod_{\ell\mid de}
\left(\begin{array}{cc}1&T_\ell/k\\ T_\ell/k&
[k-(k-1)T_\ell]/k^2\end{array}\right)_{\mathbf1_{\ell\mid d},\mathbf1_{\ell\mid e}}. \tag{5}
$$

The matrix indices start from 0, and $k$ varies with $\ell$. For $T_\ell=1,-k$ the matrix is the outer product of $(1,T_\ell/k)$ with itself; for $T_\ell=0$ it is this outer product plus $\operatorname{diag}(0,1/k)$. Take the tensor product of these matrices over all possible prime factors and restrict it to the principal submatrix indexed by $\mathcal D_N$. When the tensor product is expanded, every tensor product containing one of the added diagonal terms is positive semidefinite. Since the prefactor is nonnegative, (5) is at least

$$
\delta\prod_{\ell\mid W}(1+T_\ell/k)
\left(\sum_{d\in\mathcal D_N}e^{-d/z}\prod_{\ell\mid d}\frac{T_\ell}{\ell-2}\right)^2.
$$

Here every local ratio is $T_\ell/(\ell-2)$. This also covers the primes dividing $n$. Let $S_\tau(n)$ be the limit of (5) as $N\to\infty$; for fixed $n$ it converges absolutely by the exponential decay.

If $v=\log n\ge V$ and $n,n-2\tau$ are both prime, the outer factor equals 1. Let $N\to\infty$. The sum inside the square differs from $G(z)$ only in the terms with $d$ divisible by $n$ or $n-2\tau$. Each product has modulus at most 1, so the absolute error is at most $2\sum_{d\ge n-2}e^{-d/z}\le2(1+z)e^{-(n-2)/z}<.0001 b E_v$. The last inequality follows from $(n-2)/z>2e^{3v/4}$ for $v\ge V$. Hence at such $n$, (4) gives $vF_0F(v)S_\tau(n)\ge1$.

Let $\Lambda$ be the von Mangoldt function. Define

$$
\mathcal T_N=F_0\sum_{\log n\ge V}\frac{\Lambda(n)}n R(v)F(v)
                 \sum_{\tau=\pm1}S_{\tau,N}(n),\qquad v=\log n.
$$

For each fixed $N$, $S_{\tau,N}$ is bounded, so the sum converges absolutely. Use $\tau=-1$ for the smaller prime of each pair and $\tau=1$ for the larger one. Prime powers and all remaining terms are nonnegative, so Fatou's lemma gives

$$
 B\le B_{\rm rem}+\liminf_{N\to\infty}\mathcal T_N,\qquad
 B_{\rm rem}=\sum_{p,p+2\ \text{both prime}}\sum_{n\in\{p,p+2\}}\frac{1-R(\log n)}{n}. \tag{6}
$$

**Finite part.** The contribution up to $X=4\cdot10^{18}$ is at most $1.840518$. Beyond it we use [Chaffin's corrected counts](https://benchaffin.com/prime-races/prime-races.html); the [data attachment](https://zenodo.org/records/24686577) is the archive named in Section 7. A block $[\alpha,\beta)$ has even ends and its count $n_j$ is by the larger prime, so both numbers of each pair in it are at least $p_0=\alpha-1$. No pair straddles $X$ or $Y$, since $X-1,Y-1$ are multiples of 3 greater than 3. From $\log(p_0/Y)\ge1-Y/p_0$, taking $s_j=\max(0,(27p_0-20Y)/(7p_0))$ for each block with $X\le\alpha<Y$ gives $0\le s_j\le1$ and $R(\log p_0)\ge3s_j^2-2s_j^3$. With $K=10^{23}$,

$$
B_{\rm rem}\le 1.840518+K^{-1}\sum_j\left\lceil
 K\frac{2n_j}{p_0}(1-s_j)^2(1+2s_j)\right\rceil
=\frac{184158884967281558953693}{10^{23}}<1.841589. \tag{7}
$$

**Character coefficients.** Let $m=d+e$. In (5), for each fixed $d,e$ drop $e^{-m/z}$ and expand the remaining factors into characters. Every local non-principal character is primitive, and the conductor $q$ of the product is exactly the product of the chosen primes. For $\ell\mid de$, the absolute values of the local coefficients sum to 1; in particular, if $\ell\mid(d,e)$ the sum is $1/k+k(k-1)/k^2=1$. For $\ell\mid W$ the sum is 2 once the common $\delta$ is taken out. Changing $\tau$ multiplies each coefficient by $\chi(-1)$, so only even characters survive in the sum over both directions. Since $3\mid W$, the two choices modulo 3 have equal weight and opposite parity, so the even characters carry exactly half of the total weight.

Let $\nu_{de}(\chi)$ be the probability obtained by keeping the even characters and normalizing the absolute coefficients, and $\xi_{de}(\chi)$ the phase. Then the coefficient in the sum over both directions is $8\delta \nu_{de}(\chi)\xi_{de}(\chi)$, and the coefficient of conductor 1 is $2\delta\mathbf1_{d=e}/\kappa(d)$. Below, $\mathbb E_{de}$ is the average weighted by $\nu_{de}$. We use

$$
\mathbb E_{de}\log q\le\log(de)+\tfrac12\log105+
   \tfrac{\log3}{8}(1-1/3)(1-1/5)<\log(de)+2.401. \tag{8}
$$

Indeed, put $q_W=(q,W)$; then $q/q_W$ divides $de$. Without the parity restriction, each prime of $W$ occurs independently with half of the weight. Restricting to even characters amounts to multiplying the weight by $1+\chi(-1)$. When $\chi(-1)\log q_W$ is averaged, only the term belonging to $\log3$ can survive, and the average parity sign at the other two primes is $(1-1/k)/2$; this gives (8).

## 3　Explicit formula and main term

We use $\widehat f(y)=\int_{\mathbb R}f(v)e^{iyv}\,dv$. For a primitive even character $\chi$, let $d_\chi=\mathbf1_{q=1}$ and $\psi=\Gamma'/\Gamma$. The nontrivial zeros, with multiplicity, are written $1/2+i\gamma$. We state the formulas used and indicate their derivation, to fix the pole terms and the constants in the Fourier transform. For $\sigma=1/2+a>1$,

$$
2a\sum_{\gamma}\frac1{a^2+\gamma^2}
=\log(q/\pi)+\psi(\sigma/2)+2\Re(L'/L)(\sigma,\chi)
+2d_\chi(1/\sigma+1/(\sigma-1)). \tag{9}
$$

For the real test functions below,

$$
\begin{aligned}
\sum_\gamma\widehat f(\gamma)
={}&d_\chi\int f(v)(e^{v/2}+e^{-v/2})\,dv+f(0)\log(q/\pi)\\
&+\frac1{2\pi}\int \widehat f(y)\Re\psi(1/4+iy/2)\,dy\\
&-\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}
   \left(\chi(n)f(\log n)+\overline{\chi(n)}f(-\log n)\right).
\end{aligned} \tag{10}
$$

To explain (9)–(10), consider the entire function

$$
\Xi_\chi(s)=[s(s-1)]^{d_\chi}(q/\pi)^{s/2}\Gamma(s/2)L(s,\chi).
$$

Recall its standard construction. For $\theta_\chi(x)=\sum_{n\in\mathbb Z}\chi(n)e^{-\pi n^2x/q}$, Poisson summation of the Gaussian, grouped modulo $q$, gives $\theta_\chi(x)=\omega_\chi x^{-1/2}\theta_{\bar\chi}(1/x)$ with $|\omega_\chi|=1$. Here $\chi(0)=1$ when $q=1$ and $\chi(0)=0$ otherwise. The finite Fourier transform is the Gauss sum times $\bar\chi$: on units by a change of variables, and zero at non-units by primitivity; the constant of modulus one is fixed by orthogonality. Splitting the Mellin integral of $\theta_\chi-d_\chi$ at 1 gives the completed function without the factor $[s(s-1)]^{d_\chi}$:

$$
d_\chi\left(\frac1{s-1}-\frac1s\right)+\frac12\int_1^\infty
\left[(\theta_\chi(x)-d_\chi)x^{s/2}
+\omega_\chi(\theta_{\bar\chi}(x)-d_\chi)x^{(1-s)/2}\right]\frac{dx}{x}.
$$

Hence $\Xi_\chi$ has order at most 1 and is symmetric under reflection in the critical line. The Euler product excludes zeros with $\Re s>1$. On the line $\Re s=1$ the standard argument applies $3+4\cos\theta+\cos2\theta\ge0$ for $\sigma>1$ to get $\zeta(\sigma)^3|L(\sigma+iy,\chi)|^4|L(\sigma+2iy,\chi^2)|\ge1$. If there were a zero there, letting $\sigma\downarrow1$ leaves only the case of a real non-principal character and $y=0$. In that case, if $L(1,\chi)=0$, then $\zeta(s)L(s,\chi)$ is entire, and its Dirichlet coefficients are nonnegative and at least 1 at the squares. Expanding its Taylor series at 2 to the left as far as $1/2$, the interchange of summations, allowed by nonnegativity, would make the harmonic series over the squares converge, a contradiction. The line $\Re s=0$ is handled by reflection.

Here, when $\chi^2$ is non-principal, its series continues analytically to $\Re s>0$ because its sums over a period vanish; when it is principal, it is $\zeta$ times finitely many Euler factors. For the $\Xi_\chi$ above, the zero theorem and the Hadamard factorization give

$$
\Re\frac{\Xi'_\chi}{\Xi_\chi}(\sigma+iy)
=\sum_\gamma\frac{a}{a^2+(y-\gamma)^2}.
$$

The real constant term vanishes, by reflection, at any point of the critical line that is not a zero; taking $y=0$ gives (9). Let $f$ first be compactly supported, continuous and piecewise twice smooth; multiply by $\widehat{e^{a|\cdot|}f}(y)/\pi$ and integrate over $y$. The transform is $O((1+y^2)^{-1})$, and the integral of its absolute value against each Poisson kernel is $O_a((1+\gamma^2)^{-1})$, so (9) justifies the interchange. The transform of the Poisson kernel cancels $e^{a|v|}$, and the Euler series gives the prime terms of (10). For the gamma term use

$$
\psi(s)=-\gamma_{\rm E}+\int_0^\infty
\frac{e^{-x}-e^{-sx}}{1-e^{-x}}\,dx\qquad(\Re s>0).
$$

Here $e^{-\sigma x/2}e^{ax/2}=e^{-x/4}$, which gives (10). The $f$ actually used are the autocorrelations of the $g_m$ or $H_m$ below. These functions and their first and second derivatives (taken piecewise) are $O_m(e^{-|v|/2}(1+|v|)^{-3})$, and the second derivative of an autocorrelation can be taken by differentiating each factor once and changing the sign. Passing to the limit with smooth cutoffs tending to 1, the Fourier transforms are bounded uniformly by $O_m((1+y^2)^{-1})$, the zero sums are controlled by (9), and the prime terms by $\sum_{n\ge2}\log n/[n(1+\log n)^3]<\infty$. The gamma term grows logarithmically, so the limit can be taken.

Let $g_m(v)=e^{-v/2-m/z}R(v)F(v)$, extended by zero for $v\le V$. For $f=g_m$ the gamma term in (10) is $-\int_0^\infty g_m(v)e^{-v/2}/(1-e^{-2v})\,dv$. Since the character coefficients carry signs, they have to be combined first and then compared with the pole term with negative exponent. Let $G_N$ be the sum $G$ restricted to $\mathcal D_N$. Summing all coefficients amounts to substituting $n=1$ (with $v$ fixed) into the characters in (5). The direction $1+2=3$ is then cancelled by $W$, and the direction $1-2=-1$ leaves $G_N(z)^2$. Moreover

$$
G_N(z)^2\ge e^{-1/z}G_N(z)\ge G_N(z/2)\ge2\delta G_N(z/2),
$$

and the last term is exactly the sum of the coefficients of conductor 1. Hence the gamma term and the pole term with negative exponent are together nonpositive. Concretely, $g_m(-\log n)=0$ and $n^{-1/2}g_m(\log n)=n^{-1}e^{-m/z}R(v)F(v)$. Solving (10) for the prime terms, multiplying by the corresponding coefficients and adding gives

$$
\begin{aligned}
\mathcal T_N&\le 2\delta F_0\int_V^\infty RF G_N(z/2)\,dv+|Z_N|,\\
Z_N&=8\delta F_0\sum_\chi\sum_\gamma
\sum_{d,e\in\mathcal D_N}\nu_{de}(\chi)\xi_{de}(\chi)\widehat g_{d+e}(\gamma).
\end{aligned}
$$

The outer sum runs only over the primitive even characters that occur, and $\gamma$ runs over the ordinates of the zeros of that character.

By (3), the remaining main term is at most

$$
P_0=2\delta F_0\int_V^\infty R(v)F(v)G(z/2)\,dv
\le8C\int_V^\infty R(v)(1+\epsilon E_v)\frac{u-1.98+.11E_v}{u^3}\,dv.
$$

Put $s_0=10/U$ and

$$
I_j=\frac{10}{U^j}\left(\frac1{1+js_0}+\frac{js_0^2}{(1+js_0)^2}\right).
$$

Then $\int_V^\infty E_v u^{-j}dv\le I_j$. Indeed, by the Laplace integral of $u^{-j}$, the left-hand side is $10U^{-j}$ times the average of $(1+s_0r)^{-1}$ under the density $r^{j-1}e^{-r}/(j-1)!$. Expanding at $r=j$ into a constant, a linear term and the remainder $s_0^2(r-j)^2/[(1+js_0)^2(1+s_0r)]$, and using that the mean and the variance are both $j$, gives the claim. Also $\int_V^L(1-R)=h/2$, so

$$
P_0\le8C\left(\frac1U-\frac{1.98}{2U^2}
-\frac h2\frac{U+h-1.98}{(U+h)^3}+\epsilon I_2+.11(1+\epsilon)I_3\right)
<.229230133. \tag{11}
$$

## 4　Combining the zero contributions

Fix $a=.58$ and put

$$
H_m=g_m'+a g_m,\qquad M=.4z_0,\qquad
u_m=c+4\log\frac{m+M}{2t},\qquad
w_m=\frac1{(m+M)^2u_m^3}.
$$

For each primitive even character take a single function $\sum_{d,e}\nu_{de}(\chi)\xi_{de}(\chi)g_{d+e}(v)$, the sum being restricted to $\mathcal D_N^2$. At each zero write $w_\chi=\sum_{d,e}\nu_{de}(\chi)w_{d+e}$, and omit the characters of zero weight. Since $|\widehat H_m(\gamma)|^2=(a^2+\gamma^2)|\widehat g_m(\gamma)|^2$, first apply the Cauchy inequality over $(\chi,\gamma)$ with weight $w_\chi/(a^2+\gamma^2)$, and then use

$$
\frac{|\sum_{d,e}\nu_{de}(\chi)\xi_{de}(\chi)\widehat H_m(\gamma)|^2}{w_\chi}
\le\sum_{d,e}\nu_{de}(\chi)\frac{|\widehat H_m(\gamma)|^2}{w_m}.
$$

So the zero term is at most $8\delta F_0\sqrt{\mathcal A\mathcal B}$ in absolute value, where

$$
\mathcal A=\sum_{d,e}w_m\mathbb E_{de}\sum_\gamma\frac1{a^2+\gamma^2},
\qquad
\mathcal B=\sum_{d,e}\frac1{w_m}\mathbb E_{de}\sum_\gamma|\widehat H_m(\gamma)|^2. \tag{12}
$$

All upper bounds below are independent of $N$.

### 4.1　The prime terms in the first factor

In (9), what has to be controlled is the average over characters under **the probability given by the absolute coefficients**. Write $X_\ell(n)=\sum_{\chi\ne\chi_0\bmod\ell}\chi(n)$, which takes the values $k,-1,0$. Let $K_{de}(n)$ be the normalized average without the parity restriction; then

$$
\mathbb E_{de}\chi(n)=K_{de}(n)+K_{de}(-n).
$$

$K_{de}(n)$ is $\prod_{\ell\mid W}[(1+X_\ell/k)/2]$ times the product, over $\ell\mid de$, of the corresponding entries of the local matrices

$$
\begin{pmatrix}
1&X_\ell/k\\
X_\ell/k&[k+(k-1)X_\ell]/k^2
\end{pmatrix}. \tag{13}
$$

These come from the local coefficients of (5) by taking absolute values and normalizing. The matrix is positive semidefinite at all three possible values. Hence, for fixed $n$, the matrices $(K_{de}(\pm n))_{d,e}$ are positive semidefinite. On the other hand, $w_m$ is a positive mixture of the $e^{-mr}$: after writing $u_m^{-3}$ as $\int_0^\infty s^2e^{-su_m}ds/2$, only the Laplace integral of $(m+M)^{-2-4s}$ is needed. Hence

$$
\sum_{d,e}w_{d+e}\mathbb E_{de}\chi(n)\ge0.
$$

This step uses all conductors together. Since $L'/L=-\sum\Lambda(n)\chi(n)n^{-\sigma}$, this whole term of (9) contributes nonpositively to $\mathcal A$.

By the integral representation used for (15) below and the recurrence, $\psi(.54)\le\log(3.54)-1/7.08-1/.54-1/1.54-1/2.54<-1.76$. Hence, by (8), $de\le((m+M)/2)^2$ and $\mathbb E_{de}d_\chi=\mathbf1_{d=e}/(4\kappa(d))$,

$$
2a\mathcal A\le\sum_{d,e}w_m(u_m/2-4.04)+6.72\sum_d w_{2d}. \tag{14}
$$

Let $\mathcal U$ be the set of positive integers coprime to $210$. Its counting function up to $r$ differs from $Dr$ by at most $8/3$, since the error for the two classes $1,5$ modulo 6 is at most $2/3$, followed by inclusion–exclusion over 5 and 7. Hence for a nonnegative decreasing function $f$, $\sum_{d\in\mathcal D} f(d)\le D\int_0^\infty f+8 f(0)$, the constant having been relaxed.

Write $\ell_0=c+4\log(M/(2t))\in(38.50,38.51)$, $M>5150$, $k_0=4.04$. Apply the above twice to the decreasing positive function $f(m)=w_m(u_m/2-k_0)$. The double-integral part is

$$
\int_0^\infty m f(m)\,dm
=\int_{\ell_0}^\infty(1-e^{-(s-\ell_0)/4})\frac{s/2-k_0}{4s^3}\,ds
\le\frac1{8\ell_0}-\frac{k_0}{8\ell_0^2}
-\frac{1-2k_0/\ell_0}{2(\ell_0+4)^2},
$$

where for the exponential part we used the convexity of $s^{-2}$ and the mean 4 of the exponential distribution. Moreover $(s/2-k_0)/s^3$ is decreasing here, so the boundary and diagonal terms give

$$
\begin{aligned}
2a\mathcal A\le{}&D^2\left(\frac1{8\ell_0}-\frac{k_0}{8\ell_0^2}
-\frac{1-2k_0/\ell_0}{2(\ell_0+4)^2}\right)\\
&+\left(\frac{16D}M+\frac{64}{M^2}\right)\frac{1/2-k_0/\ell_0}{\ell_0^2}
+\frac{6.72}{\ell_0^3}\left(\frac D{2M}+\frac8{M^2}\right).
\end{aligned}
$$

Relaxing each term upwards using the two ends of the range of $\ell_0$ gives $\mathcal A<.000121213$.

## 5　Integral estimates for the second factor

In (10) take $f(w)=\int H_m(v)H_m(v+w)\,dv$, so that $\widehat f=|\widehat H_m|^2$. By

$$
\Re\psi(1/4+iy/2)\le\log|5/4+iy/2|+\frac1{12(5/4)^2}
\le .81+.012y^2, \tag{15}
$$

and Parseval's formula, the logarithm and gamma terms of (10), after averaging, are at most

$$
(\log(de)+2.067)\int H_m^2+.012\int (H'_m)^2. \tag{16}
$$

For (15), first use $\psi(z+1)=\psi(z)+1/z$, and then
$\psi(z)-\log z+1/(2z)=-\int_0^\infty e^{-zr}(\tfrac12\coth(r/2)-1/r)\,dr$, where the bracket lies between $0$ and $r/12$ (multiply by $r\sinh(r/2)$ and compare power series). Finally take the tangent of $\tfrac12\log x$ at $x=1/.096$.

Below, $x=m/z,\ y=1/u,\ B_0=.4,\ \Delta=M/z=B_0 e^{-(v-V)/4}$. Write $\rho=F'/F$; then $-.07\le\rho\le-3/u$, $0\le\rho'<.002$, and

$$
H_m=e^{-v/2-x}F\,[R'+(.08+\rho+x/4)R]\ge0.
$$

From $u_m=u+4\log((x+\Delta)/2)$ and $u_m\ge\ell_0>8$, the cube is still a concave function of $x+\Delta$. Taking its tangent at 2, and the tangent of the logarithm for $\log(de)\le2\log(m/2)$, gives

$$
\begin{aligned}
w_m^{-1}&\le z^2u^3 P_\Delta,\qquad
P_\Delta=(x+\Delta)^2[1+6(x+\Delta-2)y],\\
\log(de)+2.067&\le u\,Q,\qquad Q=1/2+(x-3.47)y.
\end{aligned} \tag{17}
$$

The double sums needed are bounded by the following factorial moments. If the polynomial $p(x)$ has nonnegative coefficients, then

$$
\sum_{d,e\in\mathcal D}e^{-2x}p(x)
 \le 1.008 D^2 z^2\,\mathcal M(p),\qquad
\mathcal M(x^j)=\int_0^\infty x^{j+1}e^{-2x}\,dx=\frac{(j+1)!}{2^{j+2}}. \tag{18}
$$

To prove (18): the number of elements of $\mathcal U$ in any interval is at most $D$ times its length plus $J_0=16/3$. For a nonnegative unimodal function, integrating over level sets bounds the sum by the integral plus $J_0$ times the peak. Applying this twice to $f(x)=x^j e^{-2x}$, the sum exceeds $D^2 z^2\mathcal M(x^j)$ by at most

$$
DzJ_0\left(2\int_0^\infty f + (j/2)\max f\right)+J_0^2\max f.
$$

This is because the second application integrates $\sup_{r\ge s}f(r)$, which equals the peak value from 0 to $j/2$ and $f(s)$ afterwards. Since $\max f\le j!/2^j$, the total factor is at most $(1+2J_0/(Dz))^2<1.008$.

To write out exact upper bounds for (16) divided by $w_m$ and summed over $d,e$, $\mathcal M$ below acts linearly in $x$ and keeps $y$. Let

$$
\begin{aligned}
K_0&=1.008D^2t^4(1+\epsilon)^2,\qquad H=.08+x/4,\qquad J=.05+.225x+x^2/16,\\
P&=x^2[1+(6x-12)y],\quad P_*=(x+B_0)^2(1+6x/U),\\
P_d&=((x+B_0)^2-x^2)(1+6x/U)+(x+B_0)^2\,6B_0/U,\\
P_r&=(x+B_0)^2(1-9.6/(U+h)+6x/U),\qquad Q_r=1/2-3.47/(U+h)+x/U .
\end{aligned}
$$

The subscript of $P_d$ only marks the shift term. From (17), $P_\Delta\le P_*$ and $P_\Delta\le P+e^{-(v-V)/4}P_d$. On the transition range also $P_\Delta\le P_r,\ Q\le Q_r,\ .08+\rho\le.015$. All polynomials to which (18) is applied have nonnegative coefficients in $x$ for fixed $u$.

Expand $H_m^2$. For the $R^2$ term use $R^2\le1$; for the other two terms use $\int(R')^2=6/(5h)$ and $2\int RR'=1$. Since $e^{-v}z^4=t^4$, the total contribution of the first term of (16) is at most $J_1+J_2+J_3$, where

$$
\begin{aligned}
J_1&=K_0\int_U^\infty u^{-2}\mathcal M\big(P Q(H-3y)^2\big)\,du,\\
J_2&=\frac{4K_0}{U^2}\mathcal M\big(P_d(1/2+x/U)H^2\big),\\
J_3&=\frac{K_0}{U^2}\mathcal M\big(P_rQ_r(1.2/h+.015+x/4)\big).
\end{aligned} \tag{19}
$$

Here $J_2$ uses $\int_V^\infty e^{-(v-V)/4}dv=4$. For the second term of (16), direct differentiation gives

$$
|H'_m|\le e^{-v/2-x}F\left(|R''|+(.56+x/2)R'+J R\right).
$$

Indeed, the coefficient of $R$ is $(-.5+\rho+x/4)(.08+\rho+x/4)+\rho'-x/16$, whose absolute value is at most $J$. Using the factors $2,4,4$ for the squares of the three terms, and $\int(R'')^2=12/h^3$, gives the bound

$$
J_4=.012K_0\,\mathcal M\left(P_*
\left[\frac{24/h^3+4(.56+x/2)^2\cdot1.2/h}{U^3}
+\frac{2J^2}{U^2}\right]\right). \tag{20}
$$

## 6　Prime terms and pole terms in the autocorrelation

By (13), writing $l=[d,e]$ for the least common multiple,

$$
|\mathbb E_{de}\chi(n)|\le
\sum_{\pm}\prod_{p\mid l}\left(\mathbf1_{n\equiv\pm1\bmod p}+\frac1{p-2}\right). \tag{21}
$$

This is because each local factor has modulus at most 1, and at most $1/(p-2)$ when $p\nmid n\mp1$, including the case $p\mid n$. The normalizing factor for $W$ has modulus at most 1.

For $j\mid l$ and $u\ge U$,

$$
\sum_{\substack{n\ge2\\n\equiv\pm1\bmod j}}
\frac{1+\log n}{n(1+\log n/u)^3}\le\frac{.52u^2}{j} \tag{22}
$$

for each sign separately. The summand is decreasing, and its integral over $[1,\infty)$ is $(u^2+u)/2$. Apart from the first term, use the integral divided by $j$. When $j>1$, the first $n$ is at least $j-1$, $j\ge11$, and $\sup_{r\ge0}(1+r)/(1+r/u)^3=4u/[27(1-1/u)^2]$. The first term times $j$ is at most $.2u$, which also holds for $j=1$. Expanding (21) and using (22), each sign gives the product

$$
\prod_{p\mid l}\left(\frac1p+\frac1{p-2}\right)\le l^{-2/3},
$$

since $p^{2/3}(1/p+1/(p-2))$ is decreasing and less than 1 at 11.

Since $\log2>h$, for $v\ge V,\ n\ge2$,

$$
0\le H_m(v+\log n)\le
 .172(1+\epsilon)e^{-v/2}n^{-1/2}(u+\log n)^{-3},
$$

where $e^{-x}(.08+x/4)\le.08+1/(4e)<.172$. Multiply this by $H_m(v)$ and use $\Lambda(n)\le\log n$. By (10), (17), (21) and (22), the absolute contribution of the prime terms to $\mathcal B$ is at most

$$
.36(1+\epsilon)^2\int_V^\infty
\frac{e^{-v}z^2}{u}\sum_{d,e} l^{-2/3}e^{-x}P_*(R'+H)\,dv . \tag{23}
$$

Here $.36>2\cdot.172\cdot 2\cdot.52$, which accounts for both sides of the autocorrelation and the two signs in (21).

Define the linear functional

$$
b_0=2.84,\quad b_i=2.84\prod_{j=0}^i(j+1/3)\ (i\ge1),\qquad
\mathcal N(x^j)=\sum_{i=0}^j\binom ji b_i b_{j-i}.
$$

Then

$$
\sum_{d,e}l^{-2/3}e^{-x}x^j\le1.52 z^{2/3}\mathcal N(x^j). \tag{24}
$$

To prove this, write $d=gk,e=gr$ with $g=(d,e)$, so that $l=gkr$. Keep only $(g,210)=1$ and relax $k,r$ to all positive integers. For every $s>0$,

$$
s\sum_{k\ge1}(sk)^{i-2/3}e^{-sk}\le b_i.
$$

For $i=0$ this follows from monotonicity. For $i\ge1$, bound the exponential below by $e^{-sk}$ on $[s(k-1),sk]$; the average of the power function there is at least $1/(i+1/3)$ times its value at the right end. Here $\Gamma(1/3)<2.84$, by bounding the exponential above by $1-x+x^2/2$ on $[0,1]$ and using $\int_1^\infty e^{-x}dx$ for the rest. Taking $s=g/z$, the binomial expansion gives the factor $z^{2/3}g^{-4/3}$. Finally $\sum_{(g,210)=1}g^{-4/3}\le4\prod_{p\mid210}(1-p^{-4/3})<1.52$, which proves (24). Since $z^{-4/3}<.0000034e^{-(v-V)/3}$, (23) is at most

$$
J_5=.36(1+\epsilon)^2t^4\frac{1.52\cdot.0000034}{U}
\,\mathcal N\big(P_*(1+3H)\big). \tag{25}
$$

Finally, only $d=e$ has conductor 1, with probability $1/(4\kappa(d))$. The two pole integrals of the autocorrelation add up to

$$
2(a^2-1/4)\left(\int e^{v/2}g_m(v)\,dv\right)
\left(\int e^{-v/2}g_m(v)\,dv\right)
$$

(integrating by parts for $H_m$). The first integral is at most $(1+\epsilon)/(2U^2)$, and the second at most $(1+\epsilon)\int_V^\infty e^{-v-x}u^{-3}dv$. For $x=2d/z$, $\sum_{d\ge1}e^{-x}P_*(x)\le20z$, by applying the unimodal bound (integral plus peak) term by term: a single term $x^j e^{-x}$ gives the bound $(z/2+1)j!$. Together with (17) and $\int_V^\infty z^{-1}dv=4/z_0$, the pole contribution is at most

$$
J_6=.022(1+\epsilon)^2t^4\frac{4\cdot20}{12880 U^2}. \tag{26}
$$

## 7　Total

After expansion, (19) needs only $\int_U^\infty u^{-j}du=U^{1-j}/(j-1)$ for $j>1$. Rounding each $J_i$ up in units of $10^{-16}$ gives, in order,

$$
3288458911,\quad 192972494,\quad 1183947796,\quad
140457397,\quad 271138799,\quad 2662674 .
$$

Hence $\mathcal B\le\sum_i J_i<.000000507964$. Using the rational upper bounds of (14) and (19)–(26) themselves before taking the square root, without first truncating $\mathcal A,\mathcal B$, we get

$$
8\delta F_0\sqrt{\mathcal A\mathcal B}<.005602881.
$$

By (6), (7), (11), (12) and this estimate, which is uniform in $N\ge1$,

$$
B<1.841589+.229230133+.005602881
=2.076422014<2.076423.
$$

This proves the theorem.

**Computation.** The program `upper_bounds.py` in this directory computes the bounds (11), (14) and (19)–(26) in rational arithmetic, rounding up with an integer square root only at the end: `python3 -I -B upper_bounds.py`. To check (7), run `python3 -I -B upper_prefix.py Brun_Constant_v1_Lean.zip`; the table in the archive is `verification/certificates/chaffin-twin-blocks.txt.xz`. The program reads the published enumeration and checks that the block boundaries are contiguous and even, and the cumulative counts $3023463123235320$ and $7237518093734545$ at $X$ and $Y$. Apart from these finite inputs and the zero theorem above, no predictions about the distribution of prime pairs and no numerical tables of zeros are used.

The elementary decimal inequalities in the text can be checked by one rational procedure. For a positive rational $x$, first take out a power of 2 so that the mantissa lies in $[1,2]$, and apply $w=(x-1)/(x+1)$ to the mantissa and to 2. Compute the logarithm as $2\sum_{j=0}^{24} w^{2j+1}/(2j+1)$, with remainder at most $2w^{51}/(51(1-w^2))$. For the exponential, first divide the argument by 64 so that its absolute value is at most 1, take the Taylor polynomial of degree 24, allow $3/25!$ on both sides, and then square six times. Fractional powers are handled by logarithms and exponentials, or by comparing integer powers directly.
