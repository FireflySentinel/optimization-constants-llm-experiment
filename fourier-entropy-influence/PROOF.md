# Conditionally shared inputs and a lower bound for the Fourier Entropy–Influence constant of monotone Boolean functions

December 14, 2026

**Theorem.** With the base-2 entropy convention of [entry 71a of Tao's table of optimization constants](https://teorth.github.io/optimizationproblems/constants/71a.html), let $`C_{\rm mon}`$ be the optimal constant when only coordinatewise monotone Boolean functions are allowed. Then

```math
C_{71}\ \ge\ C_{\rm mon}\ >\ 6.52185116767 .
```

The proof constructs a finite balanced monotone Boolean function $`F`$ with $`H(F)>6.52185116767\,(I(F)-1)`$. One input normally serves as a coordinate of a nine-bit core, and when the other eight bits satisfy a particular condition it also serves as the marker of an inner gate. Changing the input distribution near the marker changes both the mean of the inner gate and the pivotal probability of the marker. We use this to arrange a multilevel composition that keeps a small positive bias; only the last composition brings the mean back to zero. All the biases needed are produced from uniform independent inputs. The integer certificate is [certificate.py](certificate.py) in the same directory.

## 1. Composition with bias

Let $`C=6.52185116767`$. Independent signs $`X_i\in\{-1,1\}`$ have means $`x_i\in(-1,1)`$, and we write $`v_i=1-x_i^2`$. We compute $`\widehat f(S)=\mathbb E f\chi_S`$ in the product orthonormal basis $`\chi_S=\prod_{i\in S}(X_i-x_i)/\sqrt{v_i}`$. Write

```math
h(t)=-t^2\log_2 t^2,\quad h(0)=0,\quad
H(f)=\sum_S h(\widehat f(S)),\quad I(f)=\sum_S |S|\widehat f(S)^2.
```

For a Boolean function with mean $`z`$, put

```math
\eta(z)=h(z)+h(\sqrt{1-z^2}),\qquad
\Psi(f)=H(f)-\eta(z)-C(I(f)-1+z^2).
```

A single input has $`\Psi=0`$. When necessary, a subscript $`x`$ indicates the input means, and the subscript $`0`$ the uniform case. The table entry is the supremum of $`H_0(f)/I_0(f)`$ over all nonconstant Boolean functions of finitely many variables.

Let $`f`$ be monotone. The pivotal probability $`\pi_i`$ of the $`i`$-th input is the probability that changing it from negative to positive changes the output. The half-difference along this coordinate takes the values $`0,1`$, and Parseval applied to the half-difference gives

```math
\pi_i=\partial_{x_i}\mathbb E f,\qquad
\sum_{S\ni i}\widehat f(S)^2=v_i\pi_i.
```

Replace the inputs by monotone gates $`G_i`$ on disjoint sets of variables, with $`\mathbb E G_i=x_i`$. The outer frequency is recovered uniquely from the nonempty blocks met by a frequency of the composition. An occurring $`i`$-th block distributes its weight according to the squared spectrum of $`(G_i-x_i)/\sqrt{v_i}`$, whose entropy is $`(H(G_i)-\eta(x_i))/v_i`$ and whose mean frequency size is $`I(G_i)/v_i`$. Hence

```math
\begin{aligned}
H(f(G_i))&=H_x(f)+\sum_i\pi_i(H(G_i)-\eta(x_i)),\\ 
I(f(G_i))&=\sum_i\pi_i I(G_i),\\ 
\Psi(f(G_i))&=\Psi_x(f)+\sum_i\pi_i\Psi(G_i).
\end{aligned}\tag{1}
```

If the inputs at some positions all have mean $`b`$ and the other inputs are uniform, and $`M(b)`$ denotes the output mean, then the pivotal probabilities at these positions sum to $`M'(b)`$. If these positions are replaced by independent copies of one gate $`G`$ with mean $`b`$, the additional term in (1) is $`M'(b)\Psi(G)`$.

If a balanced finite monotone gate $`F`$ satisfies $`\Psi_0(F)>0`$, then $`I_0(F)>1`$. Indeed, the nonempty frequencies have total weight one, so equality can only occur for a homogeneous function of degree one; comparing the quadratic coefficients in $`F^2=1`$ then shows that at most one coefficient is nonzero, and the entropy is zero. Iterating $`F`$ blockwise on all of its inputs to depth $`k`$ keeps it balanced and monotone. By (1) the influence is $`I_0(F)^k`$ and the entropy is $`H_0(F)\sum_{j=0}^{k-1}I_0(F)^j`$. Letting $`k`$ tend to infinity gives $`C_{\rm mon}\ge H_0(F)/(I_0(F)-1)>C`$. This is the amplification argument of [O'Donnell and Tan, Lemma 5.1](https://arxiv.org/pdf/1304.1347#page=9).

## 2. The core and inputs that double as markers

We use the nine-bit core of [Vats, (L0) and Proposition 2.1](https://github.com/jagritvats/fei-c71-record/blob/05323fdfcb458d4d0976400ede79044ab8b019a9/paper.tex#L126-L171). Number the cell $`(r,c)`$ of $`\mathbb F_3^2`$ as $`3r+c`$. Put $`L=1`$ if some row or column is all positive, put $`L=-1`$ if some line of slope $`\pm1`$ is all negative, and put $`L=0`$ otherwise. Lines of the two kinds always meet, and $`L`$ is monotone. There are 247 positive points and 247 negative points. The zeros are the endpoints of nine edges $`e_i`$: on $`e_i`$ the bit $`X_i`$ is free, the other four cells in the row or column of cell $`i`$ are negative, and the remaining four cells are positive. Denote these fixed signs by $`\sigma_{ij}`$. Endpoints of different edges are not adjacent. Under the uniform measure every singleton coefficient equals $`57/256`$. These integer identities are checked directly in Section 6.

Write $`q=1/256,\ E_i=1_{e_i},\ d_i=X_iE_i`$. For nine monotone Boolean gates $`B_i`$, each with one designated input (its marker), define

```math
N((B_i))=L+\sum_i E_i B_i.
```

Here the marker of $`B_i`$ is the actual core input $`X_i`$, and the other inputs are independent variables private to that edge. So the gate is monotone within each edge, and outside the zero set the upward neighbours are positive and the downward neighbours negative; hence the whole gate is monotone. When the nine gates are the same we write $`N(B)`$. By default a new marker is core bit 0. From now on every occurrence of a gate is a new copy, and only the markers stated explicitly are shared with core bits. We write $`A[B]`$ for $`A`$ with its marker connected to $`B`$, keeping the marker of $`B`$, and $`A^k[B]`$ for $`B`$ wrapped in $`k`$ layers of $`A`$.

To compute a general $`N`$, write

```math
\mathbb E[B_i\mid X_i]=t_i+a_i X_i,\quad z_i=t_i+a_i x_i,\quad
K=L+\sum_i(t_i E_i+a_i d_i).
```

Here $`a_i`$ is the pivotal probability of the marker of $`B_i`$, and $`K`$ is the conditional mean given all core bits. Let $`k_T`$ be the uniform Fourier coefficients of $`K`$, and put

```math
f_S=\sum_{T\supseteq S}k_T\prod_{j\in T\setminus S}x_j,\quad
w_S=\prod_{j\in S}v_j,\quad M=f_\varnothing,\quad P_i=f_{\{i\}}.
```

Expanding each $`X_i`$ as $`x_i+\sqrt{v_i}\chi_{\{i\}}`$ shows that the coefficient of a core frequency is $`\sqrt{w_S}f_S`$. $`P_i`$ is the partial derivative of $`M`$ in $`x_i`$ with all $`t_j,a_j`$ fixed, so it includes the pivotal probability of input $`i`$ in its role as a marker.

Let $`H_2(s)=-s\log_2 s-(1-s)\log_2(1-s)`$ and write

```math
Q_i=q\prod_{j\ne i}(1+\sigma_{ij}x_j),\qquad
e_i^*=-\log_2 Q_i+\sum_{j\ne i}H_2((1+x_j)/2).
```

$`Q_i`$ is the probability of entering edge $`i`$. The squared spectrum of $`E_i`$ has total weight $`Q_i`$, and after normalization it is a product of eight two-point distributions: the probability that a bit is absent from the frequency is the probability that it takes its fixed sign. Hence $`H(E_i)=Q_i e_i^*`$.

Let $`g_i=1-z_i^2`$. Then we have the exact formula

```math
\begin{aligned}
\Psi(N)&=\Psi_{\rm core}+\sum_i Q_i\mathcal P_i,\\ 
\Psi_{\rm core}
&=\sum_{S\ne\varnothing}w_S\big[h(f_S)-f_S^2\log_2 w_S\big]
 +(1-M^2)\big[\log_2(1-M^2)+C\big]-C\sum_i v_iP_i,\\ 
\mathcal P_i
&=\Psi(B_i)-g_i\log_2 g_i
 -v_i\big[h(a_i)-a_i^2\log_2 v_i\big]
 -C(g_i-v_i a_i)+(g_i-v_i a_i^2)e_i^* .
\end{aligned}\tag{2}
```

Indeed, a term with a nonempty private frequency comes from a single edge. Its spectrum is the tensor product of the spectrum of $`B_i`$ with the constant term and the marker singleton removed, and the spectrum of $`E_i`$. The former has mass $`g_i-v_i a_i^2`$ and entropy $`H(B_i)-h(z_i)-h(\sqrt{v_i}a_i)`$. The entropy of the private terms follows from $`h(st)=s^2h(t)+t^2h(s)`$. The total influence of the private coordinates is $`Q_i(I(B_i)-v_i a_i)`$, and that of all core coordinates is $`\sum_i v_iP_i`$. Substituting into the definition of $`\Psi`$ gives (2). If core bit $`i`$ is further replaced by a gate, then by (1) the term $`P_i\Psi(G_i)`$ is counted only once.

## 3. Basic gates and an estimate for private frequencies

Let $`R_0(y,t)=t`$, with marker $`y`$. Recursively,

```math
W_j=N(R_j),\qquad R_{j+1}=W_j^3[W_j].
```

These gates change the sign of their output when all inputs change sign and are permuted by a certain permutation that fixes the marker position. On the core use $`(r,c)\mapsto(r+c,r-c)`$, which fixes 0 and exchanges the rows and columns with the two diagonal directions. Under the sign change each edge is then mapped to the corresponding new edge; on the private bits use the permutations of the subgates, and since markers are joined in composition, induction applies. Hence each gate is balanced under uniform inputs.

Let $`m_j,p_j`$ be the uniform pivotal probabilities of the markers of $`R_j,W_j`$, respectively, and $`K_j=L+m_j\sum_i d_i`$. Below, $`H_0(K_j)`$ is also the sum over the coefficients of this real-valued function. By (1), (2) and the multiplicativity of pivotal probabilities under chaining,

```math
\begin{aligned}
m_0&=0,\quad \Psi_0(R_0)=0,\quad p_j=q(57+m_j),\quad m_{j+1}=p_j^4,\\ 
\Psi_0(W_j)&=H_0(K_j)+144q-266qC+
 9q\big[\Psi_0(R_j)-h(m_j)-16m_j^2\big],\\ 
\Psi_0(R_{j+1})&=(1+p_j+p_j^2+p_j^3)\Psi_0(W_j).
\end{aligned}\tag{3}
```

Here $`Q_i=q,e_i^*=16`$ and $`9q(57+1)-1=266q`$. Below only the basic gates with $`j=16,17`$ are needed, and both have $`0.0024< m_j<0.0025`$.

When the subgate is $`R_j`$ with $`j\in\{16,17\}`$, its private bits are uniform, and its marker mean $`x=x_i`$ satisfies $`|x|\le0.001`$, write $`m=m_j`$. Then $`a_i=m,z_i=mx`$, and

```math
\mathcal P_i\ \ge
 \Psi_0(R_j)-C(1-m)-h(m)-x^2/30+(1-m^2)e_i^* .
\tag{4}
```

To prove this, write $`R_j=A+yD`$, where $`y`$ is the marker and $`D`$ takes the values $`0,1`$. Let $`A_T,D_T`$ be the uniform spectra in the private bits. Then $`A_\varnothing=0,D_\varnothing=m`$ and $`\sum_T D_T^2=m,\sum_T A_T^2=1-m`$. The total influence of the private coordinates is affine in $`x`$, and it is even by the sign-change permutation above, so it is constantly $`I_0(R_j)-m`$. The spectral entropy of the nonempty private frequencies is

```math
\sum_{T\ne\varnothing}\big[h(A_T+xD_T)+h(\sqrt{1-x^2}D_T)\big].
```

This sum is also even, so the first-order terms cancel. If $`D_T\ne0`$, let $`r=A_T/D_T`$. Expanding directly with the formula for $`h(st)`$, each term, after its constant and linear terms are removed, leaves

```math
D_T^2\big[h(r+x)-h(r)-xh'(r)+h(\sqrt{1-x^2})\big].
```

Since $`h''(s)/2=-2\log_2|s|-3/\ln 2`$, this is at least

```math
-x^2D_T^2\big[3/\ln 2+2\log_2(|r|+0.001)\big].
```

The integral form of the remainder still applies across zero, because $`h'`$ is continuous and the logarithmic singularity is integrable. Terms with $`D_T=0`$ do not change. With weights $`D_T^2/(m-m^2)`$ on the nonempty frequencies, the Cauchy–Schwarz inequality shows that the weighted mean of $`|r|`$ is at most $`\sqrt{(1-m)/(m-m^2)}=1/\sqrt m`$. By concavity of the logarithm, $`1/\sqrt m+0.001<21`$ and

```math
0.0025\,(3/\ln 2+2\log_2 21)<1/30
```

the entropy loss is at most $`x^2/30`$. The private spectral mass $`1-m^2`$ does not change, and substituting into the private part of (2) gives (4).

## 4. The wiring of one round

Below, a *signal* is an independent sign with mean $`b`$ that has not yet been replaced by the actual gate producing this bias. Each use of a signal takes a new input, and inputs not otherwise specified are uniform and independent. Label the other four cells in the row and column of core cell 0, and the remaining four cells, by

```math
U=\{1,2,3,6\},\qquad V=\{4,5,7,8\}.
```

Fix the interval

```math
\mathcal B=[0.000402,0.000455],\qquad b_*=0.00044 .
```

**Inner gate.** In $`R_{17}=W_{16}[W_{16}^2[W_{16}]]`$, connect bits 1 to 8 of the outermost $`W_{16}`$, and only these, to signals. Its bit 0 still takes the other three layers, and the marker of the deepest layer is kept. Call the resulting gate $`B`$.

**The marked gate $`A(Y)`$.** Take a $`W_{17}`$, use its bit 0 as the marker, connect the four bits of $`U`$ to signals, and leave the four bits of $`V`$ uniform. Replace only the subgates $`R_{17}`$ on the four edges of $`V`$ by $`B`$; the free bit of the corresponding edge still serves as the marker of $`B`$. Call the resulting gate $`D`$. Around $`D`$, nest three layers of $`W_{17}`$ through the marker. If a gate $`Y`$ is given, then among these three layers only the layer next to $`D`$ has its four bits of $`U`$ connected to independent copies of $`Y`$; without $`Y`$ these four bits are uniform. The marker of $`D`$ is kept.

**Merging.** Define $`J(X;Y)`$ as $`N(A(Y))`$ with each of its nine core bits connected to a copy of $`X`$. On edge $`i`$, the output of this same copy of $`X`$ is the marker of the $`A(Y)`$ on that edge. Let $`O`$ be a uniform sign, and let $`\varnothing`$ mean that no $`Y`$ is supplied. Take

```math
\begin{aligned}
Y_0&=O,\quad Y_{j+1}=J(Y_j;\varnothing)\quad(0\le j<8),\\ 
X_0&=O,\quad X_{j+1}=J(X_j;Y_8)\quad(0\le j<7).
\end{aligned}
```

Even when two inputs are given the same formula, disjoint copies are always used.

**End of a round.** Let $`E^{(n)}(X)`$ be $`W_{16}`$ with each of the bits $`0,\ldots,n-1`$ connected to a copy of $`X`$ and the other bits uniform. Put

```math
T_n=(E^{(9)})^{\circ 3}(E^{(n)}(X_7)),\qquad
n=\begin{cases}9& b\le b_*,\\8& b>b_*.\end{cases}
```

For given $`n`$, let $`M_n(b),\psi_n(b)`$ denote the output mean and the value of $`\Psi`$ of $`T_n`$. The derivative $`M_n'`$ is always taken with the wiring fixed. In each round the choice of $`n`$ uses only the exact mean of the preceding finite gate and does not depend on the values of the current inputs.

In addition, let the closing gate $`Z`$ be $`W_{16}`$ with bit 0 uniform, the four bits of $`U`$ of mean $`b`$, and the four bits of $`V`$ of mean $`-b`$. The sign-change permutation of Section 3 preserves this distribution, so $`Z`$ has mean zero.

## 5. Producing the bias from uniform inputs and restoring balance

Section 6 proves the following inequalities. On the intervals specified in Section 4 for each choice, writing $`M=M_n(b)`$, we have

```math
M\in\mathcal B,\qquad 0.9999\le \lambda=\frac{bM_n'(b)}{M}\le1,\qquad
\psi_n(b)+4M(M-b)>10^{-9}.
\tag{5}
```

Moreover, $`\Psi(Z)>0`$ for all $`b\in\mathcal B`$.

Now take all bottom-level inputs to be independent uniform signs, with the positive sign as true. Let

```math
G_0=z\ \lor
 \left(\left(\bigwedge_{i=1}^{11}y_i\right)\land
 (y_{12}\lor y_{13}\lor y_{14})\right).
```

Its mean $`b_0=7/16384`$ lies in $`\mathcal B`$. The influence of $`z`$ is $`1-b_0`$, each of the first eleven inputs $`y_i`$ has influence $`b_0`$, and each of the last three has $`1/16384`$, so $`I(G_0)=1+10b_0+3/16384`$.

Given a gate $`G`$ with mean $`b`$, replace all signals in $`T_n`$ by independent copies of $`G`$, and call the new gate $`G'`$; its mean is $`M`$. By (1),

```math
\Psi(G')=\psi_n(b)+M_n'(b)\Psi(G).
```

Define

```math
\rho(G)=\Psi(G)/b+4b-0.002.
```

Then

```math
\rho(G')=\lambda\rho(G)
 +\frac{\psi_n(b)+4M(M-b)}{M}
 +(1-\lambda)(4b-0.002).
\tag{6}
```

By (5), the sum of the last two terms is strictly greater than $`10^{-9}/0.000455-0.0001\cdot0.002>10^{-6}`$. Since $`0<\lambda\le1`$, while $`\rho`$ is negative it increases by more than $`10^{-6}`$ in each round, and once it is nonnegative it stays nonnegative. From $`H(G_0)\ge0`$ and

```math
\eta(b_0)\le b_0^2\big(\log_2(1/b_0^2)+1/\ln 2\big)<26b_0^2
```

we get $`\rho(G_0)>-100`$. Starting from $`G_0`$ and taking exactly $`10^8`$ rounds, the resulting $`G`$ satisfies $`\rho(G)\ge0`$, and $`4b<0.002`$, so $`\Psi(G)>0`$.

Finally, connect the four bits of $`U`$ in $`Z`$ to independent copies of $`G`$, and the four bits of $`V`$ to independent copies of the dual gate $`G^*(x)=-G(-x)`$. The latter is still monotone, has mean $`-b`$, and has the same uniform squared spectrum as $`G`$. The resulting $`F`$ is a finite, balanced, monotone Boolean function. By (1) and the inequality for the closing gate, $`\Psi_0(F)\ge\Psi(Z)>0`$. Section 1 now gives the theorem.

## 6. Integer certificate for (5)

Run `python3 -I -B certificate.py` in this directory. All data used are in that file. The certificate computes only (3) and the fixed wiring of Section 4; (6) already gives the induction for any number of rounds, so the $`10^8`$ rounds need not be unrolled.

### 6.1. Computing the gates

`geometry` evaluates the row, column and diagonal tests on all 512 sets of positive cells of the nine-bit core, checks the positive and negative counts, the endpoints of the zeros, and that different edges are not adjacent, and then applies $`(a,b)\mapsto(a+b,b-a)`$ bit by bit. Dividing the result by 2 gives $`\widehat L_0(S)/q`$, and every singleton value is 57. For $`E_i`$, the uniform coefficient is $`q\prod_{j\in S}\sigma_{ij}`$ if $`i\notin S`$, and zero otherwise. For $`d_i`$, replace $`S`$ by $`S\triangle\{i\}`$. `shapes` sums over all edges and over the edges of $`V`$, respectively. `base` uses (3). `core` obtains the $`f_S,w_S`$ of (2) by substituting $`X_i=x_i+\sqrt{v_i}\chi_{\{i\}}`$ bit by bit. `edge` computes $`Q_i,e_i^*`$. `private` uses (2); `plain` uses (4) for an unmodified $`R_j`$ and checks the range of the marker bias; `simple` collects these terms for a $`W_j`$ in which only the distribution of the core inputs is changed. All the lower bounds for $`\Psi`$ above are propagated with nonnegative coefficients, because the multipliers in (1) and (2) are pivotal probabilities or edge probabilities.

The means and derivatives are detailed below, together with which inputs enter the additional terms of (1). Each $`P_i`$ is computed under the corresponding input distribution of the current gate.

* In `corner_gate`, the mean $`z`$ of $`B`$ with uniform marker is given by $`W_{16}`$ at $`(0,b,\ldots,b)`$. We have $`dz/db=\sum_{i=1}^8 P_i`$, the pivotal probability of the marker is $`a=P_0p_{16}^3`$, and $`\Psi`$ gains $`P_0(1+p_{16}+p_{16}^2)\Psi_0(W_{16})`$. So the conditional-mean core of $`D`$ is $`K_{17}+\sum_{i\in V}(zE_i+(a-m_{17})d_i)`$. The identity $`a(0)=p_{16}^4=m_{17}`$ holds exactly.
* `arm` takes $`x`$ as the marker mean and first computes $`D`$. Differentiating in $`b`$ with $`x`$ fixed gives $`d=\sum_{i\in U}P_i+\sum_{i\in V}Q_i\,dz/db`$, because the free bits on $`V`$ are uniform and independent of the edge events. The pivotal probability of the marker starts as $`P_0`$. With each added layer, both are multiplied by the $`P_0`$ of that layer, and the $`\Psi`$ of the previous layer, multiplied by $`P_0`$, is added to the $`\Psi`$ of the layer. When $`Y`$ is connected, $`(\sum_{i\in U}P_i)(\mathbb E Y)'`$ is also added to the derivative, and $`(\sum_{i\in U}P_i)\Psi(Y)`$ to $`\Psi`$.
* `joint` takes $`x=\mathbb E X`$. Let $`z,a,d`$ be the mean of $`A(Y)`$ at this point, the pivotal probability of its marker, and its derivative with $`x`$ fixed, so that $`t=z-xa`$. The nine edges all have the same $`Q_i,e_i^*`$. The derivative after merging is $`(\sum_i P_i)(\mathbb E X)'+9Q_0d`$, and $`(\sum_iP_i)\Psi(X)`$ is added after (2). For `expand` the derivative is $`(\sum_{i< n}P_i)(\mathbb E X)'`$ and the additional term is $`(\sum_{i< n}P_i)\Psi(X)`$.

### 6.2. Intervals and remainders

Lower and upper endpoints are stored as integers in units of $`1/L_*=2^{-224}`$, and arithmetic operations round outward. For $`1\le A/B\le2`$, let $`s=(A-B)/(A+B)`$, $`P_0=\lfloor L_*s\rfloor`$, $`P_{j+1}=\lfloor P_js^2\rfloor`$ and $`m=80`$. Put $`D_*=\sum_{j=0}^{m-1}\lfloor2P_j/(2j+1)\rfloor`$. Then

```math
D_*\le L_*\ln(A/B)\le D_*+4m+1.
```

Since $`s\le1/3`$, the accumulated rounding loss of each $`P_j`$ is at most $`9/8`$, each term of the odd power series loses less than 4, and the tail is at most $`9L_*/(4(2m+1)3^{2m+1})<1`$. Separating the integer power of two first, then applying this formula and dividing by $`\ln 2`$, gives the enclosing interval of `log_at`.

A triple $`(c,a,e)`$ of `J` stands for $`c+ab+e(b)b^2`$, where the coefficient of the third term is enclosed by the interval $`e`$ throughout $`\mathcal B`$. For $`\Psi`$ this expression may be a proven lower bound. The second-order remainder coefficient of the product of two triples is

```math
c_1e_2+c_2e_1+(a_1+be_1)(a_2+be_2).
```

Let $`t=a+be`$. Expanding a function $`\phi`$ at $`c`$, the second-order coefficient is taken to be $`\phi'(c)e+\phi''(\xi)t^2/2`$, where $`\xi`$ lies between $`c`$ and $`c+bt`$, and this segment is enclosed by $`c+[0,0.000455](a+[0,0.000455]e)`$. `logj` and `hj` carry this out for $`\log_2`$ and $`h`$, respectively; with a nonzero centre they check that the arguments of the logarithms used are positive. If the centre of $`h`$ is zero, they use

```math
h(bt)=b^2\big[h(t)-2t^2\log_2 b\big].
```

When the interval of $`t`$ contains zero, the program checks $`|t|\le1/2`$ and uses the monotonicity of $`h`$ on $`[0,1/2]`$. Derivatives are computed separately as intervals with the formulas of Section 6.1; the remainder bounds are not differentiated.

### 6.3. Strict comparisons

`bound` gives the following enclosing intervals, where $`r=M_n(b)/b`$.

| $`n`$ | $`r`$ | $`M_n'(b)`$ |
|---|---|---|
| 9 | $`[1.033064844740968,1.033069814320556]`$ | $`[1.033022149605265,1.033032169316621]`$ |
| 8 | $`[0.918279873608479,0.918284288340276]`$ | $`[0.918241945386495,0.918250844197975]`$ |

Multiplying the respective input intervals by $`r`$ gives $`M_n(b)\in\mathcal B`$, and $`0.9999\le M_n'(b)/r\le1`$. For the triple lower bound of $`\psi_n`$, the lower endpoints of the three coefficient intervals, rounded down further, are as follows.

| $`n`$ | $`c_-`$ | $`a_-`$ | $`e_-`$ |
|---|---:|---:|---:|
| 9 | $`-0.000001021275428`$ | $`0.004700699490640`$ | $`-5.502861040941045`$ |
| 8 | $`-0.000000908387327`$ | $`0.004178399547235`$ | $`-4.472238821377775`$ |

With integer intervals take $`k_-=\inf(e+4r(r-1))`$. Then $`\psi_n+4M_n(M_n-b)`$ is at least the concave quadratic $`c_-+a_-b+k_-b^2`$. Using the intervals without the decimal display rounding, the certificate gives the following strict lower bounds at the two endpoints.

| $`n`$ | left endpoint | right endpoint |
|---|---:|---:|
| 9 | $`1.2017\cdot10^{-9}`$ | $`8.1305\cdot10^{-9}`$ |
| 8 | $`6.1702\cdot10^{-9}`$ | $`4.7766\cdot10^{-9}`$ |

Concavity gives the last inequality of (5). For the closing gate, `simple` at $`(0,b,b,b,-b,-b,b,-b,-b)`$ gives $`\Psi(Z)>3.9019\cdot10^{-7}`$. Hence all the inequalities used in Section 5 hold, and the theorem is proved. $`\square`$
