# One peak and the prime factors on both sides of Poisson summation

**PROVED reduction.** Fix the oscillation parameter $F=t\sqrt M$. Dividing an index by $d$ on the spectral side and by $e$ on the physical side moves the two band widths in **opposite** directions, to $M/d$ and $Me$. It costs $d^{-3/4}e^{-1/4}$. This gives a simultaneous prime restriction for one peak, with no averaging over $t$.

For instance take 159 spectral indices and one physical index. At each prime require the following.

* The spectral product is squarefree and coprime to the physical index.
* The physical index is fourth-power-free.
* No index uses a prime at most $\log F$.

The same test works with 80 indices of each kind, using the physical **product** in these rules. All nonzero spectral entries use only primes $1\bmod4$. Inert primes can occur squared on the physical side.

At a maximum over widths with $F$ fixed, every polynomially high peak forces a mixed sum of this kind nearly as large as the full power. In the 159 to 1 version at $t\asymp M^{41/40}$, a maximum of height $M^{\alpha+o(1)}$, $\alpha>0$, forces
$$
 e\le M^{\frac43(1/80-\alpha)+o(1)},\qquad
 \prod_{i=1}^{159}d_i\le e M^{o(1)}.
$$
Thus the bound is on the **product** of all spectral displacements. At $\alpha=0.00645$ each side costs at most $M^{0.008067}$ for large $M$. At $\alpha=1/80$ all the shifts are subpower and one can even require that the **entire mixed product be squarefree**. Precise alternatives for an arbitrary peak are given below. The required cancellation on the remaining mixed sums is **OPEN**.

## Exact finite transforms

Use the smooth $\phi$ in [MIXED](../cassidy_concentration_20261229/MIXED.md) and put $g(n)=r_2(n)/4$. Write
$$
 f_F(x)=\phi(|x|^2)|x|^{-3/2} e(F|x|),\qquad
 e(s)=\exp(2\pi i s),\quad x\in\mathbb R^2 .
$$
Evaluate radial functions at the indicated radius and use the negative Fourier sign. For $1/2\le U\le4F^2$, $F\ge3$, put
$$
 \begin{aligned}
 A(U)&=4U^{-3/4}\sum_{m\ge1}g(m)f_F(\sqrt{m/U})
             = S_U(F/\sqrt U),\\
 B(U)&=4U^{1/4}\sum_{1\le n\le4F^2/U}g(n)\widehat f_F(\sqrt{Un}).
 \end{aligned}
$$
Set $A(U)=0$ below the interval and $B(U)=0$ above it. On the interval Poisson summation on $\mathbb Z^2$ gives $A(U)=B(U)+O_C(F^{-C})$ for every $C>0$. The zero mode and radii above $2F$ are negligible by integration by parts with gradient of size $\gg F+|\xi|$. As in [SQUARES](../cassidy_same_shells_20261229/SQUARES.md), the radial bound is
$$
 |\widehat f_F(r)|\ll_N F^{-1/2}(1+|r-F|)^{-N}+F^{-N}
                         \qquad(0\le r\le 2F).
$$
Indeed use nonstationarity below $F/2$, then the fixed-order $J_0$ expansion and integration by parts in the smooth radial variable. Consecutive unit intervals for $r=\sqrt{Un}$ contain $O(1+F/U)$ integers $n$. Consequently
$$
 |B(U)|\ll_\epsilon F^\epsilon
     (F^{1/2} U^{-3/4}+F^{-1/2}U^{1/4})
       \ll_\epsilon F^\epsilon(1+F^{1/2}U^{-3/4}).             \tag{1}
$$

Fix $u,v\ge1$ with $p=u+v$ fixed. Let $P(\mathbf U,\mathbf V)$ be the product of $u$ sums $A(U_i)$ and $v$ sums $B(V_j)$, with any chosen factors conjugated. Let $Z$ be its expansion restricted by the three rules above, changing the small prime cutoff to $L=\max(L_0(p),\log F)$. Define the Euler coefficients as follows. For a prime $\ell$ put
$$
 G_\ell(z)=\sum_{a\ge0}g(\ell^a)z^a
 =\frac1{(1-z)(1-\chi_{-4}(\ell)z)},\qquad
 Q_\ell=\prod_iG_\ell(z_i)\prod_jG_\ell(w_j).
$$
For $\ell\le L$ set $T_\ell=1$. Otherwise take
$$
 T_\ell=g(\ell)\sum_i z_i+
 \sum_{\substack{\mathbf b\ge0\\|\mathbf b|\le3}}
      \prod_j g(\ell^{b_j})w_j^{b_j}.
$$
Here $|\mathbf b|$ is the sum of the entries. Let $c(\mathbf d,\mathbf e)$ be the multiplicative array given by the local power series $Q_\ell/T_\ell$ at the prime valuations of the shifts, and $\widetilde c$ the one for $T_\ell/Q_\ell$. With $D=\prod_i d_i$, $E=\prod_j e_j$, coefficient convolution gives
$$
 P(\mathbf U,\mathbf V)=
 \sum_{\mathbf d,\mathbf e} c(\mathbf d,\mathbf e)
 D^{-3/4} E^{-1/4}
 Z((U_i/d_i)_i,(V_je_j)_j).                                 \tag{2}
$$
The reverse identity interchanges $P,Z$ and uses $\widetilde c$. These are finite sums since only $d_i\le2U_i$ and $e_j\le4F^2/V_j$ can contribute. In particular these operations on the actual Fourier kernel introduce no approximations.

For either array $c_*$ one has
$$
 \sum_{d_i,e_j\le 8F^2}|c_*(\mathbf d,\mathbf e)|
 D^{-3/4} E^{-1/4}\left(1+(D/E)^{1/4}\right)\le F^{o(1)}.      \tag{3}
$$
For the first weight every nonconstant local monomial at $\ell>L$ with total degrees $(a,b)$ has $3a+b\ge4$. For the second it has $a+b\ge2$. Indeed $Q_\ell-T_\ell$ has exactly these restrictions, and division by either series can only add nonnegative degrees. The sums of absolute coefficients of total degree $k$ are $\le C_p^k$ for $k\ge1$ by geometric expansion at the origin, uniformly in $\ell$. Taking $L_0$ sufficiently large gives local absolute sums $1+O_p(1/\ell)$ for each weight. Their product through $8F^2$ is $F^{o(1)}$ by the elementary bound $\sum_{\ell\le y,\ \ell\ {\rm prime}}1/\ell=O(\log\log(3y))$, obtained by bounding the sum at exponent $1+1/\log y$ by $\log\zeta(1+1/\log y)$. For the small primes the local series are products of $G_\ell$ or their inverses. Their absolute products have logarithm $O_p(\sum_{2\le n\le L}n^{-1/4})=o(\log F)$. This proves (3).

## What a single peak forces

Let $\mathcal A=\max(1,\sup_{1/2\le U\le4F^2}|A(U)|)$. From the reverse identity and (3),
$$
 \sup|Z|\le F^{o(1)}\mathcal A^p .
$$
In (2) take every starting width equal to $M$ and put $W=|A(M)|\ge1$. Since $|P|=(1+o(1))W^p$, there is a choice of shifts with
$$
 \begin{aligned}
 |Z((M/d_i)_i,(Me_j)_j)| &\ge F^{-o(1)}W^p,\\
 D/E &\le F^{o(1)}(\mathcal A/W)^{4p},\\
 W^p &\le F^{o(1)}\mathcal A^{p-1}
             (1+F^{1/2}M^{-3/4}e_j^{-3/4})
                \quad\text{for every }j .                         \tag{4}
 \end{aligned}
$$
Indeed (3) bounds the sum of the absolute coefficients times $1+(D/E)^{1/4}$. Thus some shifted $Z$ has modulus at least $F^{-o(1)}W^p(1+(D/E)^{1/4})$. Compare with the uniform estimate for $Z$. For the last line apply its reverse identity, using (1) on slot $j$ whose physical width only increases on further shifts. This proves (4) even when the given peak is far from the maximum.

In particular $\max(1,\sup |Z|)=F^{o(1)}\mathcal A^p$ in the sense of upper and lower subpower factors. For the lower bound it suffices to take the supremum on the smaller family of widths $M/d_i,Me_j$ starting at one common $M$. Thus a uniform subpower estimate for the mixed sum is equivalent to that for the original bands. The latter is equivalent to Hardy by the [disk convolution and truncation](../cassidy_concentration_20261229/MIXED.md#proof-at-all-orders-and-both-ends). Indeed the usual widths $1\le M\le t$ are covered, and (1) is subpower for $U\ge F^{2/3}$, with bounded widths trivial. For the other direction the convolution estimate applies uniformly to real widths $1\le U\le t$ by the identical smooth cutoff argument, or by a dyadic partition of the multiplier with bounded overlap and uniformly bounded Schwartz seminorms after rescaling.

For $t\asymp M^{41/40}$, $F\asymp M^{61/40}$ and $F^{1/2}M^{-3/4}\asymp M^{1/80}$. Whenever $\mathcal A/W=M^{o(1)}$ and $W=M^{\alpha+o(1)}$ for $\alpha>0$, (4) gives the displayed bounds at the start for $v=1$. Otherwise the possible larger peak at another width is genuine lost information. There is no assertion that the maximum must occur in this narrow range.

## Squarefree across the entire mixed tuple at saturation

Replace $T_\ell$ above $L$ by $1+g(\ell)(\sum z_i+\sum w_j)$, so all labels together have a squarefree product. Denote the resulting test by $Z_2$. For this version only the second weight in (3), $D^{-1/2}E^{-1/2}$, is available.

Take $v=1$, $t\asymp M^{41/40}$ and $W=M^{\alpha+o(1)}$, $\alpha>0$. This time the record assumption is only **one-sided**. Suppose
$$
 \mathcal A_-=\max(1,\sup_{1/2\le U\le M}|A(U)|)
                           = W M^{o(1)}.
$$
Then some displacements satisfy
$$
 |Z_2((M/d_i)_i,Me)|\ge M^{-o(1)}W^p(D/e)^{1/4},\qquad
 D e^2\le M^{4(1/80-\alpha)+o(1)} .                              \tag{5}
$$
At saturation this gives the asserted entirely squarefree product. Below saturation there is a possible loss of $M^{(1/80-\alpha)/2+o(1)}$ in the height.

First hold the physical label $n$ fixed. The inner restricted spectral sum has modulus at most $F^{o(1)}\mathcal A_-^u$. Indeed apply the reverse identity to the $u$ spectral slots only, adding the primes of $n$ to the excluded primes. The absolute local factors at those additional primes have logarithm $O_p(\ell^{-3/4})$, summing to $o(\log F)$ since $n\le 8F^2$ has at most $O(\log F)$ distinct prime factors. The bound (1) by absolute values now gives
$$
 |Z_2((M/d_i)_i,Me)|
 \le F^{o(1)}\mathcal A_-^u F^{1/2}M^{-3/4}e^{-3/4}
                   \qquad (e\le F/M).
$$
Here the additive term of (1) is absorbed by the first term before the simplification there.

We show below that all larger $e$ in (2) together cost $o(W^p)$. Then (2) with the available weight $D^{-1/2}e^{-1/2}$ forces the first inequality in (5). Comparing with the last display proves the second.

### The tail on the physical side

Put $X=t^2\asymp M^{2.05}$ and $H=F/M\asymp M^{.525}$. We need an elementary short-interval bound. Among integers $N$ with $|N-X|\le M^{.526}$, those divisible by some $d^2$ with $d\ge M^{.1}$ number $O(M^{.49})$.

For $M^{.1}\le d\le M^{.45}$ this follows by summing $O(1+M^{.526}/d^2)$. For $d\ge M^{.79}$ fix the remaining factor $N/d^2\ll M^{.47}$, which allows at most one $d$ by spacing. In the intervening dyadic ranges write $d\asymp Y=M^y$. We require $\|X/d^2\|\ll M^{.526}/Y^2$. A Fejér kernel of order $J$ divided by $J$ majorizes this indicator up to a fixed constant whenever $JM^{.526}/Y^2=o(1)$. Thus the count is
$$
 \ll Y/J+ J^{-1}\sum_{1\le j<J}\left|\sum_{d\asymp Y}e(jX/d^2)\right|.
$$
The second and third derivative bounds from the [elementary differencing argument](../cassidy_near_zero_20261229/ARITH.md#unconditional-cancellation-of-small-numerators) apply with parameter $G=jX/Y^2$, since each derivative of order $k$ has fixed sign and size $\asymp_k G/Y^k$. In $.45\le y\le .61$ take $J=\lfloor M^{.16}\rfloor$. The third derivative estimate $G^{1/6}Y^{1/2}+YG^{-1/6}$ applies since $1\ll G\ll Y^3$ and each term is $O(M^{.472})$. Also $Y/J\ll M^{.45}$. In $.61\le y\le .79$ take $J=\lfloor M^{(4y-2.05)/3}\rfloor$. The second derivative estimate $\sqrt G+Y/\sqrt G$ now gives
$$
 \ll Y/J+\sqrt{JX}/Y+Y^2/\sqrt{JX}\ll M^{.48}.
$$
The dyadic sums fit the stated exponent.

Let $c$ denote the array for the wholly squarefree restriction. Write $e=h_0 h w$, where $h_0$ takes all powers of primes through $L$, $h$ takes primes above $L$ of exponent exactly one in $e$, and $w$ is squarefull. Uniformly for $e\le4X$,
$$
 \sum_{d_i\le 2M}|c(\mathbf d,e)|D^{-3/4}
                            \le F^{o(1)} h^{-3/4}.
$$
Indeed the local coefficient for exponent one of a large physical prime needs at least one spectral occurrence. For prescribed positive exponent $b$ the remaining local absolute sum is at most $C_p^{b+1}$ after extracting that saving if $b=1$. This costs $F^{o(1)}$ since all these primes exceed $\log F$. At the small primes the physical coefficients multiply to at most the divisor count of $e$, and primes not dividing $e$ are handled by the spectral-only estimate above.

Apply the fixed-$n$ estimate inside (2) and write $N=en$ for the original physical label. Its weight after the factor $e^{-1/4}$ is bounded by $F^{o(1)}M^{1/4}|\widehat f_F(\sqrt{MN})|$. Outside $|N-X|\le M^{.526}$ it is negligible to every power by the radial bound. Inside, it is at most $M^{-.5125+o(1)}$. There are $F^{o(1)}$ choices for $e\mid N$.

* If $h\ge M^{.06}$ the factor $h^{-3/4}$ saves $M^{.045}$ on the whole interval.
* If $h_0\ge M^{.06}$, there are at most $F^{o(1)}$ possibilities for $h_0\le4X$ supported on primes through $L$. Indeed bound their number by $(4X)^\epsilon\prod_{\ell\le L}(1-\ell^{-\epsilon})^{-1}=F^{O(\epsilon)+o(1)}$ for every fixed $\epsilon>0$, taking primes in the product. Each choice permits $O(1+M^{.466})$ multiples.
* Otherwise $e>H$ gives $w\gg M^{.405}$. A squarefull $w$ contains a square $d^2$ with $d\ge w^{1/3}$ by taking half of each valuation rounded down. The interval bound applies.

Consequently the entire tail costs $\mathcal A_-^u M^{-.0225+o(1)}=o(W^p)$. This completes (5). The argument uses the actual single annulus and the physical prime powers. It gives no growth bound for a signed sum over the remaining factorizations.
