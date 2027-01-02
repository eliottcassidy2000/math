# Local cancellation for the private-prime lists

**PROVED for the permanent allocation in [UNWEIGHTED](../cassidy_peaks_20261230/UNWEIGHTED.md#one-allocation-with-private-primes-even-across-scale-ranges).** The signed cross-color product has an integral bounded independently of the length of the radius interval. At high peaks the result also applies to much shorter intervals of the original discrete rows than the worst-case estimate for arbitrary disjoint sets. The pointwise bound is **OPEN**.

Use the parameters of that allocation. In each range $2^{L/2}<j\le2^L$, $L=2^l$, the lists $\mathcal L_i$ stay fixed. Put
$$
  W=(\log j)^9,\qquad \sigma(x)=\operatorname{sgn}\cos(2\pi x).
$$
Use either sign at the zeros in continuous time. We work almost surely, for all sufficiently large $j$, all colors simultaneously, and $2\le X\le16j^4$.

## An interval bound on continuous radius

Let $J$ be any finite interval of real radii. Each label $m\in(X/2,2X]$ may be active on its own subinterval $J_m\subset J$, common to the colors. Put
$$
  D_i(s)=\sum_{m\in\mathcal L_i\cap(X/2,2X]} [s\in J_m]\sigma(s\sqrt m).
$$
Then
$$
 \boxed{\ 
 \left|\int_J D_i(s)D_a(s)\,ds
      -[i=a]\sum_{m\in\mathcal L_i\cap(X/2,2X]} |J_m|\right|
           \ll \sqrt X W .\ }                                      \tag{1}
$$
In particular the normalized cross-color average is $O(W/|J|)$. One may work with a fixed set of labels, or use $X(s)=j^{12}/s^2$ and set $J_m=\{s\in J:X(s)<m\le2X(s)\}$ for positive radii. The bound holds for arbitrary subsets of the lists as well, taking empty active intervals. For any real periodic profile of period one, mean zero and total variation at most an absolute constant, the same estimate for the **off-diagonal** integral holds uniformly. For this version retain the actual same-label integral on the diagonal.

## Proof by inverse gaps

For distinct squarefree $m,n$ define
$$
  B(m,n)=\sum_{k,r\in\mathbb Z\setminus\{0\}}
                  \frac1{|kr|\cdot|k\sqrt m-r\sqrt n|}.
$$
There is no zero denominator. For any two profiles as above the absolute integral of their product **after integrating with sign** on $J_m\cap J_n$ is $O(B(m,n))$. Indeed their nonconstant Fourier coefficients are $O(1/|k|)$, and the integral of a single exponential is bounded by a constant times the inverse frequency. Apply this first to the Fejér means, then use bounded convergence. The following estimate controls the entire infinite series, with $\tau$ the divisor function and sums over distinct squarefree $m,n$:
$$
   \sum_{m,n\asymp U}\tau(m)\tau(n)B(m,n)
                   \ll U^{3/2}\log^5(2U)\qquad (U\ge1).              \tag{2}
$$
Here and below fixed absolute changes in band endpoints are permitted.

First, $\sum_{m\asymp U}\tau(m)^2\ll U\log^3(2U)$. Expand into pairs of divisors $a,b\ll U$, bound by $O(U/[a,b])$ multiples where $[a,b]$ is the least common multiple, and group by $\gcd(a,b)$. The remaining three harmonic sums give the bound.

Take dyadic $|k|\asymp P$, $|r|\asymp Q$. For noncomparable blocks, with ratio exceeding a sufficiently large fixed constant, the frequency gap is $\gg\max(P,Q)\sqrt U$. Their total contribution satisfies (2) by the divisor estimate and geometric summation. Otherwise put $Z=\max(P,Q)$. For $Z\le U^2$ use the distinct signed frequencies $k\sqrt m$, $r\sqrt n$ in the block. Their spacing is $\gg1/(Z\sqrt U)$ by squarefreeness and the integer squares of their absolute values. Thus all row and column sums of the reciprocal gaps off equal frequencies are $O(Z\sqrt U\log(2ZU))$. By Cauchy–Schwarz the contribution of this block is at most that bound times the two coefficient norms. Each norm is $O(Z^{-1/2}U^{1/2}\log^{3/2}(2U))$, using weights $\tau(m)/|k|$. Summing the $O(\log(2U))$ comparable block pairs proves this part.

For $Z>U^2$ first fix $m,n$. All $O(Z^2)$ differences $k\sqrt m-r\sqrt n$ in the block are distinct and separated from one another and zero by $\gg1/(Z\sqrt U)$. This follows by applying the same integer-square argument to differences of the harmonic indices, including the cases where one index difference vanishes. The contribution per label pair is $O(\sqrt U\log(2Z)/Z)$. Summing over $Z>U^2$ and label pairs gives the asserted bound. This completes (2).

The probabilistic step uses only a second-order inclusion bound. For $m,n\asymp X$, $m\ne n$, $g=\gcd(m,n)$, one has
$$
     \Pr(m\in\mathcal L_i,\ n\in\mathcal L_a)
               \ll \frac{\tau(m)\tau(n)}{X}\sqrt g.
$$
When $i\ne a$ the probability is zero for $g>1$. For equal colors a shared prime $p$ costs its inverse allocation probability $\sqrt p/\Lambda$ relative to the product of the individual probabilities. The two final label draws are independent. There is no assertion of higher independence. The unconditional marginals are at most $\tau(m)/\sqrt m$.

Writing $m=gu$, $n=gv$ gives $B(m,n)=B(u,v)/\sqrt g$. By (2) the expected sum of $B(m,n)$ over the indicated distinct labels in one pair of colors is at most
$$
 \frac{C}{X}\sum_{g\ll X}\tau(g)^2
      (X/g)^{3/2}\log^5(2X)
       \ll\sqrt X\log^5(2X).
$$
Use a fixed upper endpoint $cX$ in place of $X$ in (2) as necessary for small quotient bands. The series $\sum_g\tau(g)^2/g^{3/2}$ converges by the divisor estimate.

Within one permanent range use $O(L)$ dyadic bands of fixed enlarged width covering all $(X/2,2X]$. There are $O(L^2)$ ordered pairs of colors. By Markov the probability that any one sum exceeds $\sqrt X L^9$ is $O(L^{-4})$, so after the union bound the failure is $O(1/L)$, summable over $L=2^l$. Thus almost surely all sufficiently large ranges satisfy (1), simultaneously over all intervals and masks. The absolute majorant required no union bound over the locations, windows or profiles. This is the reason for using the same lists throughout a range.

## Transfer to the original integer rows

Take $H\ge j^7/16$, $X=j^{11}/H\ge2$, $T=\sqrt{jH}$, and $N$ contiguous admissible rows $h\in[H,2H)$. Write
$$
     R=NT/H,\qquad \Delta=T/H,\qquad
     \delta=\sqrt X\Delta=X^{-1/4}(X/T)^{5/6}.
$$
Here $R$ measures the length of the corresponding continuous radius window, and $T\ge X/64$. Use $D_i(h)$ in the discrete sense of [the unweighted test](../cassidy_peaks_20261230/UNWEIGHTED.md#the-question-in-integers). For $i\ne a$,
$$
 \boxed{\quad
 \frac1{N\sqrt X}\left|\sum_h D_i(h)D_a(h)\right|
   \ll X^{-1/8}+(X/T)^{5/6}+\sqrt{W/R}+W/R .
 \quad}                                                            \tag{3}
$$
For every color,
$$
               \frac1{N\sqrt X}\sum_h D_i(h)^2\ll1+W/R.            \tag{4}
$$
In particular a run of joint biases at least $\lambda\sqrt X$, for $\lambda$ above an absolute threshold, has length $O(HW/(T\lambda))$. At $T=X^{41/40}$ we have $H/T=X^{37/48}$. The average in (3) is power-saving already for $N\ge X^{37/48+\eta}$ at any fixed $\eta>0$.

For the proof, use the row cells $[\sqrt{jh},\sqrt{j(h+1)})$, of length $\asymp\Delta$, and give their union $J$ probability measure $2s\,ds/(Nj)$ so each cell has mass $1/N$. Its density is monotone and $O(1/R)$, so by partial summation (1) bounds the normalized continuous covariance by $O(W/R)$ off the diagonal. For each row use its own active labels throughout its cell. Each label is active on a contiguous interval, and the union of labels of each color has size $O(\sqrt X)$ by the two extreme row size bounds. Thus each normalized continuous sum $X^{-1/4}D_i(s)$ has second moment $O(1+W/R)$.

Replace $s$ by the left endpoint of its cell in each sign. A sign changes only if $s\sqrt m$ is within $O(\delta)$ of a jump modulo one. For large $X$ these neighborhoods have a periodic indicator $P$ of mean $O(\delta)$ and bounded variation. The squared normalized error has mean bounded by
$$
                 O\big(\sqrt X\delta^2+\delta+W/R\big).
$$
Indeed dominate the error by twice the sum of the indicators, separate their mean using the size bound, and apply (1)'s off-diagonal argument to the centered profile. On the diagonal the integral of $(P(s\sqrt m)-\overline P)^2$ over a label interval is $O(\delta |J_m|+1/\sqrt X)$ by periodicity. Bounded $X$ is immediate. Since $\sqrt X\delta^2=(X/T)^{5/3}$, Cauchy–Schwarz proves (3) and (4).

## Application to genuine peaks

The term $(X/T)^{5/6}$ decays on the rows witnessing power-sized peaks. Indeed the first-harmonic argument in [the sign test](../cassidy_peaks_20261230/INTEGER.md#isolating-the-first-harmonic) produces a row with $\sqrt{jh}\sim t$ and $X_h\asymp M$ up to fixed factors. A peak of height $V\ge t^\kappa$ obeys $V\ll_\epsilon t^\epsilon(t/M)^{1/2}$ by [the physical estimate](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs). For the subsequent Euler comparison take the maximum only over multiples of that row. The same comparison holds since all its shifts are multiples. The [prime selection estimate](../cassidy_peaks_20261230/ALIGNED.md#the-common-sampling-argument) likewise holds with the maximum over multiples at every individual row. This follows from the divisor expansion, with unchanged summable probabilities. Choose a maximizing multiple and then use the same rounding estimate. Multiplication by $d$ increases $\sqrt{jh}/X_h$ by $d^{3/2}$. Hence on these synchronized witnesses $T/X\ge V^2t^{-o(1)}$ up to constants. Also $X$ grows by a fixed power since the list sizes bound each normalized imbalance by $O(X^{1/4})$.

The covariance integral can still be large enough to accommodate an exceptional peak on the natural radius scale $X^{-1/2}$. Equation (1) loses the factor of the interval length as it approaches zero. Controlling those very short intervals remains unresolved.

## Eliminating the sampling term with centered increments

**PROVED strengthening.** Even at $T\asymp X$, where the unsigned jump argument in (3) loses a constant, there is cancellation. For $R\ge W$, uniformly on the original integer grid,
$$
 \boxed{\quad
 \frac1{N\sqrt X}\left|\sum_h D_i(h)D_a(h)\right|
 \ll X^{-1/8}\log(2X) + (W/R)^{1/3}
                    \qquad (i\ne a).\quad}                          \tag{5}
$$
This includes any replacement of the sampling radius on a cell by another radius within $O(\Delta)$ of that cell, holding the labels fixed. For instance at $T\asymp X$ there is power cancellation on $N\ge X^{3/4+\eta}$ rows for any fixed $\eta>0$.

The key is that for a **constant** shift $\tau$ the periodic increment $\sigma(x+\tau\sqrt m)-\sigma(x)$ has mean zero for every $m$. Its profile can depend on $m$. The proof by absolute inverse gaps above still works because it uses only the uniform bound on Fourier coefficients for each separate label. Applied to a difference between two shifts $\tau,\tau'$ with $|\tau-\tau'|\ll\Delta/B$ it gives
$$
 \left\|X^{-1/4}\sum_m [s\in J_m]
  \left(\sigma((s+\tau)\sqrt m)-\sigma((s+\tau')\sqrt m)\right)
       \right\|_2^2 \ll \delta/B+W/R .                              \tag{6}
$$
Use one list at a time and the same radius probability measure as above. On the diagonal the difference is supported on arcs of length $O(\delta/B)$ modulo one, so its mean square on a label interval has integrated bound $O((\delta/B)|J_m|+1/\sqrt X)$ before normalization.

The shift actually used may depend arbitrarily on $s$, but it is common to all active labels at that $s$. Cover the possible shifts by $[-C\Delta,C\Delta]$. Approximate each by the nearest multiple of $C\Delta/2^r$ for $0\le r\le b$. Start with shift zero. At level $r$ there are $O(2^r)$ possible increments from the previous approximation, differing by $O(\Delta/2^r)$. Bound the square of the selected increment pointwise by the sum of the squares for all possible increments. Equation (6) therefore bounds its norm by $O(\sqrt\delta+\sqrt{2^rW/R})$. By the triangle inequality the combined norm through level $b$ is
$$
       O\big((1+b)\sqrt\delta+\sqrt{2^bW/R}\big).
$$

Put $B=2^b$. To allow the residual shift use indicators of $O(\delta/B)$ neighborhoods of the jumps at each of the $O(B)$ terminal shifts. Their constant part, for **any selected shift**, has normalized size $O(X^{1/4}\delta/B)=O(1/B)$ since $T\gg X$. Charge it once before summing squares. Each centered part has squared norm $O(\delta/B+W/R)$ as in (6), by bounded variation and the same diagonal estimate. Thus the last step costs $O(1/B+\sqrt\delta+\sqrt{BW/R})$ in norm. Taking $B$ dyadic comparable to $\min(X,(R/W)^{1/3})$ and using $\delta\ll X^{-1/4}$ proves a bound $O(X^{-1/8}\log(2X)+(W/R)^{1/3})$ on the norm of the entire sampling error. The continuous sums have bounded normalized second moments when $R\ge W$, so (1) and Cauchy–Schwarz give (5).
