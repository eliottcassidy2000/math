# A smaller maximum for the common oscillation parameter

**PROVED with the cited inputs.** The [synchronized product test](../../../research/torus-hardy-synchronized.md#a-single-growing-order-is-enough) measures $F=t\sqrt M$. The cap maximum exponent there can be lowered from $27/262$ to
$$
                      \boxed{\ \gamma=189/1861=0.1015583019\ldots\ }.
$$
This is a bound in the cap coordinate. Hardy's radius exponent remains **OPEN**. The improvement combines a long-variable estimate available for the true coefficients with a complementary upper bound on the same disk.

## The longer divisor variable

Take $1/2\le M\ll t$, $t\ge1$, $F=t\sqrt M$. Put $g=r_2/4$ and use $e(x)=\exp(2\pi i x)$. For a smooth disk band $S_M(t)$ as in [MIXED](../cassidy_concentration_20261229/MIXED.md), or the sharp band
$$
       U_M(t)=M^{-1/4}\sum_{M<m\le2M}g(m)m^{-1/2}e(t\sqrt m),
$$
one has for every $\epsilon>0$
$$
    |S_M(t)|+|U_M(t)|\ll_\epsilon (2F)^\epsilon
         \min\{ M^{1/4},\ F^{1/30}M^{3/20}+M^{7/30}+F^{-1/90}M^{1/4},\ t^{27/208} \}.       \tag{1}
$$
Constants may depend on the fixed comparability in $M\ll t$ and the cutoff. Bounded bands are immediate. For the middle bound expand $g(m)=\sum_{ab=m}\chi_{-4}(a)$. Split the hyperbola by $a\le b$ and $a>b$. In either part fix the shorter factor $d\le\sqrt{2M}$ and split the longer one into $O(1)$ dyadic intervals of length parameter $N\asymp M/d\gg\sqrt M$. The phase is $t\sqrt{dn}$. If the character is on $n$, expand it as $\sin(\pi n/2)$, adding a linear term to the phase. Derivatives of all orders $k\ge3$ still have magnitude comparable to $F N^{-k}$ with constants depending only on $k$. For large $M$ one has $F\gg M^{3/2}$, so a fixed multiple of $F$ dominates the length.

Use [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493#page=3) at order 6, conjugating if needed to make the sixth derivative positive. The derivative parameter is $\lambda\asymp F N^{-6}$. On every subinterval one gets
$$
    \ll_\epsilon N^{1+\epsilon}
       (\lambda^{1/30}+N^{-1/30}+N^{-1/15}\lambda^{-1/90})
    \ll_\epsilon N^{1+\epsilon}
       (F^{1/30}N^{-1/5}+N^{-1/30}+F^{-1/90}).
$$
Indeed for subintervals shorter than $N$ each length power **before** substituting $\lambda$ is positive, so we can use the upper length throughout. Use partial summation for the band weights, bounded in supremum and total variation by $O(M^{-3/4})$ on each interval. Substitute $N\gg\sqrt M$ in the decreasing terms. Summing $N\ll M/d$ over $d$ now gives the three middle powers in (1). This step uses the actual divisor structure. Separate sums on selected primes need not have it.

The first bound is immediate. The last is [Huxley's radius estimate](https://doi.org/10.1112/S0024611503014485) transferred to smooth bands by [disk convolution](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs), as in [the earlier cap estimate](../../../research/torus-hardy-synchronized.md#an-unconditional-bound-on-the-cap). Use the [sharp multiplier](../cassidy_peaks_20261230/MOMENT.md#a-variable-sharp-cutoff) with $u^{1/2}/4$ in place of $u^{3/2}/4$ at equal widths, to allow $U_M$. The logarithmic kernel norm is absorbed in epsilon. Bands at or a fixed multiple above $t$ are also covered by the [short-radius bound](../cassidy_near_zero_20261229/TENT.md#physical-normalization).

## What a near extremum would require

At fixed $F$, the three middle powers in (1) increase in $M$ while the last one is $F^{27/208}M^{-27/416}$. The largest of the three meets that last power at
$$
         M=F^{810/1861},\qquad t=F^{1456/1861},\qquad
         \text{common size}=F^\gamma .
$$
Indeed $M^{7/30}$ dominates the other two powers whenever $M^{3/2}\le F\le M^{5/2}$, which holds with power margins at this crossing. Thus on $F\le X$ the maximum of either band is $\ll_\epsilon X^{\gamma+\epsilon}$. If either band reaches $X^{\gamma-o(1)}$, then $F=X^{1-o(1)}$ and both coordinates have exactly the displayed exponents up to $o(1)$.

There is a further arithmetic restriction on such saturation. For any fixed $\eta>0$, discard the terms in the hyperbola decomposition with larger factor $n>M^{1/2+\eta}$. Their signed sum satisfies the middle estimate of (1) with its three powers multiplied respectively by $M^{-\eta/5}$, $M^{-\eta/30}$ and 1, using the stronger bound on $N$ for those subintervals. The unchanged term $F^{-1/90}M^{1/4}$ is already smaller by a power near the crossing. Here one uses just the middle estimate on these discarded terms, without asserting the disk estimate for a subcollection. Thus a near extremum at the displayed exponent has to come from $a,b=M^{1/2+o(1)}$ in the signed divisor sum. The discarded terms include all factorizations of prime labels as well as unbalanced factorizations of composites. The estimate does not separate these two portions.

For $p_0=262/27$ the [proved cap moment](../../../research/torus-hardy-synchronized.md#an-unconditional-bound-on-the-cap) and the new maximum give for every fixed real $p\ge2$
$$
       E_p(S,X)\ll_{p,\epsilon}X^{1+\gamma(p-p_0)_++\epsilon}.
$$
The order-$p_0$ input itself has not improved. The excess at $p=10$ is now $56/1861=0.03009134\ldots$, above the allowance $2(1-\rho)$. For the growing-order product $I_r$ of the [synchronized test](../../../research/torus-hardy-synchronized.md#a-single-growing-order-is-enough) the limsup of $\log(1+|I_r|)/(r\log X)$ is at most $\gamma$. Indeed the common rough squarefree sum costs $X^{o(1)}$ times the smooth cap supremum by its Euler comparison. The volume is $O(X\log X)$ and the relative product error in that test tends to zero. This uses no fixed-order estimate with $p$ growing. The required limsup for Hardy is zero.

**FINITE-EXACT.** Run `python3 -B capbits.py | diff -u capbits.out -` here. The [checker](capbits.py) verifies the rational crossover exponents in this note and [the two binary readings](BITS.md), together with the shifted floor formula at $1\le k\le1024$ for every shift numerator at dyadic denominators through 128. The [output](capbits.out) concerns the arithmetic of the proof, without simulating large disk peaks.
