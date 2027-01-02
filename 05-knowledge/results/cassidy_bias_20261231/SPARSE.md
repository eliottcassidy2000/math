# Close pairs cannot supply a synchronized smooth peak

**PROVED almost surely.** Use exactly the [permanent private-prime lists](../cassidy_peaks_20261230/UNWEIGHTED.md#one-allocation-with-private-primes-even-across-scale-ranges) including their final independent label selection. In the range with upper endpoint $P=2^L$ use the prime threshold $Y=16L^4/l^8$ there. For $M\ge2$ define the smooth sums
$$
 U_i(t)=\sum_{m\in\mathcal L_i}\phi(m/M)m^{-1/4}e(t\sqrt m),
 \qquad
 U(t)=\sum_m f_Y(m)\phi(m/M)m^{-3/4}e(t\sqrt m).
$$
Here $f_Y(m)=2^{\omega(m)}$ on squarefree products of split primes exceeding $Y$, including 1, and zero elsewhere. The cutoff vanishes at $1/2$ so the unit does not contribute. Then $\mathbb E U_i=U$.

For all sufficiently large ranges, all $M,t$ with $M\le t\le M^{209/200}$ and $t\sqrt M\le P$, every list satisfies
$$
 \int_{t-M^{-3/32}}^{t+M^{-3/32}}|U_i(s)|^2 ds
           \le M^{-3/32} P^{o(1)}.                                  \tag{1}
$$
For any two distinct lists the portion of $U_i(t)\overline{U_j(t)}$ with
$$
                   |vm-un|\le M^{19/32}                             \tag{2}
$$
has absolute value at most $P^{o(1)}$, simultaneously over $1\le u,v\le 4M$. This bounds the absolute value **after** summing the phases of all the indicated pairs. It holds for each strip, and therefore for any subpower-sized disjoint collection. In particular $u=v=1$ costs only a subpower. The labels of a cross product have no shared primes.

If $|U(t)|\ge P^\eta$ for fixed $\eta>0$ and this is within a constant factor of its maximum over integer dilations $(M/d,\sqrt d\,t)$, then simultaneously for every pair of colors
$$
 \sum_{\substack{m\in\mathcal L_i,\ n\in\mathcal L_j\\ |m-n|>M^{19/32}}}
 \frac{\phi(m/M)\phi(n/M)e(t(\sqrt m-\sqrt n))}{(mn)^{1/4}}
                            =(1+o(1))|U(t)|^2 .                      \tag{3}
$$
A similar deletion works for any one ratio strip. Thus the surviving pairs must carry the common bias even after removing all frequencies within a constant times $M^{3/32}$ of one another, for a sufficiently small constant. The exact cutoff in (3) is on squared labels. The record condition is on the rough sum, and the stated time range is essential to this proof.

## Three Hilbert space estimates

Use either of the two Hilbert norms in [the strip calculation](STRIPS.md), taking the vector attached to a label to be $e(v\theta m)$ for the Dirichlet norm or $e(s\sqrt m)$ for the short-radius norm in the radius displacement $s$. We prove a $P^{o(1)}$ norm bound for the vector sum in either case. The third norm, ordinary complex absolute value, is used separately for alignment.

Before random selection, impose $D\mid m$ on $U$ where $D$ is squarefree and supported on eligible primes. Denote this vector sum by $U[D]$. Then
$$
                    \|U[D]\|\le P^{o(1)}8^{\omega(D)}D^{-3/4}.        \tag{4}
$$
Indeed the local Dirichlet multipliers relative to $g=r_2/4$ at eligible primes are $1-3z^2+2z^3$ ordinarily and $2z(1-z)^2$ at a prime forced by $D$. The absolute sum of the latter at $p^{-3/4}$ is at most $8p^{-3/4}$. Inert primes cost a convergent product. The deleted small primes contribute at most $\exp(O(Y^{1/4}))=P^{o(1)}$. Apply the bound for each dilation [in (3) and (6)](STRIPS.md#an-actual-short-interval-in-radius) and the triangle inequality. No dilation of the time range hypothesis is needed.

For a fixed list, let $I_p$ be the indicator of allocation to it, $a_p=\sqrt p/\Lambda$, $\Lambda=L l^6$. First multiply every coefficient in $U$ by $\prod_{p\mid m}a_p I_p$. This gives the conditional expected vector after the prime draws, since the remaining label probability is $(2/\Lambda)^{\omega(m)}$. Its expected squared weights for our next step are handled below.

Subtract the original vector and expand using $Z_p=a_p I_p-1$. This gives $\sum_{D>1} U[D]\prod_{p\mid D}Z_p$. For even $r=2L$, expand the $r$th power of the norm as $r/2$ inner products. The expectation vanishes for a prime occurring only once. Bound every inner product by the two norms in (4). Exactly as in [the centered expansion](../cassidy_peaks_20261230/ALIGNED.md#the-common-sampling-argument), the resulting expectation is at most
$$
 P^{o(r)}\prod_{Y<p\le 2P}
 \left(1+2\sum_{b=2}^r\binom rb(8p^{-3/4})^b a_p^{b-1}\right)
                          =P^{o(r)} .
$$
The product is over eligible primes. Indeed $8r p^{-3/4}a_p=o(1)$ uniformly and its logarithm is $O(r^2\log\log(3P)/\Lambda)$. Markov therefore gives a subpower bound simultaneously at any polynomial number of tests, by using each fixed positive exponent and intersecting the probability-one conclusions.

For the last independent draws the conditional sum of label probabilities on $[M/2,2M]$ is $O(\sqrt M)$ uniformly, almost surely eventually. This follows by the very same [nonnegative estimate (3)](../cassidy_peaks_20261230/UNWEIGHTED.md#simultaneous-control-of-sampling-and-rounding) on dyadic intervals through $2P$, since their number is $O(L)$, the starting normalized count is bounded, and $Y<P^{o(1)}$ up to constant factors. The same assertion holds for actual counts by the Bernoulli bound there. Each individual vector has norm at most $O(M^{-1/4}\sqrt{\log(2M)})$ including its scalar weight. For fixed even $k$, expand the $k$th power of the norm of the centered rounding error. Every surviving label occurs at least twice, and its centered absolute moment costs at most twice its conditional inclusion probability. The sum is
$$
             \ll_k M^{-k/4}\log^{k/2}(2M)
                           \sum_{b\le k/2}(\sqrt M)^b
             \ll_k \log^{k/2}(2M).
$$
For each desired exponent choose $k$ sufficiently large, then use Markov and a union bound over all tests with a summable failure probability. For the conditional argument take the expectation of the bound on the good prime event and add its summable failure probability. This proves the same subpower bound after rounding.

These estimates apply on a polynomial-sized grid in $t,M$ and for all integer $v$ in the stated range. For extension one may fix the kernel order on each piece of $M$ where $\lfloor M^{19/32}\rfloor$ is constant and take one admissible point per occupied square of side $P^{-12}$ on each piece. For the radius integral put $s=M^{-3/32}x$ in the Hilbert norm. Differentiating the sums with respect to $t,M$ now costs at most $O(P^4)$ in norm by termwise absolute bounds, using $|m|\le 2P$ on the support and the finite second moment of the radius weight. The Dirichlet kernel at fixed order costs only a logarithm in mass. This gives the continuous claims. Cauchy and the exact Dirichlet integral imposing (2) prove the strip assertion, and the radius weight majorizes the interval in (1).

Finally in the scalar norm the local Euler quotient $2z/(1+2z)$ bounds the restricted sums by the maximum over dilations times $\prod_{p\mid D}5p^{-3/4}$. Insert the additional factor $l^2$ per occurrence and divide by $l^{2r}$ as in the [alignment proof](../cassidy_peaks_20261230/ALIGNED.md#the-common-sampling-argument). This works for the same selections and grid. The rounding error is subpower as above. The scalar discrepancy is bounded by $O(1/l)$ times the local maximum plus $P^{o(1)}$. This proves (3).

**Limit.** Restricting to disjoint prime supports can move a full-disk peak to a different dilation. At the new location the ratio $t/M$ increases by $d^{3/2}$. One cannot presume that every such peak stays in the range of (1). The [full-disk short interval bound](STRIPS.md#an-actual-short-interval-in-radius) does apply before any restriction in that range.
