# Deep upper tail for higher-full overlap: a piecewise linear price

This extends the [interior large-deviation law](./gauss-erdos-higher-full-conversion-large-deviations.md) past its upper edge and interpolates toward [Shannon's exact endpoint atoms](./erdos-higher-full-exact-extreme-atom-laws.md). Let r≥3 be fixed. For p<k set m_p=ceil(k/p), and define the upper edge after adding back the deterministic deep counts:
```
U_(k,r) = Σ_(p<k) log p [m_p 1[m_p≥r] + Σ_(j=2)^(r−1) floor(k/p^j) − (r−1) floor(k/p^r)].
```
The floor baseline is essential: the small primes can contribute a linear deterministic term.

Let the prime register be uniform modulo ∏_(p<k)p^r. For 0<a<A_r, with A_r=(r−2)+Σ_(j=1)^(r−2)1/j, the exact rate is
```
lim_(k→∞) k^(−1) log P(log R_(k,r) ≥ U_(k,r) + ak) = −J_r(a).
```
Here J_r is the convex polygonal cost obtained by buying the following gain segments in order:
* for m=r−1,r−2,…,2, buy up to r/[m(m−1)] units of gain at cost (r−m)/r per unit;
* buy any remaining gain at cost one per unit, up to total gain A_r.

For example at r=3 the first 3/2 units cost one third per unit, and the final 1/2 costs one per unit. Thus J_3(a)=a/3 for 0≤a≤3/2 and J_3(a)=a−1 for 3/2≤a≤2. The endpoint value J_r(A_r)=r−2 agrees with the exact maximizing atom's leading rate. The result also transfers with relative error o(1) to any length-H interval when k≤(1/r−ε)log H by full CRT laps. This concerns the conversion factor only.

Proof. At p≥ε₀ k, for large k there is at most one site with valuation ≥2. The number M of multiples is at most m_p. A hit of exact valuation j+1 with 1≤j≤r−2 costs probability ≪_ε₀ p^(−j), and when M=m_p the maximal new exponent is
```
(m_p+j) 1[m_p+j≥r] − m_p 1[m_p≥r]
```
above the proxy. A hit of valuation ≥r cannot improve on this tradeoff: it costs at least r−1 p-adic digits; removing it from the individual part leaves at most m_p−1 low-valuation hits. If m_p≥r this does not improve the proxy, and otherwise its (m_p−1) gain is less than r at strictly greater digit cost than the first eligible j=r−m_p. For an upper bound the exact M may be replaced by m_p, since these exponents are nondecreasing in M. For m_p≥r, buy each extra digit for one gain. For 2≤m_p<r first spend r−m_p digits to gain r, and then each extra digit buys one. This is a convex envelope with just the advertised ordered slopes. The band m_p=m has total normalized log weight tending to 1/[m(m−1)]; every band has post-activation capacity through j=r−2. Summing gives the stated A_r and polygon.

For p≤ε₀k choose ε₀<1/(2r). Their M is already ≥r, and the exact contribution differs from its term in U_(k,r) by O_r(log p): each low-level count is a floor or ceiling. Hence they change the displacement by O_r(ε₀ k). For the other primes, the number of choices of local depth labels is exp(O_r(k/log k)); each plan costs at most exp(−Σ j log p +o(k)). The band envelope now gives the upper bound, taking ε₀→0. For the lower bound discard small primes and the subintervals on which the top first-digit phase has probability below δ. The discarded log weight tends to zero relative to k as ε₀,δ→0; for fixed ε₀ there are only finitely many prime bands with such phase singularities. On the remainder force the top first-digit phase, with total cost exp(−o(k)). For each purchased depth choose a subset of primes in the indicated bands to approximate the desired log weight; individual weights are O(log k). Given the chosen first digit, the desired exact valuation j+1 costs exactly M p^(−j)(1−1/p), since the possible target sites have distinct second digits. At unmarked primes forbid any square hit, negligible on the speed-k scale. Buy a displacement slightly larger than a to cover the discarded marks. This gives the matching lower bound by continuity. Finally, the total cost at full gain is r−2 because every band then buys j=r−2.

Archive moves: the exact local valuation gauge determines the depth cost, the Pell allocation simplex suggests spending a common budget across named bands, and the two-regime Gilbreath clock warns that a far tail may live on a different exponential scale.