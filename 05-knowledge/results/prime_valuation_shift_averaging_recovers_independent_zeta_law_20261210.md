# Averaging translated address collisions recovers the independent zeta law

December 10, 2026. For a fixed tuple of shifts, the matched address is a divisor of the tuple's difference gcd, as in the [exact finite-prime decomposition](prime_valuation_multishift_collision_singular_series_address_20261210.md). Yet a mixture over shifts recovers exactly the independent infinite-support address law. The bridge is a divisor-counting factor \(D^{-(k-1)}\) multiplying the local cost \(1/D\); the singular series averages to 1 in each reduced tuple.

Fix \(k\ge2\). Choose an ordered tuple of distinct offsets \(\mathbf h=(h_1,\ldots,h_k)\) uniformly in \(\{1,\ldots,X\}\). Fix \(X\), take natural density in the translation parameter \(m\), then take the valuation cutoff \(N\to\infty\) with the standard \((\log N)^k\) normalization. Finally send \(X\to\infty\). The average normalized agreement mass with common address \(D\) tends to
\[
 e^{-k\gamma}D^{-k}\quad(D=1,2,\ldots),
\]
and the average total normalized agreement mass tends to \(e^{-k\gamma}\zeta(k)\). Consequently the shared address under the **collision-weighted** mixture of tuples has limiting law \(D^{-k}/\zeta(k)\), in total variation on positive integers. This is not the same experiment as uniformly drawing an admissible tuple first and renormalizing its address distribution separately.

## Separate the cost, alignment, and prime correlations

The \(D\)-address can occur only when all \(h_i\) are equal modulo \(D\), not necessarily all zero. Write each aligned \(h_i=r+D b_i\) with its common residue representative \(1\le r\le D\). Shifting and dividing the translation by \(D\) then leaves the reduced tuple \(\mathbf b\), and the preceding exact formula gives limiting normalized mass \(e^{-k\gamma}\mathfrak S(\mathbf b)/D\). Thus for \(D\le X\), the averaged mass is
\[
 M_X(D)=\frac{e^{-k\gamma}}{D(X)_k}
        \sum_{r=1}^D\;
        \sum_{\substack{b_1,\ldots,b_k\in I_{X,D,r}\\\text{distinct}}}
        \mathfrak S(\{b_1,\ldots,b_k\}),
\]
where \(I_{X,D,r}\) is a consecutive integer interval of size \(\lfloor X/D\rfloor\) or \(\lceil X/D\rceil\), and \(M_X(D)=0\) for \(D>X\). By translation invariance and [Gallagher's singular-series mean theorem](https://www.cambridge.org/core/journals/mathematika/article/on-the-distribution-of-primes-in-short-intervals/DCE557AC8750333E68426FCEEC11858C) the inner sum is asymptotic to \(|I_{X,D,r}|^k\) as its length grows, and always bounded by \(C_k|I_{X,D,r}|^k\) including short intervals by increasing \(C_k\). For fixed \(D\), this yields the claimed \(D^{-k}\). In addition for all \(D\le X\) and \(X\ge 2k\),
\[
 M_X(D)\le C'_k D^{-k},
\]
using \(|I_{X,D,r}|\le 2X/D\) and \((X)_k\gg_k X^k\). Summability supplies convergence of the total mass and of the normalized probability vectors in total variation. The calculation explicitly locates the effect of the ordinary singular series: it redistributes the weight of individual tuples without changing the average weight within a fixed alignment register.

In particular the independent law is not a pointwise approximation to a fixed shift law. For example each pair from \(\{0,2,4\}\) has positive finite-cutoff collision mass, whereas the triple mass is exactly zero once prime 3 is observed (its children are all occupied). Averaging over the shifts restores the independent law only after keeping those local bans inside the weights.
