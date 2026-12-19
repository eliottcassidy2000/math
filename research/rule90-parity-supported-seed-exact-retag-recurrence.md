# Exact retag budgets for every finite Rule 90 seed on one parity class

The [single-spike retag benchmark](https://github.com/eliottcassidy2000/math/blob/9c65deccede9f62900aae8a086768e53257e3e2f/research/euler-gilbreath-spike-exact-retagging.md) extends to any finite binary seed supported on even sites (or, after translation, odd sites). This is a synthetic binary-tape result, not a prime-wall estimate.

Encode the even sites by a nonzero polynomial P(z) over F₂ in the compressed coordinate. The minimum number S_k of paid mark changes through production of row 2^(k+1) is exactly
`S_k = Σ_(0≤j<2^k) wt(P(z)(1+z)^j)`,
where wt is the number of nonzero coefficients. Each even row stays on a single parity by the identity (1+z)²=1+z² in the original coordinate. Every active site there has two unique children sharing a label, so one child must be retagged before the next comparison. The child pairs are disjoint; alternating two labels on each odd-row run realizes one edit per pair, without paying on even rows. This is the same universal lower/upper argument as for the spike and makes no assumption on distances between even sites.

More strongly, put d=deg P and let P*(z)=z^d P(1/z). For integer s≥1 let A_s and B_s be the formal power series P/(1+z)^s and P*/(1+z)^s over F₂. Define the fixed integer
`C = Σ_(s=1)^d Σ_(r=0)^(d−s) [z^r] A_s · [z^(d−s−r)] B_s`,
where the products and sums of the displayed bits are ordinary integers. For every k with 2^k>d,
`S_(k+1) = 3 S_k − 2 C.`
Consequently S_k−C grows by exactly a factor of three per rung after this cutoff.

Indeed put N=2^k. The second half of the next sum has rows Q_j+z^N Q_j, Q_j=P(1+z)^j for j<N. The two weights add except that every overlap cancels two entries. An overlap is possible only for j=N−s, 1≤s≤d, and is measured at indices r and N+r for 0≤r≤d−s. The low part of Q_j is the low part of P(1+z^N)/(1+z)^s. The high part, after reversal, is the low part of P*(1+z^N)/(1+z)^s, since the reversal of (1+z)^j is itself. Both inspected indices are below N; dropping z^N therefore gives exactly the two bits in C. Summing proves the recurrence.

For two spikes P=1+z^(2^a), the exact budget is 3^k+3^a when a≤k, and 2·3^k when a≥k. In fact P=(1+z)^(2^a), so the budget is the popcount weight on the interval [2^a,2^a+2^k). Once k≥a, shifting this interval adds twice the weight of its initial 2^a block above 2^k and removes that block once below it. The extra cost over a single spike is therefore a plateau rather than the cost of another independent spike.
