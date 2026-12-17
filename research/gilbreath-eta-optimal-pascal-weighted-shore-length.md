# The sharp weighted shore length for the binomial-centred eta comparison

There is a direct proof of the [5/2 logarithmic depth bound](https://github.com/eliottcassidy2000/math/blob/e2061d782fb2bf84e592d5a74bf4d89dc6588a0d/research/gilbreath-eta-binomial-centred-depth-density.md) that avoids shells and Cauchy–Schwarz over windows. It also identifies the coordinatewise least linear length bound for the positive comparison envelope.

For a window p_0,…,p_t with gaps g_i, fix m=floor(t/2) and use H=2p_m. Write w_i=binom(t−1,i). The [aligned parent bound](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) bounds the scaled signed comparison error by Σ_i w_i g_i |p_i+p_(i+1)−2p_m|. On each shore of p_m, index gaps from the centre outward. The absolute factor in the term for gap i is then exactly g_i+2Σ_(j closer)g_j. Along each shore the Pascal weights are nonincreasing outwards. Thus w_i≤sqrt(w_i w_j) for every closer j, and the entire bound is at most
```
L_left² + L_right²,   L_shore = Σ_(i on shore) sqrt(w_i) g_i.
```
This is coordinatewise optimal as a linear length squared majorant of that *positive envelope*: concentrate all gap mass arbitrarily nearly on any one slot to see that its linear coefficient cannot be below sqrt(w_i). It is not a claim that actual signed comparison errors attain the envelope.

A strict order failure needs comparison error ≥4X at a prime start in [X,2X]. It therefore needs L_left+L_right≥2sqrt(X). Every gap at any one index shift sums to at most 2X over the prime starts, by the prime number theorem for t=O(log X). Hence the number of bad starts at t is at most sqrt(X) Σ_i sqrt(w_i). Standard Stirling or the binomial-tail shell estimate gives Σ_i sqrt(w_i)=O(2^(t/2) t^(1/4)): binomial mass in each shell of index width O(2^j sqrt t) is O(2^t exp(−c4^j)), and Cauchy–Schwarz *within the index shell* sums its square roots. Summing this result over t≤d is geometric. This reproves simultaneous typical strict preservation up to log₂ X−(5/2+ε) log₂ log X.

The sharper deterministic gate uses actual prime gap lengths and costs one weighted linear pass, not actual folds. Going beyond it by merely shrinking its individual weights cannot work for unrestricted tapes. Improvements need information on signed cancellation, on prime gap arrangements, or a gate other than a uniform diagonal length majorant. The fixed leading wall at 2 is unaffected.
