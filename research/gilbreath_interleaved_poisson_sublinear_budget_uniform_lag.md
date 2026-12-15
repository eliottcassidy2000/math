# Uniform Poisson error for arbitrary lane lag and sublinear erasures

Interleave r independent fair stationary two-state Markov chains with common stay probability a in [eta,1−eta]. Consider tests with distinct increasing starts and nondecreasing lengths k_i≥K. An anchor A_i is a marked predecessor followed by a test with at most e marks. Put mu=sum P(A_i). Uniformly in r and a, for e/K sufficiently small,
```
d_TV(Law(sum 1_Ai), Poisson(mu)) ≤ C_eta mu [e/K + exp(−c_eta K)].
```
Thus the [arbitrary-lag square-root intensity](https://github.com/eliottcassidy2000/math/blob/a1241d40623ec47676134f552826ed8a9c7df536/research/gilbreath-interleaved-anchor-square-root-arbitrary-lag.md) can locate the critical window, but the exact mean suffices for the limit throughout e=o(K).

## Overlap without paying a square root

In any test support, fixing any one output bit changes at most two factors in its named lane. Consequently the ratio of probabilities of two words differing in one bit is between B^{-1} and B, with B=((1−eta)/eta)^2. Conditional on the preceding 1 and at most e marks, exchange a given mark with one of at least k−e zeros; a resulting word has at most e reverse choices. Uniformly even with other sites named as marked, one more named site has mark probability at most u=B²e/(k−e). Sequential exposure therefore bounds the exponential moment of the mark count on d specified positions by (1+u(exp(t)−1))^d. Comparing adjacent total counts by one flip bounds the spare budget S=e−count by a geometric tail with ratio at most Be/(k−e+1). This gives a bounded fixed-t exponential moment for S when e/k is small. Both calculations still hold if one *additional* prescribed site is already marked: do not move it during the exchange.

For a physically overlapping later test displaced by d≥1, its predecessor must be marked inside the earlier test. This costs at most u. The new tail has length at least d, and passes only if its marks are at most S plus the removed marks M. Conditional on the entire physical past through the earlier endpoint, stepwise chance of the next 1 is at least eta. Its negative exponential moment is therefore at most gamma^d for a fixed gamma<1. After conditioning on the marked predecessor use the preceding moment bounds for S and M (Cauchy–Schwarz combines these moments, rather than applying it to the predecessor indicator). Hence
```
P(A_later | A_earlier) ≤ C u [gamma exp(C u)]^d.
```
Sum over the distinct later starts to obtain O(e/K) per earlier anchor. At e=0 the overlap term vanishes.

## Neighbor sets use lane time

Use the [lane-wise neighborhood](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-cap-three-poisson-with-growing-interleaved-lag.md) around each support enlarged by its predecessor, with buffer k_i in each named lane. For an earlier length k and later length h≥k, there are O((h+1)(k+h+1)) possible starts at fixed h in either buffer: around each of O(h+1) multiples of r an interval of length O(k+h+1) contains the possible shifts. For physically disjoint supports, the conditional later-event probability is at most exp(−c h) by the same negative exponential moment and e/h small; this also bounds its unconditional probability. Summing over h, the product and the disjoint joint terms in the [Arratia–Goldstein–Gordon bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf) are O(mu exp(−cK)). The overlapping joint term was handled above.

For the distant conditional term expose only the exterior in each relevant lane beyond its k_i-step buffer. A supported lane is a contiguous segment; its conditional bridge law differs pointwise from its stationary law by relative O((1−2eta)^k_i), uniformly in the bridge endpoints. At most k_i+1 independent lanes meet the support, so the combined relative error is O(exp(−c k_i)). Far indicators are measurable in that exterior. Summing all three terms gives the displayed total-variation estimate. For consecutive starts, a first deficiency other than at the boundary must have a marked predecessor, as a preceding zero would imply deficiency of the preceding no-longer test. Consequently the no-deficiency probability equals exp(−mu) up to the same bound and an exponentially small boundary term.

The finite-energy and named-lane mixing assumptions are model hypotheses, not claims about actual prime gaps.
