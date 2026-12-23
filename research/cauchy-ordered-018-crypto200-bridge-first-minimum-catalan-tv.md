# Ordered 18/223 — exact first-global-minimum law for a symmetric bridge

[000200 pinned README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000200-adaptive-coin-flipping-bound) scoped to its elementary random-walk illustration. This session concerns unconditional mathematical bridges with an imposed endpoint, not protocols, adversarial processes, or corruption bounds.

A bridge is a uniform word of m +1 steps and m -1 steps, S_0=S_(2m)=0. Let T be the first index in {0,...,2m−1} attaining the global minimum of the walk (include time zero, exclude the identical terminal time). Let C_j be the Catalan number binom(2j,j)/(j+1).

**Theorem.** Its distribution has the exact paired staircase
```
P(T=2s)=P(T=2s+1)=1/binom(2m,m) sum_(l=s+1)^m C_(l-1) C_(m-l)
                        (0<=s<m).
```
The mass decreases with s. In particular a random cyclic starting address does not give an exactly uniform first-minimum time, although Brownian bridge intuition suggests uniformity in the limit. The exact discrepancy has sharp asymptotic
```
TV(Law(T), uniform on {0,...,2m−1}) ~ 1/sqrt(π m).
```

Proof of the finite formula. Rotate a bridge at its first minimum to obtain a Dyck path. Conversely fix a Dyck path and rotate backwards by k steps. The resulting bridge has first minimum precisely at time k iff the last primitive excursion of the Dyck path (the final segment between successive returns to zero) has length strictly greater than k. Otherwise an earlier return to the minimum intervenes. The last primitive excursion of length 2l has C_(l−1) choices; the arbitrary preceding Dyck part has C_(m−l). This is a bijection for each fixed k, even for periodic words because the fixed rotation is invertible. Condition 2l>k proves the paired formula. At k=0 the sum is C_m, and summing over k gives binom(2m,m) as required.

Proof of the asymptotic. Write c_(m,l)=C_(l−1) C_(m−l)/C_m, so c_(m,l)=c_(m,m+1−l), and let F_m(s)=sum_(l>s)c_(m,l). The total variation is exactly
```
TV=(1/(m+1)) sum_(s=0)^(m−1) |F_m(s)−(m+1)/(2m)|.
```
By the Catalan asymptotic C_n~4^n/(sqrt(π)n^(3/2)), uniformly for l/m in compact subsets of (0,1),
```
m^(3/2)c_(m,l) → 1/(4 sqrt(π) [x(1−x)]^(3/2)), x=l/m.
```
Symmetry gives F_m(s)=1/2 plus the sum of c's from s+1 to the midpoint when s is left of midpoint (with half the central term if there is one), and the corresponding signed sum when it is right. Riemann sums on any compact interior interval show
```
sqrt(m)(F_m(floor(mx))−1/2)
   → (1/(4 sqrt(π))) integral_x^(1/2) [y(1−y)]^(−3/2) dy
   = (1−2x)/(2 sqrt(π) sqrt(x(1−x))).
```
For a rigorous endpoint bound the usual two-sided Catalan bounds give c_(m,l) <= C min(l,m+1−l)^(−3/2) for an absolute C. Summing from s+1 to the midpoint (or its reflected counterpart) yields
```
|F_m(s)−1/2| <= C'/sqrt(min(s+1,m−s+1)).
```
Thus the normalized Riemann sums are uniformly integrable at both endpoints: the total contributions from <=εm sites at either end are O(sqrt(ε)). The difference between the TV integrand centered at (m+1)/(2m) and at 1/2 has scaled contribution O(1/sqrt(m)). The limit of sqrt(m) TV therefore equals the integral of the absolute value of the displayed limiting function on (0,1). Since derivative sqrt(x(1−x))=(1−2x)/(2sqrt(x(1−x))), this integral is 1/sqrt(π), proving the constant.

Replay: exhaustive all 66,196 bridges of 2m<=18; all 90 individual timing counts agree. Exact Catalan arithmetic gives sqrt(m) TV approximately 0.4083459, 0.5143028, 0.5483881, 0.5571205 for m=10,100,1000,5000, approaching 0.56418958. These are finite illustrations, not the proof.

## Archive joins
- [September critical Collatz spine Dyck blocks](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda) identified the Catalan count at a separate critical slope. Our first-minimum law uses the strict inequality on the last excursion's length, showing concretely why a first encounter must retain its marked starting address. It gives no Collatz descent result.
- [Even carousel metric gate fibers](https://github.com/eliottcassidy2000/math/commit/f6bae3e291a093d9012d6f3f39612b6f0604369a) are products of marked Dyck intervals. Here a random cyclic root forgets the canonical gate, and the 1/sqrt(πm) term prices the resulting finite sampling difference. No transfer to all tournament fibers is asserted.
- [March Pochhammer, Wallis and Catalan fibers](https://github.com/eliottcassidy2000/math/commit/ac1292e697bbc45030b757821c31456e60733068) gives a 1/sqrt(πn) central-binomial fiber scale. The same constant here arises from integrating the two-ended Catalan convolution, a different random object.
- [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) distinguishes a first spill from a later shared address. For these bridges, merely locating any minimum is not the same statistic as T.
- Peer [scalar moment frontier](https://github.com/eliottcassidy2000/math/commit/18b7129e1d092a86d4018006b1d2f7b2b89b79f8) carefully distinguishes extremal moments from the full distribution. Here the entire first-contact histogram is known, including the leading TV correction that a mean or Brownian limit would conceal.

Pure walk enumeration and asymptotic analysis only.
