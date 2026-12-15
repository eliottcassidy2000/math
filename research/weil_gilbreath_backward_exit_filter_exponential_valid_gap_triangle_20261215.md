# Backward exit filters can grow exponentially on a genuine gap triangle

The [actual-prime exit quotient recurrence](https://github.com/eliottcassidy2000/math/blob/acb8b6944fa6e189c53f21b179f3dd4337ae7d1c/research/gilbreath_actual_prime_exit_quotient_and_exact_survival_20261215.md) and [forward ordered-interval decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797297798971179) keep a real exit compared to its own inner drivers. A forward fold creates at most one new interval in its signed quotient code. Backward reconstruction does **not** have that guarantee, even if the drivers have to come from one legitimate triangle of positive half-gaps and all exits are below the core cap. This is a synthetic gap-triangle obstruction, not an occurrence theorem for consecutive primes.

Take a modulus M≥3 and 0<r<M with 2r≠M. Use t≥3 folds, normalized drivers c_j=D·3^(t−1−j) for 0≤j<t, with integer D≥2. The actual fold is x↦|x−M c_j|. Fix terminal value r. Reverse the drivers from their smallest back to their largest. Every inverse step has both choices x=M c_j±y, since the largest y already produced is at most r+MΣ_(i>j)c_i < M c_j. Both choices are positive. There are no coincidences: all outputs have the form
```
M(c_0 + Σ_(1≤i<t) σ_i c_i) + τ r,   σ_i,τ∈{−1,+1},
```
with independent signs (successive inverse branch signs can be recovered from their cumulative products). From largest differing c_i, the separation between two coefficient sums exceeds 2r/M; the smallest possible such discrepancy is at least 2D. Thus there are exactly 2^t incoming values.

In the signed quotient coordinate x=|Mk+r|, half lie on each rail according to τ. On a single rail, their k labels differ by at least 2D. The two rails are separated from zero because the leading driver exceeds the total remaining toll. Consequently the set has exactly 2^t singleton components as a union of integer intervals of k, not just that many different comparison words. Exactly the same disjoint branching applies if the only permitted terminal value in its fixed residue rails is r (for instance choose r<M/2 and terminal cap r).

## The feed list is realized by an absolute-difference triangle

Looking left to right from the core edge adjoining the exit **into** the core, set the t normalized half-gaps
```
g_i = Σ_(0≤j≤i) binom(i,j)c_j = D·3^(t−1)·(4/3)^i,  0≤i<t.
```
They are positive integers. Pascal's identity gives the forward differences of the Newton coefficients: the left-edge j-th ordinary difference is c_j, and all differences across every row are nonnegative. Equivalently the geometric expression gives Δ^j g_i=(1/3)^j g_i≥0. Therefore ordinary differences and absolute differences agree on the full core, and its adjacent edge is precisely the prescribed feed list, with the order oriented toward the exit. The absolute half-gap cap is C=M D 4^(t−1).

The largest inverse exit is less than (3/2)M D 3^(t−1)+r, and for t≥3 and D≥2 it is below C (at t=3 the slack before r is already (5/2)MD). Since each driver is ≤C, every forward iterate also stays below C. So the exponential backward complexity is not caused by passing through the easy above-cap survival range.

This separates a compact forward test on a supplied arithmetic range from inverting the endpoint without such a range. Backward representations can still use the signed-sum formula rather than listing all intervals. The [fixed actual-prime feed swap](https://github.com/eliottcassidy2000/math/blob/8c4e967f405f320542c53c32b7d7732c995bb7f7/research/gilbreath_real_prime_exit_feed_swap_commutator_20261215.md) tests order on genuine primes; the [consecutive replacement rank test](https://github.com/eliottcassidy2000/math/blob/acd827e458be4bcc7c09afa4d09859b962d456ce/research/weil_gilbreath_consecutive_prime_replacements_rank_translations_20261215.md) explains why that arithmetic constraint is stronger than prescribing a valid triangle. The [two-clock archive](https://github.com/eliottcassidy2000/math/blob/2ffc27a9a205a8d095b782b58665c4ce338eac0c/05-knowledge/results/source_address_two_clocks_20261004.md) similarly distinguishes a finite forward encoding from a source address. None of these tests rules out an actual prime-2 wall collision.
