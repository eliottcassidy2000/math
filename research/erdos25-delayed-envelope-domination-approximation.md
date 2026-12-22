# Delayed envelope comparison for Erdős #25 without reciprocal summability

**Proved: comparison and approximation criterion.** Extend [the overlapping packet criterion](https://github.com/eliottcassidy2000/math/blob/3f5e267a05e34cf59e0ffd1690dfea4fc22fc3e7/research/gauss-erdos25-heavy-first-kill-boundary-benign-packets.md) and [first-kill charging](https://github.com/eliottcassidy2000/math/blob/a27b59d77bdeb2b6e5fd2d40e2aacf46edde6767/research/erdos25-first-kill-local-summability-surviving-boundary.md). The envelope moduli need not be reciprocally summable; nor need packets exhaust their individual envelopes. Instead the *auxiliary delayed envelope sieve* must itself be known to have the correct natural density. Only its total Haar excess matters.

Let B_i be the original congruence rows with increasing moduli n_i, delayed until n_i. Write E_i=B_i\⋃_{j<i}B_j for first-kill pieces, S for the undelayed survivor, and δ=μ(S). Consider an auxiliary countable family of envelope congruence classes C_j, of moduli m_j, delayed until m_j. Let V=⋃_j C_j. Suppose:
1. Every E_i is covered by the union of those C_j with m_j≤n_i (in the full profinite integers).
2. The delayed auxiliary survivor has natural density 1−μ(V).

Then
```
δ−μ(V \ ⋃_i B_i) ≤ lower_d(A) ≤ upper_d(A) ≤ δ.
```
For every delayed first-kill hit x∈E_i, x≥n_i and some covering envelope has m_j≤n_i. Hence x is also a delayed envelope hit; this is the only direction of pointwise comparison needed. The auxiliary survivor is a subset of the actual survivor, giving the lower bound. Every finite prefix of the original sieve gives a periodic upper bound apart from finitely many delayed exceptions; taking the infimum gives δ. Since each E_i⊆V and the first-kill pieces exhaust the undelayed removed set, the displayed error equals μ(V)−(1−δ).

In particular, if there are such auxiliary families with arbitrarily small excess measure, then natural density exists for the original sieve and equals δ. Exact equality of the undelayed unions up to null sets is sufficient. One may ignore a finite prefix of original rows under study by keeping their finite clopen exclusions explicitly, or use a summable family of extra auxiliary rows to account for any uncovered pieces; the same logic applies to the combined auxiliary sieve provided its density is established.

## Why this extends earlier packet charges

If every original row is contained in one of its assigned envelopes, then m_j divides n_i and condition 1 holds automatically. If the envelope reciprocals sum, the auxiliary delayed survivor has the correct natural density by the direct reciprocal tail estimate. This recovers the older packet argument even if exhaustion holds only for the whole envelope union, rather than packet by packet.

But the auxiliary density can instead follow from the [crossing-cores profinite anchor theorem](https://github.com/eliottcassidy2000/math/blob/60f8184f48d335c3884a97cd16d7ee9749e065b8/research/erdos25-crossing-cores-natural-density-bounded-private-prime-load.md), the [finite-anchor variant](https://github.com/eliottcassidy2000/math/blob/ac6b492b984f6195d2ff7b6fb4dc80060fa56b24/research/erdos25-crossing-cores-finite-profinite-anchors.md), or another verified auxiliary case. No summability is then required of the envelope reciprocals. Likewise first-kill pieces can be split among several envelopes with moduli not dividing the particular row modulus; the activation inequality is sufficient. This is a closure principle: a solved envelope sieve remains solved under a delayed refinement that does not change its Haar survivor. Approximate refinements transfer approximate density bounds.

The still-open problem is to construct such a low-excess envelope certificate for a general sieve. Merely choosing the original rows as envelopes gives no proof because condition 2 is then the original density problem. The theorem isolates the missing premise rather than asserting that it is automatic.
