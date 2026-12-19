# Erdős #25: stationary random phases need no entropy or summability

This removes the block-entropy condition from the [random block-phase theorem](https://github.com/eliottcassidy2000/math/commit/7b2d7cace6c9c59456a90fb0abc8fdfab7136340) under a stronger hypothesis on the *joint* phase law. It does not solve [deterministic Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Take any countable family of finite blocks, with arbitrary residue templates, and let G=∏_j Z/P_j be its block phase space. Let e=(1 mod P_j)_j, K the closure of the integer multiples of e, and let μ be any probability on G invariant under simultaneous translation by e. Independent uniform phases are one example; phases need not be independent or even marginally uniform. For every fixed tuple s, Haar on the coherent coset s+K is another example.

**Theorem.** For μ-almost every phase, the activated excluded union has natural density, equal to the Haar mass of its full congruence union in the profinite integers. This holds simultaneously for *any* finite postponements of the starts at that phase. No sum of block masses, individual reciprocal moduli, or entropy is required. The logarithmic density is the same. In particular for **each deterministic template and each coherent orbit closure** a Haar-random coherent shift is enough, regardless of how thin that coset is in the product phase space.

## The one maximal charge that matters

Let f(s) indicate that 0 is excluded by an unactivated rule at phase s. The indicator at n is f(s−ne). Write f_J for the finite union test and h_J=f−f_J. Then h_J is an indicator decreasing pointwise to zero. It tests whether the tail covers a point *not already covered by the first J blocks*, so its mean is a difference of union masses, not a sum over block masses.

For an arbitrary measurable nonnegative h on this stationary system, the restricted one-sided maximal bound is
```
μ { s : sup_(N≥1) [Σ_(n=1)^N h(s−ne)]/N > t } ≤ ∫h dμ / t.
```
One elementary proof first caps the witnessing prefix length by L. On a long integer phase segment, take the leftmost high start not already covered and its witnessing interval, repeating to get disjoint intervals covering all high starts. Their length times t is bounded by total h-mass in the enlarged segment. Taking expectation by stationarity, dividing by the segment length, then sending that length and L to infinity gives the claim. The qualitative conclusion also follows from [Birkhoff's pointwise ergodic theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1076138/), but the maximal form prices all cutoffs at once.

Apply the estimate to h_J. The maximal tail values decrease with J, and their weak bounds tend to zero by bounded convergence. Thus they decrease to zero almost surely. For any phase, the f_J orbit averages converge to the periodic density β_J(s), which increases to β(s), the Haar mass of the full congruence union. The pointwise tail comparison proves that the full unactivated average converges to β(s) at every phase outside the exceptional null set. The delayed first J blocks have this same finite periodic density: finitely many finite postponements remove only finitely many integers. Squeeze the activated infinite union between every activated finite prefix and the full unactivated union. This proves the theorem and its simultaneous-start assertion.

On a single coherent coset s+K, the weak bound reads exactly (β(s)−β_J(s))/t, since Haar integration on the coset is the coherent congruence mass. Neither this averaged control nor the qualitative statement says that the original unshifted s is nonexceptional. Uniform one-block marginals alone do not supply the stationarity used in the maximal charge, so the earlier nonstationary estimates remain relevant.

The same conclusion holds for any phase law dominated by an invariant probability. It also holds for any law whose Cesàro translates converge *setwise* to a probability: the limit is invariant, and the exceptional event for the full union is invariant under shift (its target β(s) is shift-invariant). Thus its measure is unchanged by Cesàro averaging and is zero. Weak convergence on finite-coordinate tests alone does not give this extension.
