# Eta-square cones reveal integer relations without a prime-value mark or start address

The [indexed decoder](https://github.com/eliottcassidy2000/math/blob/043d93a521e7f7b40f9cd15a07e737ab31b30810/research/gilbreath-eta-indexed-no-prime-value-marks.md) replaces stored primes by a smooth function of a supplied index. Ask instead what survives when **neither** the index nor a scale mark is supplied. We keep the numerical dyadic band [X,2X] and the names of the sampled cells inside one cone. No first-row reads are required if only deeper cells are to be compared.

For each integer K≥1, outside an O(1/B) fraction of prime starts in [X,2X], all integer relations of coefficient ℓ¹ norm ≤K among the supplied positive-depth cells are classified **negative, zero, or positive**, simultaneously, through depth

    t ≤ floor(ℓ − (5/2)log₂ ℓ − 2log₂ B − log₂ K − C),  ℓ=log₂ X.

In particular K=2 gives the **exact weak order and zero set**, not just strict comparisons, with the same main depth as the marked decoder. If the initial gaps are known to take only two values a,b, then across all depths ≥2 the weak order's zero test gives the **actual** cells, which lie in {0, |a−b|}. No start address or determination of which gaps occurred is needed. This applies, for example, to the 6/12 packet, but is not a primality or packet-occurrence test.

## The homogeneous read

Call the ordinary cells A_i and the 24-scaled eta cells Z_i. In the proof only, put S=2 times the middle prime. The [square-root Pascal majorant](https://github.com/eliottcassidy2000/math/blob/5982db16688ec19353ca485f9abb842d379f3cc4/research/gilbreath-eta-central-density-one-square-root-pascal.md) and its first-moment argument simultaneously give

    |Z_i − S A_i| ≤ E = O(2^t B² (log X)² √t)

for all positive-depth cells outside the exceptional set. Neither S nor its index must be observed. Increase the absolute constant C in the stated depth so KE≤X. For an integer coefficient vector v of ℓ¹ norm at most K, let R=Σv_i Z_i. If Σv_i A_i=0 then |R|≤X. If it is nonzero, it is an even integer, so |R|≥2S−X≥3X with the correct sign. The read is simply to declare zero when |R|≤X and otherwise return its sign. Because the original error bound was simultaneous, this covers every choice of relation without another union bound. The allowance of band X is explicit: an unlabeled multiset or a completely unknown height band is a different observation model.

## Exact projective read one depth tier earlier

Every ordinary positive-depth cell is bounded by the cone span. Its first moment, by summing the t individual gaps over all prime starts, gives a span bound M=O(B (log X)²) outside another O(1/B) fraction. Pick any observed nonzero cell as reference. A ratio A_i/A_ref has reduced numerator and denominator of sum at most M, since each of the two values is even and at most M. Test bZ_i−aZ_ref against the same zero threshold for every coprime a,b≥0 with b>0 and a+b≤ceil(M). Exactly the true reduced ratio passes. From the ratios, take a common denominator and divide the resulting integer vector by its gcd. This recovers the entire observed vector **up to its positive integer content**, not only order or ratios of adjacent cells. The all-zero case is recognized before choosing a reference. At K of order B(log X)² the unconditional sufficient depth is

    floor(ℓ − (9/2)log₂ ℓ − 3log₂ B − C′).

If the gcd of positive observed cells is known in advance, multiply by it and recover every observed integer. We do not assume that gcd is typically 2 for an arbitrary selection of deep cells.

The loss proportional to log M is natural for this abstract scale-plus-uniform-error model. For m≥3 take the distinct primitive rays (m,m−1) and (m−1,m−2), doubled to make all entries even. With S₁=2X and S₂=2Xm/(m−1), both scales in [2X,4X], their first scaled coordinates agree and their second ones differ by 4X/(m−1). The midpoint report is compatible with both with uniform error 2X/(m−1). Thus a guarantee resting only on such a uniform error needs precision of order X/M in the worst case, where M=2m. This is not a constructed ambiguity for actual prime eta cones.

## Crosswalk and scope

The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates projective direction from content in its Tate comparison. The older [razor's-edge cancellation audit](https://github.com/eliottcassidy2000/math/blob/cdb5875f98a429e9726155470070e12c37f3079b/07-reflections/the-razors-edge-frame-exact-cancellation-plus-one-signed-variance-opus-20260629.md) separates exact cancellation from small signed residuals, the same logical distinction used in the threshold. The [twelve-site CRT ranking](https://github.com/eliottcassidy2000/math/blob/23e4c9ec6c410656f2dfa70e6cc2ab85a1bdb3b1/research/fermat-gilbreath-twelve-site-crt-guard-ranking-reversal.md) separates a formal gap palette from actual consecutive occurrence. The [eleven-site curvature decoder](https://github.com/eliottcassidy2000/math/blob/44271f54bf31fd602f9c450989dfa32acd360dfa/research/gilbreath-eta-curvature-recovers-eleven-site-budget-past-raw-cutoff.md) deliberately *uses* the curvature differences our threshold removes. Those are different tasks, not contradictions. The [coarse anchor and first-row inverse](https://github.com/eliottcassidy2000/math/blob/4b78f1a5a061dbb8f946158b1c6171d07a869cac/research/gilbreath-eta-coarse-anchor-bits-and-first-row-inverse.md) recovers absolute scale given a different observation. None of these translates the result to the fixed prime-2 wall.

## Parallel projective model and the first-row distinction

[Hadamard's parallel work](https://github.com/eliottcassidy2000/math/blob/52e99c2ae193cd07aa9b321e66bf764155642605/research/gilbreath-eta-projective-blind-anchor-sharp-radius.md) gives the sharp constant and an O(M)-candidate decoder in the abstract scale model. It can be used directly here after dividing the unknown ordinary vector by its gcd in the **analysis**: the resulting vector is primitive, its cap is at most M/2, and its relative noise is at most E divided by the original scale times that gcd. Thus the deeper-tier projective decoder can also avoid using X to set its threshold, provided a certified cap M and the guaranteed relative-noise regime are available; it still cannot restore the unknown content. The shallow-tier bounded-relation test uses the band threshold X and does not claim that sharper blind-scale model or require primitivity. [Two exact transformed first-gap reads](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md) can recover the actual prime triple through the stated finite range, a different observation from these arbitrary deep-only samples.
