# A named Pascal-cycle count is typically not a certificate in the fair-bit model

[Hadamard's independent-cycle read](https://github.com/eliottcassidy2000/math/blob/da41dfe61381c0a0cbbdf07a2085a511f08a48ff/research/gilbreath-pascal-cycle-fixed-count-erdos-distinct-subset-sums.md) separates a universal decoder from a certificate for one named tape. This note quantifies the latter in a finite stochastic **control model**, not in actual prime gaps.

Take β independent hidden cycles of fixed even length r=2R. On each choose r independent fair bits. If the cycle has w ones its signed half-charge is A=R−w. The named reference's total count certifies it exactly when there is no nonempty zero-sum subsequence of the β charges (a chosen subsequence specifies the cycles flipped). A charge zero immediately spoils certification.

Write p=(1−binom(2R,R)/2^(2R))/2 and δ=2^(−2R), the smallest positive atom of the charge distribution. For fixed R≥2,

    Pr(named reference is certified) = 2 p^β + O_R(β^(R²) (p−δ)^β).

At R=1 the exact answer is 2(1/4)^β. In particular conditional on no zero charge, agreement of all charge signs is not just a sufficient event: it accounts for an exponentially dominant fraction of all certified references.

**Proof.** Same-sign tapes contribute exactly 2p^β for β≥1. Any certified mixed-sign tape has at most R² entries of one sign: if both had more, some +a and −b would each occur at least R times by pigeonhole. Pair b/gcd(a,b) copies of +a and a/gcd(a,b) copies of −b to get zero. On the other sign, at least one magnitude is forbidden outright: an opposite-sign entry of the same magnitude as any of the minority charges would make a two-cycle cancellation. Union bound over the minority sign, its ≤R² positions, and one forbidden magnitude. The other sites have probability mass at most p−δ. This proves the estimate for p>δ. For R=1 no mixed sign can survive.

For length four the exact answer, including β=1, is

    2(5/16)^β + 2β(4/16)(1/16)^(β−1)   (β≥2),
    10/16                               (β=1).

Indeed a mixed survivor must have exactly one unit-magnitude charge of one sign and all other charges equal to twice the opposite sign. More than one of the unit sign gives a length-three cancellation, and shared magnitudes immediately cancel; these conditions are sufficient.

## Exact reusable finite-state test at every fixed cycle length

Record each of the 2R signed multiplicities only up to R. This loses no zero-sum test, even though it loses the total number of completions. To prove it, take an inclusion-minimal zero-sum subsequence with no zero. Reorder it by taking a positive next whenever the partial sum is nonpositive, and a negative otherwise; availability follows since the remaining sum negates the current one. No partial sums repeat before the final return, by minimality. Every positive step is preceded by one of the R integers 1−R,…,0; every negative step is preceded by one of 1,…,R. Thus the minimal obstruction uses at most R entries of each sign, and in particular at most R copies of any type. A weighted finite-state counter with at most (R+1)^(2R) live multiplicity states computes the exact law by updating one capped multiplicity, discarding on a zero-sum hit. It also works for nonidentical independent charge laws. No assumption of independence is needed for the deterministic certificate test, only for multiplying transition probabilities.

## Archive routes

- [Ragged weighted decoding](https://github.com/eliottcassidy2000/math/blob/0c28d2575a7f0cfd565c88390e257dd9a926e30a/research/gauss-gilbreath-ragged-pascal-weighted-decoder.md) distinguishes nearest ambiguity from rank; the capped-state test here singles out an ambiguity with zero net charge.
- [Integral triangle gluing](https://github.com/eliottcassidy2000/math/blob/eff1b9a1d22bb9ed770fdac80e297d96c588a613/research/absolute-shtuka-marked-triangle-cech-defect-frobenius-price.md) needs an actual signed relation with bounded coefficients, not a summary of where relations might live. Here the cap follows by producing such a relation inside any obstruction.
- [Fivefold geodesic reverse](https://github.com/eliottcassidy2000/math/blob/30023a43ca70e842f18b01613d0ff85711c9a200/research/golden-geodesic-fivefold-integral-floor-reverse-all-factors.md) uses finite carrier data to retain an exact property across all levels. Here capped counts, not a carrier-local inverse, retain the whole yes/no test across arbitrary tape lengths.

This is not a distributional claim for actual prime gaps. To use the probability statement there would require a justified joint law or bounds strong enough to replace independence. One can use the deterministic capped-state test on actual named tapes without that assumption.
