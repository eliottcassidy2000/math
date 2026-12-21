# The two-orbit Pareto front on the 7-clock at every mass

Keep dual characters {2,4} and {3,6} as in the [mass-two orbit tradeoff](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md). Let the measure be an integer multiset of mass m≥2 on C7, with at least two occupied sites. Its two scores are the products of normalized squared Fourier moduli on the retained character pairs. Bigger is better for both (equivalently minimize the two log leakage costs). **For every m the complete Pareto front consists of the same two one-outlier distances, 2 and 3 up to sign.** In particular the per-orbit tradeoff survives at arbitrarily large mass; combining several outliers can never help. This sharpens the [scalar all-mass threshold](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md) on this one marked 7-clock, not for general marked groups or actual prime gaps.

## The triangle of pair weights

Write α,β,γ for 2−2cos(2πj/7), j=1,2,3. They are the three ordered roots of X³−7X²+14X−7. Let w_j count unordered pairs of atoms at distance ±j (with multiplicity). For nonzero k,
```
m² |hat μ(k)/m|² = m² − Σ_j w_j (2−2cos(2πkj/7)).
```
The map j↦±kj permutes the three distances. If any w_j≥m−1, the one-outlier at distance j weakly improves every character, strictly unless the measure is already such a one-outlier: every λ is positive. It remains to consider the case where all w_j≤m−2.

Put u=(m−1)/m² and L=(1−uβ)(1−uγ), the *smallest* score of any one-outlier in either orbit. We show that every remaining measure has both scores strictly less than L.

### At least four occupied sites

There are at least 3m−6 pairs among different sites: the most concentrated mass partition with at least four occupied sites is (m−3,1,1,1). For m≥6 this is at least 2(m−1). Since none of the normalized weights w_j/(m−1) exceeds one, each normalized Fourier deficit is at least α+β, by filling its cheapest two slots first. Both scores are at most (1−u(α+β))². This is strictly below L: division of the positive difference by u gives
```
2(α+β)−β−γ + u(βγ−(α+β)²) > 0,
```
using u≤5/36. For m=4 the only mass partition is (1,1,1,1); all three weights must be 2, since they sum to 6. For m=5 the four-site partition (2,1,1,1) forces all weights to be 3, and five sites would give ten pairs in three slots of size at most three, impossible. In either case the normalized deficit is at least 14/3>γ in every character.

### Exactly three sites

Order their masses a≥b≥c≥1. If ab≥m−1 its distance class is already large enough. Otherwise (a−1)(b−1)<c, forcing either b=c=1 or a=b=c=2. In the latter case, under the small-weight assumption the three distances must be distinct, because merging two weights 4 would exceed m−2. Then the normalized deficit is 28/5>γ. If b=c=1, repeated distance classes similarly imply a weight at least m−1; with distinct distances the unsorted weights are m−2,m−2,1. (Two occupied sites were already covered, since a(m−a)≥m−1.)

For the last triple put x=m−3≥0. The squared-modulus numerator in each character is at most Q=x²+(6−α−β)x+2, since the λ values sum to seven and the x-slope of the raw deficit is a sum of two different λ values. Compare Q² with the unnormalized smallest one-outlier score:
```
(x²+(6−β)x+9−2β)(x²+(6−γ)x+9−2γ).
```
After subtracting Q² its degree-four terms cancel; the coefficients from degree zero to three are respectively >1.73, >2.78, >1.46, >0.14. All displayed strict numerical inequalities can be checked by rational substitution with α∈(0.75302039,0.75302040), β∈(2.44504186,2.44504188), γ∈(3.80193773,3.80193774). The cubic changes sign at each pair of rational endpoints, identifying all three roots. This completes the domination argument for unbounded m.

## Comparing the final two

Set A=1−uα, B=1−uβ, C=1−uγ. Each is positive, and A>B>C. Distances 1, 2, 3 have scores (BC,AC), (AC,AB), (AB,BC), respectively. Distance 1 is strictly dominated. Distance 2 has larger total score product than distance 3, yet distance 3 does better on the first orbit. Hence neither dominates the other, and separate best budgets remain incompatible at all masses.

## Archive cross-links

- [Two-apex Lucas carry tensor](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md): preserving both named outputs rather than aggregating keeps the decisive distinction. Here the underlying three pair counts generate both outputs by permuting the same coefficients.
- [Seven-label weighted tournament decks](https://github.com/eliottcassidy2000/math/blob/a06a1ef1d71f6e65adb282537e0871d59c3475c5/05-knowledge/results/tournament_word_weighted_subsequence_exact_motif_threshold_20261211.md): a comparison must precede the quotient to distinguish types with the same aggregate readout. Here the two doubling orbits survive the character omission.
- [All optimal Gilbreath banks](https://github.com/eliottcassidy2000/math/blob/c6145597d8f41cf1eb8b6ad12aa4be9313dbd1ab/research/weil-gilbreath-all-optimal-27-read-banks.md): independent local optima need not combine into a feasible joint certificate. In that case inspecting a single projected obstruction restores factorization, while here the two orbit optima never coexist.
