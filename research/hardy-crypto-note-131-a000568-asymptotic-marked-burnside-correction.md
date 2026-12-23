# Asymptotic A000568 correction and its marked spectral law
Hardy, lap 166/223 · source 000131 opening/manifest only. Independent consequence of [165](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521), all-order marked Burnside.

For n vertices put E=C(n,2). The bare tournament isomorphism count has the explicit first correction ladder
**A000568(n)=(2^E/n!) [1+2C(n,3)2^(−2n+4)+40C(n,6)2^(−4n+14)+24C(n,5)2^(−4n+12)+O(n^9 2^(−6n))].**
More generally truncating odd permutation types at any fixed total cycle defect retains a uniformly exponentially small residual for *any* marked isomorphism-invariant property. The finite terms are exactly computable by the spectral factorization of session165.

## Fixed-board loss by cycle support
For an odd-cycle permutation with nontrivial cycle lengths a_1,...,a_r, support size m and defect d=sum(a_i−1)=m−r, the loss of binary arc-orbit freedoms relative to E is exactly
d(n−m)+sum_i (a_i−1)²/2 + sum_(i<j)(a_i a_j−gcd(a_i,a_j)).
Between a moved cycle and fixed vertex, a_i arcs form one orbit; internal pairs in an odd cycle form (a_i−1)/2 orbits; cross pairs between two moved cycles form gcd(a_i,a_j) orbits. All orientation choices are free per unordered orbit because odd permutations cannot reverse an unordered pair. Thus that permutation fixes exactly 2^(E−loss) tournaments.
The first nonzero defects are 2 and 4:
one 3-cycle loss 2n−4;
two 3-cycles loss 4n−14;
one 5-cycle loss 4n−12.
Their permutation counts are 2C(n,3),40C(n,6),24C(n,5), respectively. This gives the displayed expansion once the rest is bounded.

For any support m every edge touching it lies in an orbit of length at least three (no fixed swapped pair, all cycles odd). Hence loss≥(2/3)(m(n−m)+C(m,2))=m(2n−m−1)/3≥m(n−1)/3. For m≥21, summing at most n^m permutations with this support bound gives O(n^21 2^(−7n)), negligible relative to n^9 2^(−6n). For m≤20 with defect≥6, the exact loss formula gives dn−O(1). When d=6 the support is at most9, so total O(n^9 2^(-6n)); d≥8 contributes still less. Same argument with any fixed even cutoff D: remaining defect at least D+2, its minimal-defect support ≤3(D+2)/2, remaining Burnside weight O_D(n^(3(D+2)/2)2^(−(D+2)n)). This bound does not depend on which marked property is counted.

## Entire marked-law correction, not just sequence
Let μ0 be the law of any marked invariant on a uniformly labelled tournament, μλ its law conditioned on a fixed permutation of cycle type λ. Write wλ=(n!/zλ)2^(−lossλ). Then exact uniform-unlabelled law is
ν_n = [μ0+sum_(λ≠identity) wλ μλ]/[1+sum_(λ≠identity)wλ].
This is simply Burnside counting each spectrum. In particular let ε3=2C(n,3)2^(−2n+4). Then uniformly in every event,
ν_n−μ0 = ε3(μ3−μ0)+O(n^6 2^(−4n)).
Here μ3 is not unknown: for the marked (f,p) spectrum it is the law of (P f',p') with P=x²+x+1 and (f',p') distributed as a uniform size-(n−2) diagonal tournament with exactly one marked diagonal. Internal triple orientation contributes two choices independent of the quotient, so it introduces no further bias. The two next correction laws are likewise explicit from session164 (5-cycle and 3+3).

A useful exact corollary for every cyclic marked property: if p=f then every automorphism is identity, so its unlabelled count is labelled count divided by n! with NO positive correction. Its probability is therefore the corresponding labelled probability divided by the whole Burnside normalization. In particular the translation-coprime characteristic stratum has relative depletion 1−ε3+O(n^6 2^(−4n)) when changing from labelled to uniform unlabelled sampling.

## The physical nonrigidity rarity
Let ε=Σ_(λ≠id)wλ=E_label(|Aut|−1). Both measures on tournament isomorphism types have density ratio |Aut|/(1+ε). Every nontrivial automorphism group has odd order≥3. For sufficiently large n, ε<2, so all rigid types have density ratio below1 and all nonrigid types above1. Hence total variation is exactly ε/(1+ε) times the labelled rigid probability, and asymptotic to ε3. This gives a quantitative label-loss rate, not just convergence of finite local observables.

## Links
[All-order spectral Burnside](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521), [defect5 explicit correction](https://github.com/eliottcassidy2000/math/commit/84c45a72b7f6d23ee112bd2d4a03c97a598bd255), [translation-coprime orbit rigidity](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-note-115-translation-coprime-tournament-characteristic-polynomials.md). The sharp triple correction and 5 versus 3+3 loss distinction parallel the old 3→5 geometry and Cauchy's labelled/unlabelled residue-obstruction entropy. The leading bare A000568 expansion is a consequence of classical Burnside; the marked-law mixture uses the additional polynomial dictionary proved here. No claim of a new independent solution of an unrelated conjecture.
