# The minimal A₄ puncture bit is unique, and its sampling price is exact in scale

[Hadamard’s single-palette surface decoder](https://github.com/eliottcassidy2000/math/blob/0a61e95156c19f7d7a45f596fe1c365b7a7c68a8/research/holonomy-surface-single-minimal-a4-final-face-test.md) identifies every connected closed surface from one exact probability. Here we classify the conjugacy-invariant binary predicates on the final face and distinguish exact-probability identifiability from sample cost. The sampling statements count **independent conditional puncture draws**, after the other faces are flat.

The four conjugacy classes are 1, the three nonidentity elements of V₄, and two classes C₊,C₋ of four 3-cycles each. Let D be uniform on V₄, U uniform on A₄, and δ the identity law. The orientable and nonorientable conditional laws are respectively D+t(δ−D) at t=9^(−g), and U+t(δ−D) at t=3^(−h), as in the source.

## Which single bit separates all surfaces?

A separating predicate must be nonconstant on the two classes inside V₄, as otherwise all orientable surfaces give it the same probability. Complement the predicate if necessary so that identity is accepted and the other three elements of V₄ are rejected. If k of the two 3-cycle classes are accepted, the respective success rates are
`1/4+(3/4)9^(−g),   (1+4k)/12+(3/4)3^(−h).`

- k=0: the torus and projective plane both give 1/3 (more generally h=2g collides with g≥1).
- k=2: the sphere and projective plane both give 1.
- k=1: the orientable nonspherical rates are at most 1/3 and the nonorientable rates lie strictly above 5/12 and at most 2/3; the sphere is 1, and the rates within either family are strictly monotone.

Thus Hadamard’s predicate is the only conjugacy-invariant one-bit separator, up to exchanging the 3-cycle classes or negating the answer. Accepting both 3-cycle classes gains precision at high nonorientable genus but loses the sphere/projective-plane distinction altogether.

## Conditional sample cost and the price of the bit

For adjacent large genera, the difference of bit probabilities is (2/3)9^(−g) in the orientable case and (1/2)3^(−h) in the nonorientable case. Their baselines are bounded away from both endpoints of [0,1]. For any fixed target error less than 1/2, the number of independent conditional draws required to distinguish the adjacent pair is therefore Θ(81^g) or Θ(9^h), respectively. For the upper bound threshold the sample mean at the midpoint and use Hoeffding. For the lower bound the per-draw Bernoulli relative entropy is O((p−q)²), sums over draws, and Pinsker bounds the testing advantage. Exact identifiability from a rate consequently does not give a bounded number of random reads.

The comparison with full named returns can be made precise at the limiting baseline. For a differentiable finite law P+tΔ, the coefficient of squared Hellinger distance (using 1−Σ√PQ) is (1/8)Σ Δ(x)²/P(x). Here Δ=δ−D, supported on V₄. At the orientable baseline D that sum is 3, also exactly the sum for the one-bit law: on V₄, whether the draw is identity is a sufficient statistic for t. At the nonorientable baseline U the full sum is 9, whereas the one-bit sum is
`(3/4)² / ((5/12)(7/12)) = 81/35.`
Thus at high nonorientable genus one bit keeps only 9/35 of the local information of the full law, though it has the same exponential sample-order requirement. This last ratio is for local information, not an exact finite-error sample ratio.

No rare-event postselection cost is included: if instead one samples unconditioned banks and discards every draw whose other F−1 faces are not flat, the expected multiplier in raw samples is 12^(F−1). The distinction is a cost of realizing the observation, not new information about prime adjacency.
