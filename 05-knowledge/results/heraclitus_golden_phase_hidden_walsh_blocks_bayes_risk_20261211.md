# The pair-blind Walsh simplex and its exact risk

This checks and extends [the four-phase interval calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796970246703479?thread_ts=1796969316.392659&cid=C0CR5PHT4LR). The interval and its two-minima survival formula there are correct, but the Beta parameter for the sum is off by one. The exact four-phase mean squared prediction error is **1/36**, not 1/45. More generally an optimal parity block for this fiber construction can be chosen by a binary linear code.

Let W be uniform on the simplex of m=2^(k−1) cut weights, and identify its Walsh characters with the even subsets of the k labels. For a linear subspace L of these characters of size q, reveal every Walsh coefficient outside L, and also the normalized constant. Let T_χ be any hidden coefficient, χ∈L nontrivial. Then the expected conditional covariance matrix of the q−1 hidden coefficients is exactly diagonal, with each entry
```
q / [m(m+1)].
```
If L contains no weight-two word, the revealed coordinates include every signed pair read. Thus this gives a lower bound per hidden coefficient (and (q−1) times that bound for their joint squared error) for any predictor given only the pair reads.

## Uniform fiber and Beta parameter

The cuts form a binary group. The common kernel of L partitions it into q classes, each of size n=m/q. Two weights with the same revealed coefficients differ by a vector constant on each of these classes. In class y, subtract the within-class minimum of the weights. The resulting residuals are fixed by the revealed values. The remaining mass A_y is n times that class minimum, so A_y≥0 and T=Σ_y A_y is fixed on the fiber. The affine change of coordinates has constant Jacobian; consequently the vector of remaining masses is conditionally uniform on the simplex of total mass T. A hidden Walsh coefficient equals a fixed residual plus Σ_y χ(y)A_y. Orthogonality of the nontrivial characters of the q-class quotient gives variance T²/(q+1) and zero cross-covariance for distinct hidden coefficients on each fiber.

Unconditionally the joint survival law is
```
Pr(A_y > a_y for all y) = (1−Σ_y a_y)^(m−1).
```
This is translation of the original simplex by coordinate thresholds a_y/n. Differentiating once in each of the q coordinates gives joint density proportional to (1−Σ a_y)^(m−1−q). Taking the sum adds the radial factor T^(q−1), so T has Beta(q,m−q), **not** Beta(q,m+1−q). Hence E[T²]=q(q+1)/[m(m+1)], giving the stated risk. Alternatively each A_y has second moment 2/[m(m+1)] and each pair of different class masses has mixed moment 1/[m(m+1)] directly by integrating the survival law. This checks the endpoint without differentiation.

For k=4, m=8 and q=2, the only hidden nonconstant coordinate is the four-way parity. In this case the revealed values are precisely the six pair reads, so the risk is exact: 2/(8·9)=1/36.

## Largest linear block that avoids every pair

In the even-word space, the k vectors 0 and e_i+e_1 (2≤i≤k) must occupy distinct cosets modulo L: the difference of two is weight two. Thus [even words : L]≥k, and since the index is a power of two, q≤2^(k−1−ceil(log₂ k)). Equality is attained: assign the k vertices distinct binary labels v_i in F_2^ceil(log₂ k), taking 0 and the standard basis among them, and set L={x even : Σ_i x_i v_i=0}. This has exactly the stated codimension inside the even-word space and no weight-two word. It is optimal for this *linear-block reveal* device, not a claim that the lower bound is the full pair-only risk at k>4.
