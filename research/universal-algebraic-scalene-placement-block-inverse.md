# One algebraic scalene placement works at every size

In the marked block-mask reliability model, there is **one fixed placement that recovers the retained area and both ordered widths relative to the inner width**, with no size bound. It uses algebraic irrational side lengths. This is consistent with the [collision theorem for every finite rational placement bank](https://github.com/eliottcassidy2000/math/commit/07a43af5188a80326efd9037cf1126b0a9ab036e): that theorem depends on the rational directions. The result here is about exact curves and exact identifiability, not an estimate of practical measurement precision.

## Placement and the logarithmic encoding

Use half-perimeter 1 and set
```
alpha = sqrt(2)/6, beta = sqrt(3)/6,
(row side, column side, inner side) = (1−alpha, 1−beta, alpha+beta).
```
The sides are positive, less than 1 and sum to 2, so the triangle is nondegenerate. Moreover 1, alpha, beta are linearly independent over Q, e.g. by sign automorphisms of the biquadratic field. The sides can be taken arbitrarily close to equilateral by using alpha=1/3+q sqrt(2), beta=1/3+q sqrt(3) with any sufficiently small positive rational q.

For total retained area S, inner width j and ordered shape (u,v), the [marked reliability conjugate](https://github.com/eliottcassidy2000/math/commit/d1c627fa024f4d7af08f34b58e34ac3d08ff778a) reads atoms with locations and weights
```
X = log₂ S + alpha log₂(j/u) + beta log₂(j/v),
mass of one block = uv/S.
```
The full conjugate determines the finite atomic law, using exponential-sum uniqueness. In particular, that step does not require knowing S or j: dividing the full conjugate by 1+lambda gives log₂ sum_i p_i 2^[X_i/(1+lambda)], and different finite atomic laws cannot have the same exponential sum on an interval.

Now suppose two triples (S,U,V), with S a positive integer and U,V positive rationals, yield the same value log₂ S+alpha log₂ U+beta log₂ V. Clear the common log base and factor all three rational ratios into primes. For each distinct prime ell, its coefficient multiplying ln ell is an integer linear combination of 1, alpha, beta, with integer entries the three exponent differences. The real logarithms of distinct primes are Q-linearly independent by unique factorization. [Baker's linear independence theorem](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1970.1/ICM1970.1.ocr.pdf#page=58) keeps them independent over the algebraic numbers, so every coefficient is zero. Independence of 1, alpha, beta then forces all three rational ratios to be 1. Thus each exact atom has a unique arithmetic decoding (S,j/u,j/v), with no bound on the three rational heights. This proves identifiability; it does not claim that comparisons to exact arbitrary real data terminate at a uniform known precision.

## Exact remaining ambiguity and what resolves it

If two masks have the same full curve at this one placement, their decoded areas S agree. Matching atoms forces the same ratios j/u and j/v, so all widths, including j, in one mask are rescaled from the other by a common positive rational d. For each distinct shape, equality of its mass then forces its multiplicity to be divided by d². Conversely that rescaling, when all widths and counts remain integers, preserves S, all locations, and all masses. The scale ambiguity is exactly the one in the [bounded rational inverse](https://github.com/eliottcassidy2000/math/commit/6a261fcb5adab5d9075e0890ce0dd200d6f64716); here there is no bound needed in the choice of placement. Dividing widths by their common gcd and multiplying multiplicities by its square gives the unique primitive integral representative. A known inner width or a Frobenius norm measurement distinguishes the actual scale, since the squared norm equals jS.

If j and S already are known, just the irrationality of alpha/beta (with alpha,beta algebraic) is enough for ordered shape injectivity by the two-logarithm Gelfond–Schneider case. Baker is used here to separate the *unknown area scale*, the row ratio and the column ratio simultaneously. The rational-placement ghosts, the near-equilateral conditioning cost, and the unresolved placement of individual blocks at named addresses are distinct phenomena.
