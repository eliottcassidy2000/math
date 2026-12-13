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

## Exact identifiability is locally effective, but has no size-free noise radius

For this fixed placement let M=max(alpha,beta)<1 and c=alpha+beta>0. Every atom obeys
```
X >= (1−M) log₂ S + c log₂ j.
```
Indeed alpha log₂ u + beta log₂ v ≤ M log₂(uv) ≤ M log₂ S. Thus an upper bound on the *largest* atom bounds both positive integers S and j. The largest atom is itself at most the fixed lambda=0 conjugate plus log₂ S, which follows from its atom mass being at least 1/S; but that estimate alone can be circular for upper bounding S. Instead use the tangent-end conjugate value: if s=1/(1+lambda), then lim_{s→0} F(lambda)=E[X], and the same lower bound holds for this mean. In fact F(lambda)≥E[X] for every lambda≥0 by Jensen, so **any one bounded conjugate value**, without computing the atom law, supplies finite upper bounds S≤2^(F/(1−M)) and j≤2^(F/c). Given these bounds enumerate the finitely many histograms and use evaluations of their conjugates to separate distinct scaling classes. For each distinct pair there exists a rational s in (0,1] where the values differ, and certified real intervals will eventually detect that strict difference. This yields a terminating finite comparison procedure and a positive separation radius for curves under any fixed upper bound on F at one chosen lambda. It makes no polynomial bound on the required precision.

There can be no positive **size-free** radius. Fix j=1 and put S=N+2. Compare N unit squares plus one 1×2 rectangle with N unit squares plus one 2×1 rectangle. These are distinct ordered-shape histograms even after the scaling quotient, but their conjugates differ uniformly by O(1/S). Indeed after cancelling their common log₂ S, the sums defining the conjugates are
```
1−2/S + (2/S) 2^(−s beta)
1−2/S + (2/S) 2^(−s alpha),
```
respectively. The difference between the sums is O(s/S) by the mean-value theorem, and each is at least 1−2/S; taking the log and dividing by s costs only O(1/S) for S≥4. Taking the infimum in the conjugate representation of the original curve cannot increase a uniform difference. The original curves therefore approach each other uniformly on all error exponents. They differ by order 1/S on the saturated tail (lambda=0), since alpha≠beta. Swapping the last block also swaps its contribution to the outline and cut ranks; this is a counterexample to size-free conditioning from the curve alone, not from a curve augmented by those marks.

The example can be made **equal-cut, same outline, and same area list**: use the two-block tail (1,2),(3,2) on one side and its transpose (2,1),(2,3) on the other, with N unit squares as common padding. Both outlines are (N+4) by (N+4), both retained areas are S=N+8, both area lists have the same two non-unit entries 2 and 6, and the matched inner width gives the same cut ranks. The same O(1/S) argument applies term by term. For a matching lower bound, the tail log-coordinates differ as a finite weighted multiset (the atom injection already proved), so the difference of their two exponential sums is nonzero at some fixed s in (0,1]. There the conjugates differ by Omega(1/S). Since taking the conjugate cannot increase a uniform distance between curves, their uniform distance is Theta(1/S). Thus even knowing the outline, cut ranks and complete equilateral curve does not give a positive noise radius uniformly over sizes at this scalene placement.
