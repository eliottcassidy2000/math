# Equality at the Frobenius norm gap is elementary at every prime

The [finite abelian norm-gap result](rule90_common_rational_abelian_norm_gap_and_binary_equality.md) reduces a minimal phase defect to a two-dimensional elementary quotient. Equality there now has a full lifting classification at **odd primes as well as two**. On an abelian p-clock a normalized nonshift has its minimum norm 3−2/p exactly when it is a translate of
```
    U = 1 + (g−1) E_A,       E_A = (1/p) sum_(a∈A) a,
```
where A is a subgroup of order p and g is an independent element of order p. Thus a larger clock cannot hide a new kind of norm-gap extremizer at higher-order rails. Mixed clocks take such a factor at the least noncyclic Sylow prime, with shifts in all other factors.

## From no cancellation in the fibers to literal cosets

In the elementary plane, taking one line of a concurrent pencil off its center gives the extremal coefficient board. Its coefficients, with origin at the old pencil center and the moved line parallel to the line A through it, are (p−1)/p at the origin, −1/p at the other p−1 points of A, and +1/p at the p points on the parallel translate. For odd p every planar equality case has this shape by the sharp concurrence proof in the [planar norm result](https://github.com/eliottcassidy2000/math/blob/756c66c6147a4f776e226217feb5a640f47d9892/research/heraclitus_frobenius_common_rational_kakeya_real_norm_gap_20261214.md). For p=2 every nonshift does too, with a nonunique choice of direction. In the physical quotient used for the minimal defect, the board can be embedded in a plane and translated.

If the original norm equals the quotient norm, each fiber has one sign. Parseval gives squared coefficient norm 1 both before and after the pushforward, as both Fourier spectra have modulus one. Consequently each nonzero quotient coefficient comes from one physical point and there are no other nonzero coefficients. Translate the lifted origin to the identity and write
```
  pU = p·1 − A' + B',
```
where A' and B' denote sums of p distinct physical monomials in the lifted line and affine line, respectively, with A' containing the identity. Their projections under a linear coordinate normal to the line take values 0 and 1 in F_p.

Put W=p·1−A'. Since σ_p(pU) has support in coordinate 0, the exact equation (pU)^p = p^(p−1) σ_p(pU) has zero coefficient in every other coordinate. In coordinate 1, the only contributing term of the binomial expansion is p W^(p−1) B'. Thus W^(p−1)B'=0 in the rational group algebra. Its character decomposition is reduced, so W B'=0 as well. Equivalently A'B'=p B'. All summands in A'B' are nonnegative. Each of the p translates of supp(B') by a member of supp(A') is therefore contained in supp(B'), hence equal to it. The stabilizer of B' contains all p members of A' and its order divides |supp(B')|=p. This forces A' to be the sum of a subgroup A of order p and B' to be its coset.

## The final power reads the true order

Now U=1+(g−1)E_A with E_A idempotent. Its pth power is 1+(g^p−1)E_A, whereas sigma_p(U)=g^p since sigma_p(E_A)=1. Therefore (g^p−1)(1−E_A)=0. If g^p belongs to A then (g^p−1)E_A=0, so g^p=1. If g^p lies outside A the right comparison would equate two singleton coefficients ±1 with two disjoint uniformly weighted cosets ±1/p, impossible. Hence g really has order p. Its independence from A follows from the nonzero normal coordinate. Conversely the displayed form on an elementary plane satisfies the p-power equation and all other prime comparisons by the forest homogeneity (or directly by idempotence and the effect of taking powers on the subgroup sum).

For odd p the coefficient (p−1)/p fixes the translated origin uniquely and the negative support recovers the direction A uniquely. Thus if the clock has size M and its p-torsion has elementary rank d, there are
```
    M (p²−1) [d choose 2]_p
```
equality operators: choose the elementary plane, one of its p+1 directions, a nonzero translate among the p−1 nonzero quotient positions, and the physical origin. At two the three choices of direction describe the same sign pattern up to location of its single negative coefficient; the count is M [d choose 2]_2. The [integer Fourier replay](rule90_common_rational_abelian_norm_gap_and_binary_equality.md) already checks 72 odd equality cases on C₃² and 216 on C₉×C₃, in agreement with this formula.

This is an exact common-lattice comparison example: Parseval makes equality in a real norm bound rigid on each fiber, and the marked normal coordinate then promotes the surviving nonnegative supports to a physical coset. It still does not supply the global positive geometry of an absolute shtuka or constrain arbitrary ordinary Hamilton path totals.
