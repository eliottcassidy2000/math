# An exact generating series for repeated-crown inventories

The [aggregate Smith theorem](https://github.com/eliottcassidy2000/math/blob/8a37e2ae75d513ae7da6631ea4fa3352ab08b2b6/research/shannon-gilbreath-repeated-hexagon-aggregate-nonlinear-marginal-smith.md) measures integral rank and torsion after forgetting the block order. The number of *distinct* aggregate inventories has a separate exact law. For exactly two permutation cycles of lengths a,b, with n=a+b, its generating series by number K of repeated choices is

    (1−z^(2 lcm(a,b)))/(1−z)^(2n).

Thus the first raw counting collision occurs at K=2 lcm(a,b), while Smith torsion gcd(a,b) is visible already at K=1. For a single cycle the series is simply (1−z)^(-2n).

## Counting by cycle slack

Keep the notation p_i,q_i of the aggregate Smith note. On one permutation cycle, fixing X and Y counts leaves the multiplicities of all p_i free to move by the same integer u, and those of all q_i by −u. This follows by writing the X_i and Y_i equations and propagating the difference around the cycle. Subtract the minimum p multiplicity from every p_i and the minimum q multiplicity from every q_i. The resulting residual vector is invariant under the move, has zero minimum on both sides, and is unique. The removed minima sum to a nonnegative cycle slack s; one can assign any integer u from 0 through s to the p side of that slack, with s−u on the q side.

Consequently for any number c of cycles with lengths l_i, the full series is

    [product_i (1−z^l_i)^2]/(1−z)^(2n)
      × sum_(s_i≥0) z^(sum l_i s_i) · |{sum l_i u_i : 0≤u_i≤s_i}|.

Indeed the two residual vectors per cycle have independent nonnegative entries and minimum zero, accounting for their geometric-series factors. The X,Y counts recover the residual vectors and slack uniquely. Only the total P count tests the assignment of slack, and Q adds no further test. Therefore the cardinality of the bounded sumset counts exactly the distinct inventory outcomes for those residuals.

For two cycles put d=gcd(a,b), A=b/d, B=a/d. The fibers of au+bv in the rectangle 0≤u≤s, 0≤v≤t are chains with step (A,−B). There is exactly one fewer element per fiber than its size in the count of forward edges. Hence the sumset size is (s+1)(t+1)−max(0,s−A+1)max(0,t−B+1). Its series in z^(as+bt) is (1−z^(aA+bB))/[(1−z^a)^2(1−z^b)^2]. Cancel the residual factors to obtain the formula.

For lengths 2,2 this gives 330−1=329 inventories at K=4, reproducing the first collision in Shannon's census. For lengths 2,3 the first collision waits until K=12 despite the complete absence of torsion. Thus lcm governs the first ordinary fold and gcd governs the integral defect; neither can replace the other. This does not assert repeated prime-tape realization.
