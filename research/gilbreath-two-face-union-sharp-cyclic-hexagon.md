# A union of two minimal faces has a quadratic cyclic readout cost

Let (S_N = \{(x,y)\in\mathbb Z_{\ge0}^2:x+y\le N\}), for N≥2. A report is a homomorphism from Z² to a finite group; the final output can be any one bit of its report. Decide whether xy=0. This is the **union**, not the intersection, of the two minimal exponent faces. The intersection needs only the order-(N+1) report x+y modulo N+1, optimally by the collision between (0,0) and a multiple of a generator on an axis. For the union, the exact minimum number of report values is
[
 D_N=\left\lfloor\frac{3N^2+2N}{4}\right\rfloor,
]
and a cyclic report attains it. Here size means the image of the group homomorphism, not the number of observed bits.

## Lower bound: a discrete hexagon of forced distinct reports

A displacement is forbidden when it joins a boundary point (one coordinate zero) to an interior point (both positive), with both points in S_N. For a nonzero displacement d=(a,b), the least N allowing such a pair is:

* |a|+|b| if a and b have the same strictly nonzero sign (use the origin);
* max(|a|,|b|)+1 if the signs are opposite (e.g. (0,|b|+1) to (a,1) for a>0>b, or exchange roles);
* max(|a|,|b|)+1 if one coordinate vanishes (the unchanged coordinate must be positive).

These are also necessary: for opposite signs, either the positive gain starts on its own axis or the negative gain ends on the other, and the larger of the endpoint totals in either case is at least max(|a|,|b|)+1. When one coordinate is unchanged, that common positive coordinate adds at least one to the larger endpoint total.

Take all integral points in [0,N−1]² whose sums run from t−1 through t−1+N, with t=floor(N/2). Any two distinct points in this auxiliary hexagon have a forbidden displacement: each coordinate difference is at most N−1 and the sum difference is at most N. Thus their reports must all differ, even if some of these points are outside S_N. Counting excluded corner triangles gives 3t²+t for N=2t and 3t²+4t+1 for N=2t+1, exactly D_N.

## Matching cyclic construction

Use the quotient by the lattice spanned by V=(N,−t), W=(t+1,N−t). The determinant is D_N, and the first Smith factor is one because the entries include t and t+1. The quotient is cyclic.

Every forbidden displacement lies in H={|a|,|b|,|a+b|≤N}. If iV+jW belongs to H, the inverse matrix, maximized at the six vertices of H, gives |i|≤N(N+1)/D_N<2 and |j|≤N²/D_N<2. Up to sign the only nonzero possibilities are V, W, W−V and W+V. The last is outside H by its first coordinate, and W has sum N+1. V and W−V both hit magnitude N in one coordinate and are opposite-sign or axis displacements, so each requires N+1 for a collision. No forbidden displacement lies in the kernel. The bit is membership in the image of the axes. This gives both the exact cyclic optimum and a lower bound for every bank of finite homomorphic reads by using its joint image.

## Prime residue realizations and scope

Interpret x,y as excess exponents of fixed primes, after dividing out the known baseline. A character with sufficiently large odd order can implement the cyclic construction: at odd order, no nontrivial rational supported radical is already an order-th power in the cyclotomic field unless it is an order-th power in Q. Indeed its positive real root would generate an abelian, real, Galois subfield, and the odd-power equation has only one real root. The Kummer character vector is therefore unrestricted and Chebotarev yields a selecting prime. Choose the least N'≥N with N'≡1 mod 4 so D_(N') is odd. The resulting alphabet is D_N+O(N), with leading constant 3/4 even when the minimal even order is obstructed. Additional supported primes can be assigned character one; no bound on the selecting prime's size is implied.

Two exact examples for 2^x 3^y:

| N | order | auxiliary prime Q | report in a generator | accepted residues |
|---|---:|---:|---|---|
| 4 | 14 | 659 | x+4y | 0,1,2,3,4,8,12 |
| 5 | 21 | 463 | x+13y | 0,1,2,3,4,5,10,13,18 |

Trial division through floor(sqrt(Q)) verifies the primes. Raising 2 and 3 to (Q−1)/order gives (515,12) and (450,251), respectively. The first entry has the stated exact order by testing order divided by each prime factor; the second is its 4th or 13th power. The two listed reports for the displayed N are checked by enumerating S_N.

This is a uniform **total exponent** cap, not a thin shell or the anisotropic log-height cap. It is a wheel-report result, not a bound on actual runs of consecutive primes or a proof of the Gilbreath leading wall.

Archive connections: [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates an integral report from the label it reads; its [hexagonal normalization example](https://github.com/eliottcassidy2000/math/commit/f4790d0033121676ba35ff210fa6f7af34fede90) loses arithmetic cost, whereas this discrete hexagon retains the exact order. [The all-apex divided-Frobenius basis](https://github.com/eliottcassidy2000/math/commit/6f501370eab7a0a7dd729ce054c219d4b0b33ec5) is another setting where a mixed direction survives pure coordinate reads; it is not a reduction of this result.
