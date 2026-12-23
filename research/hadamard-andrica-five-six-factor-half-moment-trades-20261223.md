# Five- and six-factor exact moment boards; arbitrary-degree additive balance from half the moments
23 Dec 2026. Extends Gauss's [tetrahedral quartic repair](https://github.com/eliottcassidy2000/math/commit/1de0246f7e61a02e06470f6cb1fc5cd7bfd1c0f2). Separates fixed-offset Andrica-width geometry, product trade balance, and the further prime realization hypothesis.

**General theorem.** Let a finite d-regular bipartite multigraph have disjoint vertex shores and a distinct even integral offset x_e on each named edge. Set s=floor(d/2). Assume the first s incident power sums P_i(v)=sum_(e incident v) x_e^i are constant across ALL vertices. Then the two shores of d-factor products N_v(T)=prod(T+x_e) have exactly equal additive sums as well as equal overall products for every T. All N_v fit into an Andrica-width window for T sufficiently large. Conversely, fixed even offsets on degree d>=3 with products fitting into such a window for arbitrarily large T must have these first s power sums constant.

Proof: elementary symmetric polynomials e_j are rational polynomials in the power sums, weighted homogeneous of degree j. For j<=d, no monomial can contain two factors P_i of index >s, since 2(s+1)>d, counting repetitions. Thus e_j is a polynomial in the common first s values plus a *linear* combination of higher P_i with coefficients depending only on common values. Each higher P_i has equal total on the two shores, since every named edge contributes once to each. So every coefficient of sum_v N_v(T) is equal on both shores; product equality is trivial from the edge incidence. Also coefficients of T^d,...,T^(d-s) in every N_v are common, leaving spread O(T^(d-s-1))=o(T^(d/2)). Conversely if first differently valued elementary symmetric coefficient is e_j with j<=s, the spread is asymptotic to |delta e_j| T^(d-j). For j<d/2 this exceeds 2T^(d/2); for j=d/2 (d even) delta e_j is a nonzero multiple of 2^j, >=4 because d>=4, again exceeding 2T^(d/2). A unit square-root width is impossible. Newton's triangular identities then imply the first s power sums must agree. This proves the asserted threshold and exact additive balance jointly, not just leading-order geometry.

The construction also applies to parallel edges provided each is physically named and all resulting vertex factor sets are distinct. A connected carrier ensures no proper multiplicative subtrade once all labels are distinct primes.

## Five-factor: a four-dimensional rotation produces an integer 5×5 two-moment board
For any nonzero vector v perpendicular to the all-ones vector in R^n, R_v=(v·v)I−2vv^T is a scaled orthogonal matrix and preserves ones up to scalar v·v. Compose two such reflections. If A=R_v R_w and K=(v·v)(w·w), then rows and columns of nA−KJ have sum zero and common squared norm n(n−1)K², by direct matrix multiplication. This is an n-dimensional version of Gauss's tetrahedral rotation.

Take n=5,v=(1,2,3,5,−11),w=(2,−3,7,4,−10), K=28480. Divide the centered matrix by20:
```
 5581 -1563 -1782 -1921  -315
 -534  3738  1780  -178 -4806
-1929 -1601  4062 -3235  2703
-1039 -3559   146  5131  -679
-2079  2985 -4206   203  3097
```
All 25 integers distinct; every row and column has sum0 and squared norm40555520. Multiply by the primorial through25 to make all offsets even and the prime tuple admissible (for each small prime they coincide modulo it; for larger primes fewer than p entries). Under Dickson there are infinitely many centers T making all 25 factors prime. The first two moments suffice for degree5; all ten products fit into an Andrica-width interval for sufficiently large T, with exact additive and multiplicative balance and no proper subtrade. This is a conditional five-factor board, not a prime-free interval and not an ultra-rough triprime chart.

## Six-factor: a signed semi-magic square of squares gives degree-three moment control
The 3×3 integer scaled orthogonal matrix
```
 17 -32 -44
-16 -47  28
-52   4 -23
```
has all nine absolute values distinct and every row and column squared norm 3249=57². It is obtained by composing reflections in (1,1,1) and (1,−3,3), then dividing by the common integer entry gcd. Orthogonality verified directly (row and column Gram 3249 I). Replace each of the nine K3,3 edges by a pair of parallel named edges with offsets ±B_ij. Use a common primorial multiple through18 as above. Every vertex now has degree6, with P1=P3=0 by signed pairing and P2=6498 times the square of the common scale. The 18 offsets are pairwise distinct globally. Thus the general theorem applies with s=3, proving exact additive/product balance and Andrica-width geometry. Dickson conditionally supplies all factors as distinct primes. The line products can also be written as three factors T²−x²; the first square-sum equality cancels their leading variation, leaving O(T²) spread against the allowed O(T³). This is the user's square-sum/three-to-six transition in a genuine graph carrier. Because of parallel edges the factor hypergraph is not linear (opposite shores can share two prime factors); do not substitute it for a linear rough triprime obstruction.

Both examples are exact integer boards; prime realization is conditional, not inferred from local residue viability. The general moment theorem is unconditional.

Three separate archive transfers:
* [Complement affine check kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): a fixed diagonal can be controlled by a smaller rank-side observer. Here orthogonality of a frame controls all row and column second moments together.
* [Cubic character orbit transversal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-characters-schur-orbit-transversals.md): literal symmetry upstairs versus marked quotient downstairs. Here the six-edge multigraph is a signed doubling of a three-edge frame, not a claim about three-dimensional Moore graphs.
* [Delayed signed phase rectangle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-schur-signed-phase-rectangle.md): preserve paired signs to cancel the odd register while retaining the even sum. Here the parity pairing is exact at the first and third power sums.
