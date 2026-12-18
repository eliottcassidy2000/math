# Square totals on hexagonal Farey edges have density zero, uniformly in short windows

[Cauchy's quartic criterion](https://github.com/eliottcassidy2000/math/blob/dbb4448e679c66160c557e70c3455cbb6e18b4a3/research/cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md) says that a determinant-one edge with hexagonal norm labels summing to k² exists iff k is even and k⁴−3 is a sum of two squares. The fixed norm-3 ray gives an infinite Pell family. The full set of square roots k, however, has the upper bound **O(H/√log(2H)) in every interval of length H**, independent of the starting point. This counts admissible k, not the total number of edges with multiplicity. It is not an asymptotic or a lower bound.

## Exact one-prime veto

For p≡11 mod 12, p≡3 mod 4 and 3 is a nonzero square by quadratic reciprocity. Fourth powering on F_p^× has kernel of size two and image exactly the squares. Thus k⁴=3 has precisely two roots mod p; each lifts uniquely mod p² as 4k³ is nonzero. Every other lift of either root forces v_p(k⁴−3)=1, impossible for a sum of two squares: a prime 3 mod 4 dividing x²+y² must divide both x,y. So we can delete exactly 2p−2 classes mod p² at each of these primes. Conversely for primes p≡3 mod 4 other than 3 and the class 11 mod 12, this quartic has no roots. At p=3 a multiple of 3 is forbidden, and k odd is already forbidden by the parity check; ignoring both only enlarges the upper sieve.

Small residue fixtures (mod p; lifts mod p²):
- 11: roots 4, 7; lifts 40, 81; 20 vetoed classes.
- 23: roots 4, 19; lifts 96, 433; 44 vetoed classes.
- 47: roots 23, 24; lifts 822, 1387; 92 vetoed classes.
- 59: roots 15, 44; lifts 1136, 2345; 116 vetoed classes.
- 71: roots 16, 55; lifts 16, 5025; 140 vetoed classes.
- 83: roots 30, 53; lifts 3041, 3848; 164 vetoed classes.

## Uniform sieve with the square-lift exceptions retained

For a squarefree d built from the primes 11 mod 12, require the deleted condition at every p|d. CRT gives ρ(d)=∏(2p−2) classes mod d². The count in an arbitrary interval of length H is Hg(d)+O(ρ(d)), with g(d)=ρ(d)/d². Apply the Selberg square with weights λ_d supported on d≤D, λ₁=1; it is one on survivors and nonnegative otherwise. Its main quadratic form is ∑λ_dλ_e g([d,e]). Put h(p)=1/g(p)−1, extended multiplicatively to the squarefree support, and G(D)=∑_(d≤D)1/h(d). Using g([d,e])=g(d)g(e)/g(gcd(d,e)) and expanding the last reciprocal as ∑_(s|gcd)h(s) diagonalizes the form as ∑h(s)y_s² with y_s=∑_(s|d)g(d)λ_d. The choice y_s=μ(s)/(G(D)h(s)) gives main term H/G(D) and λ₁=1 by inversion. Inverting at d yields
`|λ_d| = [g(d)h(d)G(D)]⁻¹ ∑_(m≤D/d,(m,d)=1) 1/h(m) ≤ 1`.
For the inequality, G(D) contains all terms tm for t|d and those m, and ∏_(p|d)(1+1/h(p))=1/(g(d)h(d)). Thus the total error is at most O(∑_(d,e≤D) ρ([d,e]))=O(D⁴ log² D), since ρ([d,e])≤d e τ(d)τ(e).

To see G(D) ≫ √log D, take z=D^δ for a sufficiently small absolute δ>0. The unrestricted subset product over those primes up to z is ∏(1+1/h(p)) and is ≍√log z by [Williams's Mertens theorem for arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf): its log differs by O(1) from 2∑_(p≤z,p≡11 mod 12) 1/p. Normalize terms of the product as weights on subsets. The mean log of the squarefree product of a subset is ∑g(p)log p ≪ log z by the elementary Chebyshev bound and partial summation. Choose δ so the mean is at most (log D)/2. Then at least half the product weight belongs to products ≤D, hence belongs to G(D). Taking D=floor(H^(1/5)) proves the displayed uniform estimate.

The proof follows the same logical pattern as the [Collatz valuation-one exponent sieve](https://github.com/eliottcassidy2000/math/blob/5b1004c9f94db6ad6e29358b9131241413700c2a/research/littlewood-collatz-cheap-gap-successor-2340-exponent-sieve.md): only the exceptional lifts can survive a named prime. The density exponent here comes from two vetoed roots at a quarter of the primes in the k-variable, not from a Collatz exponent law or a Gauss-circle discrepancy estimate.
