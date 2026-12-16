# A mod-nine table seam certifies Collatz descent and has an exact avoidance rate

Use the [two signed multiplication-table rails](https://github.com/eliottcassidy2000/math/blob/b239db17011067339a00f829a4129c67739b95b4/research/collatz-two-table-rails-exact-literal-overlap-and-quotient-seams.md) with table label m=4n−e at n>0, e=±1. At an odd state write k=v₂(3n+e), n'=(3n+e)/2^k and M=4n'−e. The named ring seam for the compressed odd-to-odd edge is gcd(m,M)=gcd(m,|2^k−7|).

## A quotient that really forces a descent

If q=gcd(m,M) is not 1, 3 or 5, then k≥4, since k=1,2,3 have |2^k−7|=5,3,1. In particular 2^k≥q+7, and
```
n' <= (3n+1)/(q+7).
```
A common mod-9 quotient gives n'≤n/4. A quotient containing a prime other than 3 or 5 forces k≥6, since k=4,5 have 2^k−7=9,25; it gives n'≤n/16. These are local forward certificates, not evidence that the route always takes one. A quotient recovered merely by comparing remote endpoints may fail to survive the intervening arrows and is not covered by this claim.

Focus on q divisible by 9. On the plus rail this occurs exactly when n=7 mod 9 and k=4 mod 6. The conditions use n≡1/4 mod 9 from the table label, and the fact that 2 has order 6 modulo 9 and 2⁴≡7. The odd image then stays 7 mod 9: the event is a *particular self-loop* of the residue graph. The minus rail is obtained in this description by replacing n by −n modulo 9. Small examples are plus 133→25, table labels 531→99, and minus 155→29, labels 621→117.

## An exact killed chain, not an independence assumption about integer orbits

For density of finite prefixes among positive odd starts, the successive halving exponents have product law Pr(k=j)=2^(−j), by the elementary 2-adic branch cylinders. Specifically a finite word k₁,...,k_R fixes one odd class modulo 2^(1+sum k_i), by solving the affine odd-to-odd branches from the last oddness condition backwards; the odd coefficients are 2-adic units. The starting residue modulo 9 remains independent of this entire finite word by CRT. This is the vertex-odd form of the [Bernstein–Lagarias 2-adic parity coding](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), not a claim of independence between residue visits. Natural densities here follow by first truncating the exponents for a fixed R, then sending the truncation to infinity. The omitted measure goes to zero by the finite-cylinder count.

After one odd step n is a unit modulo 9. On the plus rail lump the residue classes as A={1,4}, B={2,5,8}, C={7}. Unkilled transitions within a lump have the same law because 3n+1 depends only on n mod 3. The probabilities of k classes j=1,...,6 are 2^(6−j)/63. Delete the event at C with k≡4 (mod 6). The substochastic transition matrix (rows are present lump, columns next lump) is exactly
```
       [ 17  42  4 ]
K=1/63 [ 20  42  1 ].
       [ 17  42  0 ]
```
For example the transition to B has probability 2/3 everywhere (odd k), and A→C needs k≡4, B→C needs k≡0. The initial nonunits modulo 9 enter these three states after one step; the same lump calculation applies to their first transition separately. Conditional on any nonzero nonnegative distribution already on the unit states, the surviving mass after R transitions is asymptotic to a positive constant times ρ^R by Perron–Frobenius. For the numerator matrix the characteristic polynomial is
```
λ³ − 59λ² − 236λ − 504.
```
Its Perron root divided by 63 gives ρ≈0.9981049362. An elementary uniform bound without any eigenvalues is (1−4/3969)^floor(R/2): within two steps every current state has probability at least (1/63)(4/63) of this certificate. For any fixed J, density one of positive odd starts eventually see at least J of these named local descents, by iterating the two-step bound over finite cylinders. Do not infer a natural-density assertion about the intersection of all those events, or a contraction below the original seed.

## The same certificate also damps the still-unseen multiplicative mass

Weight a step of exponent k by 3/2^k, leaving aside the additive correction. Under the same finite-cylinder law the unconditioned mean factor is exactly 1: sum 3·4^(−k)=1. The weight-integral of the product of factors over words avoiding the mod-nine certificate is nevertheless governed by the smaller substochastic matrix
```
           [ 771  3276  48 ]
K_w=1/4095 [ 816  3276   3 ].
           [ 771  3276   0 ]
```
The normalized k-class weights now are 3·4^(6−j)/4095. The characteristic polynomial of the numerator is λ³−4047λ²−194256λ−7076160, and its Perron rate after division by 4095 is approximately 0.9999660512. This statement concerns the *homogeneous multiplier* of the paths where the seam has not appeared. It does not control the accumulated affine offsets or rule out exceptional starts. The [same-address descent register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) explains why that distinction matters: a small multiplier means little for a specific orbit unless the offset is also paid.

Thus the overlap supplies a checkable contraction and a sharp finite-prefix avoidance law. The positive-integer Collatz conjecture remains open in this construction.
