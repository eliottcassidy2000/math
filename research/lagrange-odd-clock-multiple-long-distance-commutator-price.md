# Several long distances can make a smaller shared-bit witness

Extend [Gauss's exact single-distance price](https://github.com/eliottcassidy2000/math/blob/340f34130c4278b83d663b8a43b792ec057033cb/research/gauss-odd-clock-single-distance-shared-commutator-exact-price.md). Fix odd ℓ and choose any nonempty set of **even** circular distances d=2s among the 2ℓ names. Require all marked commutators at those distances to equal the same central involution z, and every other commutator to vanish. Let
```
 f(X)=Σ_(d=2s selected) (X^s+X^(−s)) mod (X^ℓ−1),
 r=ℓ−deg gcd(f,X^ℓ−1) over F₂.
```
The exact auxiliary carrier order is **2^(2r+1)**, with a rotating automorphism of order dividing 2ℓ. Thus adding more noncommutations can make the exact shared-bit carrier smaller, rather than larger. The even-distance condition is essential to this proof.

## Proof and rotating attainment

Even distances split the binary adjacency into two identical ℓ-circulant shores. Each acts by multiplication by f on the polynomial residue ring. Its kernel dimension is deg gcd(f,X^ℓ−1). The full commutator rank is 2r, so distinct address classes modulo the radical give at least 2^(2r) different central cosets (commute with a named witness), and the central involution costs a factor two.

For attainment, first build one shore with one shared central bit and all ℓ square bits chosen to be ε, where ε is the number of selected distances modulo two. The standard ordered class-two presentation has the ℓ binary marked digits and the central bit; one can realize it by the triangular bilinear carry rule with those diagonal square bits and the lower-triangular commutator bits. Its cyclic rotation τ has order dividing ℓ. The square map on the central radical quotient is the restriction of the quadratic form
```
 q(v) = ε Σ_i v_i + Σ_(edges {i,j}) v_i v_j.
```
On the radical this is a τ-invariant linear form. Since ℓ is odd, averaging over τ sends every vector to its parity times the all-ones vector, so that invariant form is determined by its value on the all-ones vector. There it is zero: there are ℓ edges per selected distance, and ε was chosen to cancel their parity. Thus the radical lifts form an elementary abelian group. Choose a linear retraction of this group onto the marked central bit and average it over τ. Its kernel is a rotation-invariant complement to the bit. Quotient by that kernel to obtain the one-shore carrier of order 2^(r+1), without killing z. Take the central product of two such shores, identifying their bits. The required shift takes even name i to odd name i, and odd name i to even name i+1 (the shore indices are i mod ℓ). Its square acts as τ on each shore, so it is the desired 2ℓ-rotation.

## An infinite cancellation example

Take ℓ=3q, where q>3 is odd and not divisible by three, and choose the three even distances
```
  2(q−1), 2q, 2(q+1).
```
All three exceed (ℓ−1)/2 and are legal long legs below the first winding. On each shore, up to an invertible monomial, the polynomial factors as
```
 f(X) = (X²+X+1)(X^q−1) mod (X^(3q)−1).
```
The factors have no common root because 3 does not divide q. The modulus has no repeated roots because 3q is odd, and both factors divide it. Thus r=2q−2. Any single even-distance choice has rank at least 2q per shore: its greatest possible proper divisor gcd(ℓ,s) is q, attained at s=q. The combined carrier has order 2^(4q−3) rather than the best even single-leg order 2^(4q+1), a factor **16** smaller. For q=5 this uses distances 8,10,12 at ℓ=15 and gives order 2^17, versus 2^21 for the best singleton. The long-leg condition still keeps these commutators out of the pre-winding test budget; a genuine local quotient must still be paired with the auxiliary witness to retain all nonidentities.

The [named kernel receipt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md) distinguishes knowing separate local incidences from knowing their kernel jointly. Here the rank drop is a literal cancellation across three prescribed distances. It is not a minimum-order result for entire marked finite models or a finite-table halting reduction.
