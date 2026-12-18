# Square totals on the hexagonal Farey boundary form a sparse set

Let S(X) count positive k≤X such that two determinant-one hexagonal Farey rays have squared norms adding to k². The [exact integer criterion](https://github.com/eliottcassidy2000/math/blob/dbb4448e679c66160c557e70c3455cbb6e18b4a3/research/cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md) is that k is even and F(k)=k^4−3 is a sum of two squares. It also supplies infinitely many examples by keeping the norm-3 ray. The new upper bound is
```
S(X) = O(X / sqrt(log X)).
```
In particular, those infinitely many Pell examples do not give positive density. The bound counts distinct square **roots** k, not ray pairs or norm pairs with multiplicity. It is only an upper bound; no asymptotic or positive lower density on the logarithmic scale is asserted.

## The first extra digit is essential

Among odd primes p≡3 mod4 other than 3, F has roots precisely at p≡11 mod12. The fourth powers in F_p^* are exactly the squares because p−1 has only one factor of two, and (3/p)=1 precisely at those primes in the 3 mod4 class. There are exactly two roots and both are simple. Each lifts uniquely to p², so the exact valuation-one veto is a union of **2(p−1)** residue classes modulo p². This is a valid sieve because a prime 3 mod4 can occur in a sum of two squares only with even exponent. Rejecting all roots modulo p would be incorrect. For example the roots modulo 11 are 4 and 7, but their lifts 81 and 40 modulo 121 must not be rejected by the valuation-one test. The entire odd-valuation veto at p has p-adic measure 2/(p+1), by summing the two simple branches at depths 1,3,5,… . At p=3 the single class k≡0 mod3 is excluded by valuation one.

## Upper sieve with the squared CRT moduli

Here is the error calculation, since treating the moduli as p rather than p² gives the wrong remainder. Write g(p)=2(p−1)/p² for primes p≡11 mod12, and extend multiplicatively to their squarefree products. For any such d, an integer k belongs to every veto class prescribed by the primes of d exactly in ν(d)=d²g(d) residues mod d², by CRT. The count up to X is Xg(d)+O(ν(d)). To upper-bound the integers surviving the primes up to z, take real weights λ_d supported on their squarefree products d≤z, with λ_1=1. Majorize the survival indicator by the square of the sum of λ_d over the veto products of k. The main quadratic form is
```
Q = ∑_(d,e) λ_d λ_e g(lcm(d,e))
  = ∑_r h(r) (∑_(r|d) λ_d g(d))²,
h(p)=1/g(p)−1.
```
Define G(z)=∑_(r≤z) μ(r)²/h(r), restricted to the same supported primes. Prescribe the inner sum as μ(r)/(h(r)G(z)), and recover λ_d by Möbius inversion. This gives λ_1=1, Q=1/G(z), and
```
|λ_d| ≤ 1/(g(d) h(d)) = ∏_(p|d)(1−g(p))^−1 ≤ d.
```
For the first inequality, after inversion the remaining numerator is a subsum of G(z). Thus even the crude remainder, summed over d,e≤z, is O(z^8) using ν(lcm(d,e))≤z^4. Set z=X^(1/10). This is the usual lambda-square argument, spelled out here to handle the squared moduli.

To see G(z)≫sqrt(log z), take primes up to Y=z^δ with fixed sufficiently small δ>0. The total product mass of their squarefree products under weights 1/h is ∏_(p≤Y,p≡11 mod12)(1−g(p))^−1. In its normalized product distribution p is included with probability g(p). The expected log of the product is at most ∑_(p≤Y)2 log p/p=O(log Y), by the Chebyshev bound and partial summation. Choose δ so this is at most half log z. Markov's inequality leaves at least half the product mass on products ≤z, all counted by G(z). Finally [Williams's Mertens theorem in arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) gives product growth of order (log Y)^(2/φ(12))=sqrt(log Y): replacing (1−1/p)^−2 by (1−g(p))^−1 changes it by a convergent nonzero factor. The final count is at most X/G(z)+O(z^8), as required.

This is an upper sieve for a single common quartic witness, not a Gaussian circle bound. The dimension 1/2 comes from **two liftable root branches at one of the four reduced classes modulo 12**, not from a geometric cap area.
