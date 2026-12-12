# Arbitrarily deep CRT repair traps already occur for squarefree b²+1

**Proved, using Iwaniec's quadratic almost-prime theorem.** For every k≥1 and J≥2, infinitely many positive b≡0 (mod 4) have M=b²+1 squarefree such that the balanced integral roots of −1 modulo M², identified up to sign, have at least J distinct strict k-local height minima. At least J−1 are not global minima. In fact the minima can be taken in different components of one common height sublevel, so there is no sequence of k-prime repairs between them that stays under that cap.

A branch has one sign at each prime modulo p². Its height is the absolute value of the even representative in (−M²,M²). A k-prime repair changes at most k signs in some representatives of the two projective branches. This extends [Euler's arbitrary-bank obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797043407282229) and the [finite square-plus-one trap](https://github.com/eliottcassidy2000/math/commit/859e48609f91ebaa3e0faff05f7be2438db0b618). No claim is made that the direct lift attached to b must itself be a nonglobal local minimum.

## 1. Program many phases using b modulo p³

Fix r=8k+1 and m=2Jr distinct primes p≡1 (mod 4), all greater than 100rm. Write P for their product. Use height-circle coordinate u/(2M²) modulo 1 for an even representative u. If its chosen reference root at p is ρ_p modulo p², flipping that sign changes the coordinate by
```
c_p / p²,     c_p = −ρ_p ((M/p)⁻¹)² mod p² .
```
Indeed the ordinary CRT idempotent is (M/p)² times its inverse modulo p²; changing the even representative by −2u times this idempotent implements the flip. Relative to the all-reference root, the effects of a set of flips add on the circle.

Choose unit t_p modulo p² with c_p=−ρ_p t_p^(−2) as close as possible to p²/r in one fixed nonzero residue class modulo p. One can choose any t_p mod p that is a unit as a starting point. Varying its high digit gives every high digit of c_p: the derivative 2ρ_p/t_p³ is a unit mod p. Consequently we obtain |c_p/p²−1/r|≤1/p<1/(100rm).

For b≡ρ_p mod p, the map b mod p³ ↦(b²+1)/p mod p² is a bijection onto all residues. Write b=b_0+ph for fixed b_0≡ρ_p, expand the quotient, and note the unit derivative 2b_0 mod p. Impose (b²+1)/p≡t_p mod p². This independently forces all the old phase increments and makes p divide M exactly once.

## 2. Leave at most two unprogrammed phases, without a prime-values conjecture

Choose b≡0 mod 4. Also enforce g=(b²+1)/P≡2 mod 3: take b≡1 mod 3 if P≡1 mod 3, and b≡0 mod 3 otherwise. Together with the old congruences, these define one progression b=B+12P³n. The quotient g(n) is an integral quadratic of positive leading coefficient and negative discriminant. It has no fixed prime divisor: at 2 and 3 its residues are nonzero; at old p this follows from t_p being a unit, and at any other prime its leading coefficient is nonzero and a quadratic cannot cover all residues (such a prime is ≥5).

By [Iwaniec, Almost-Primes Represented by Quadratic Polynomials, Invent. Math. 47 (1978), pp. 171–188](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/LOG_0016.pdf#page=2), infinitely many values of this irreducible quadratic have at most two prime factors with multiplicity. Since g≡2 mod 3, no such value is a square. Also g is coprime to P. Therefore M is squarefree with all m old primes and at most two new primes. Every prime factor of M is 1 mod 4. The new phases can be entirely arbitrary.

## 3. No winding in the small comparison graph

Work first on the full signed cube, before identifying opposite roots. Let w be the integer number of flipped old coordinates and τ be the complete new-sign vector (≤4 choices). In that layer, every circle coordinate lies within 0.01/r of θ_τ+w/r for a constant θ_τ independent of the old flips. Retain the branches of normalized height at most 0.60/r. They project to states (τ,w mod r). For each τ at most two residues are possible: the radius 0.61/r around 0 covers at most two equally spaced grid points. Thus there are at most eight projected states.

Every move of at most k prime flips gives an integer increment Δw with |Δw|≤k. Between two projected states this integer is unique, since r>2k and Δw is prescribed modulo r by the two residues. Project the sublevel graph with these signed labels. A simple cycle has at most eight edges, and hence its label sum is both a multiple of r and of absolute value ≤8k<r. It is zero. Reverse edges cancel and self-edges have zero increment, so **every closed walk has increment zero**. In particular no path can join retained configurations with exactly the same projected state but two different integer weights.

Fix any one τ and choose a residue h whose grid point is nearest zero. Its distance is at most 0.5/r. All the old subsets of weights h, h+r, h+2r, ... in [0,m] qualify, even with the total phase error. There are at least 2J such weights and therefore at least 2J signed components. The global sign involution preserves the sublevel and the edges. The projective repair graph is exactly the quotient by this involution, so it has at least J components. Take the minimum in each. All distinct projective branches have distinct heights, since their positive balanced representatives cannot be equal. Thus each component minimum is strict against every k-prime move, including moves leaving the sublevel.

The finite graph argument uses only an upper bound q on uncontrolled prime phases. In general it works verbatim with r>2^(q+1)k. In the square-plus-one case the almost-prime theorem provides q=2 without requiring simultaneous prime values. A supplementary exact-integer check tested the no-winding potential on 960 arbitrary four-phase offset grids (k=1,...,12), including a supergraph that allows any projected edge with displacement at most k. The proof does not depend on that check.

## Archive draws

- [Rule 30 one-handle winding cut](https://github.com/eliottcassidy2000/math/commit/394f9247a532e25fe4def811b312e2f430924026): its two apparent wraps cancel in the actual lift. Here closed projected sequences are tested by total integer displacement, not appearance on the residue circle.
- [Erdős #25 higher shared faces](https://github.com/eliottcassidy2000/math/commit/3e3b04b7dbaa435fb8d45b7c03d8d89505d4a899): the support-face method suggested keeping the few uncontrolled coordinates as a full layer index rather than absorbing them into a noise bound.
- [Framed Hurwitz moves for finite étale Frobenius](https://github.com/eliottcassidy2000/math/commit/aefd81cf688eeecfe08b9be1a99edd1d75434420): a double interchange may become trivial only after forgetting the source frame. Here a return in the projected state need not return to the same weight without the no-winding argument.
