# The determinant price of an integral Tate comparison is a tree distance

This extends the [polarized Tate boundary checkpoint](../05-knowledge/results/absolute_shtuka_integral_research_20261209/README.md) and the [finite dyadic isomorphism test](tate-dyadic-unmarked-wild-comparison-sharp-height.md) from invertible pairings to **noninvertible integral comparisons of prescribed determinant**. It uses [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf) and Kummer theory. The setting is a finite extension K of Q_p, two split Tate curves E_q and E_q′ over K, full p-adic Tate modules, and a fixed common target for the alternating pairings. These are Galois-module comparisons, not an assertion that every integral p-adic map is an algebraic isogeny.

## Full lattice and exact determinant coset

Write the pro-p completion of K× additively as Z_p (valuation) ⊕ Z_p^[K:Q_p] ⊕ Z/p^s, choosing a uniformizer, a free unit frame and a generator of the p-power roots of unity. Write the Kummer coordinates of q_i as (m_i,t_i,ε_i) with m_i>0, r_i=v_p(m_i) and u_i=m_i/p^r_i. A nonzero-determinant G_K map from the first Tate module to the second exists iff t_i/m_i=t_j/m_j.

More precisely, set
- a₀=p^max(0,r_j−r_i) u_j,
- d₀=p^max(0,r_i−r_j) u_i,
- e₀=max(0, s−v_p(a₀ε_i−d₀ε_j)).

The valuation in the third line can be capped at s, making it independent of the chosen torsion lifts. The complete determinant set, when the slopes agree, is

    a₀ d₀ · p^(2 e₀) · { x² : 0≠x ∈ Z_p }.

In symplectic frames the Tate-module representations are [χ,z_i;0,1]. The lower-left comparison entry c satisfies c(χ(g)−1)=0 for all g, and χ is nontrivial over a finite extension of Q_p, hence c=0. The upper-right equation has an integral solution b exactly when a[z_i]=d[z_j] in H¹(G_K,Z_p(1)). Taking valuations first forces (a,d)=x(a₀,d₀), and primitivity of that pair gives x∈Z_p. The free unit coordinate gives the stated slope test and the torsion coordinate is killed exactly when p^e₀ divides x. Conversely each x passing these tests gives an integral coboundary b and an upper triangular comparison of determinant ad. Its cokernel length is v_p(ad), by Smith normal form. The pairing multiplier is ad, not its square root or just its valuation.

## The comparison graph is the p-adic ball tree on each slope fiber

For each marked q_i form the ball

    B_i = ε_i / m_i + p^(s−r_i) Z_p ⊂ Q_p.

Changing the torsion lift changes the center by an element of the ball's radius lattice. In the inclusion tree of such balls the smallest ball containing B_i,B_j has exponent k=min(s−r_i,s−r_j,v_p(ε_i/m_i−ε_j/m_j)). Therefore the distance is s−r_i+s−r_j−2k. Substituting the definitions above gives exactly

    minimal cokernel length = |r_i−r_j|+2e₀ = dist(B_i,B_j).

The unsigned tree distance does not recover the unit squareclass a₀d₀. A candidate comparison must keep that determinant label too. Conversely, within a slope fiber, there is no other constraint on this integral determinant set. Geodesics in the ball tree are a distance interpretation, not a claim that every ball on a geodesic is realized by an intermediate Tate curve of matching slope.

## Two sharp separations

Over Q₂ the two parameters q=2 and q′=−2 have identical thickness, free unit slope and rational p-adic representations. Their balls 0+2Z₂ and 1+2Z₂ are siblings. The least integral determinant index is 4; there is no index-2 comparison. In contrast q=2 and q′=18 have identical thickness but different free unit slopes, so not even a rational p-adic comparison exists. To see the slope difference, 9 is neither 1 nor −1 in Q₂ and has nonzero free unit coordinate. Finally, q=2 and q′=6 share thickness but not free slope either; full unit data cannot be replaced by reduction type.

There can also be a unit obstruction with distance zero. Over Q₂ take q=2 and q′=8. Both torsion labels and both r_i are zero; determinant units are precisely 3 times the square units, so these lattices admit an integral isomorphism but none preserving the common alternating pairing.

The formula explains the loss in the original boundary example p and p^(p²): their ball exponents differ by two (torsion coordinate zero). At the missing coefficient prime their least index is p², although one rational quasi-isogeny gives polarized isomorphisms at all other coefficient primes. This supplies an actual local modification score for the proposed framework. It does not identify a global shtuka, a compatible archimedean determinant norm, or a Stepanov height theorem; the ball distance measures v_p(m), not the real magnitude of the integer thickness m.

Exact finite coordinate replay: 10,040 pair checks and 621,344 triangle checks, in characteristics 2, 3 and 5 with several torsion depths. The formulas above prove all cases.
