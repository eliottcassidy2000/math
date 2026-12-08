# The fifth-to-sixth Fermat transition in three geometric readings

The fifth Fermat number is F4=65,537 and the sixth is F5=4,294,967,297 (indexing from zero). This is a failure of prime and straightedge-and-compass closure, not of the binary recurrence or existence as a tournament count. Both rungs have the same single-backward-seam construction. The [F5 tournament factor witnesses](https://github.com/eliottcassidy2000/math/blob/37714ff70b7bf9a97cfb29e4da7e12d3fc3991a0/05-knowledge/results/fermat_factor_split_chan_pak_20261208/README.md) go farther: F5 can also be read as a split witness. F4, being prime, cannot.

## A square-grid transition you can see

For m=2^(2^(k-1)) and k≥1, Fk=m²+1 and the square lattice ideal (m−i) gives a quotient with Fk sites. Horizontal unit translation is addition by one. A quarter-turn i is multiplication by m, since i=m in the quotient. At the fifth rung the Gaussian vector 256−i has prime norm; at the sixth:

    65536−i = (25+4i)(2556−409i).
    N(25+4i)=641; N(2556−409i)=6,700,417.

This is a refinement of [Euler's factor](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf#page=1): 641=5^4+2^4=5·2^7+1. The second equality gives 5^4·2^28=1 mod 641; the first then gives 2^32=−1. In the Gaussian quotient i=154=2^16 mod 641. In the other quotient the quarter-turn is 65536=2^16 mod 6,700,417. The whole square-grid quotient remains a regular periodic quotient, but admits two proper quotient grids. By the Chinese remainder theorem a site is determined by these two addresses. This finite-ring product is not a claim that a flat torus splits topologically into two tori.

As doubling clocks, F4 has order 32 and each F5 factor has order 64. Both F5 components register exactly the same half-turn and quarter-turn. What changes is not the local binary clock, but the independent quotient address lost by keeping only the clock.

The triangular and hexagonal grids share the Eisenstein translation lattice. It reads the same factors differently: 641 is inert (2 mod 3), while 6,700,417 splits (1 mod 3), with the explicit norm 517²−517·2808+2808². The inertness test follows from x²+x+1 having no root over F_641. Thus the split has an exact square-grid realization, not a claim that all three tilings see the same factor directions.

## Where global polygon construction breaks

The real cyclotomic field has degree phi(Fk)/2. At F4 that is 2^15, and Gauss–Wantzel gives a straightedge-and-compass construction. At F5 it is 2^13·(3·5·17449). A tower of quadratic constructions cannot supply any of those odd factors. The exact Pépín reader 3^((F5−1)/2) already fails in both quotient fields: it is 357 mod 641 and 3,623,886 mod 6,700,417, neither −1. The orders of 3 there are 640=2^7·5 and 558368=2^5·17449. Thus iterating squaring cannot erase the odd parts. At F4 the order of 3 is 65,536 and its half-return is −1. See [Gauss–Wantzel and the 65,537-gon](https://alozano.clas.uconn.edu/wp-content/uploads/sites/490/2022/12/amstext35.pdf#page=79).

The odd part is actually useful for tournament symmetry if F5 is used as the *number of cyclic addresses* rather than a Hamiltonian total. At F4 the multiplier group is a 2-group, and any nontrivial subgroup contains its unique element of order two, negation. Negation cannot preserve a skew direction set. At F5 the multiplier u=2,787,373,473 has order 5: it is 357 mod 641 and 1 mod 6,700,417. Its orbits on nonzero differences come in distinct negative pairs; otherwise iterating an odd-order multiplier would identify a nonzero residue with its negative. Choose one orbit in each pair to get a circulant tournament preserved by a nonidentity multiplier. This freedom need not be used: the consecutive half-interval direction set has trivial multiplier stabilizer (its overlap with its translate is maximal at exactly ±1 among nonzero shifts). An impossibility for polygon construction therefore appears as an extra possibility for cyclic tournament structure. This does not change exact-count fiber rigidity or make a circulant on billions of vertices into a small count witness.

## What the plane-to-sphere comparison does and does not say

The [older 3-to-5 tiling note](https://github.com/eliottcassidy2000/math/commit/aef43264516c2c3d7f9fb0e3b863d9a9051ae191) compares the fixed square with the triangular/hexagonal dual pair, and the fixed tetrahedron with two Platonic dual pairs. A uniform {p,q} cellulation obeys V=2E/q, F=2E/p, so chi=E(2/p+2/q−1). Equality gives the three flat regular tilings {3,6},{4,4},{6,3}; positive defect on the sphere gives just {3,3},{3,4},{4,3},{3,5},{5,3}, with p,q≥3. The local tile rules can survive while the global surface condition changes. A trivalent spherical shell with only pentagons and hexagons must have precisely 12 pentagons, since sum_f(6−p_f)=12. Pure hexagons never close to a sphere in that regime. [Regular tessellations across the three geometries](https://www.mdpi.com/2073-8994/16/2/141).

The common principle is to retain the global invariant the local recipe does not see: Euler characteristic for the surface, odd cyclotomic degree for the polygon, and address-factor data for the tournament. The five Platonic solids do not bound the number of Fermat primes; the Fermat-prime question after F4 is still open.

Run `node replay.js` to verify the exact integer, modular and Gaussian data.
