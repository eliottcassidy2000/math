# The Singer mirror is an orientation cube on the pencil

This extends the [paired multiplier cubes and arithmetic blue strands](../fermat_multiplier_fractal_blue_20261208/README.md), [the two odd-coordinate charts](../brick_moves_odd_coordinates_20261113/README.md), and the [Fano–Paley Collatz comparison](https://github.com/eliottcassidy2000/math/commit/2d1b063bfb14b17b564d7b421e28325329e2e6e6). The projective clock is [Singer's cyclic model](https://doi.org/10.1090/S0002-9947-1938-1501951-4).

## The exact dictionary

Let K=F_(q³) and k=F_q, and represent the points of PG(2,q) by K* / k*. This is the cyclic Singer clock of length N=q²+q+1. Mark O=[1] (the origin of the exponent clock; sign labels from another chart need not be the same). Singer reflection I([x])=[x^(-1)] is exponent negation. Let L_x be the line through O and [x]. Then

    [x] ≠ O  ↔  (L_x,L_(x^(-1))) is an ordered pair of distinct pencil lines.

This is a bijection, not just a cardinality match. A nontrivial x has degree three over k, so 1,x,x^(-1) are linearly independent (otherwise x satisfies a quadratic). Thus the pair of lines differs. On a fixed source line through O, choose u of degree three and write its noncentral points uniquely as [u+t], t∈k. If the minimal polynomial is X³+aX²+bX+c, multiplying u+t by

    u²+(a−t)u+(b−at+t²)

gives a nonzero scalar, by division of the polynomial by X+t. Modulo the line k·1, the inverse therefore has direction u²+(a−t)u. These run through the other q pencil directions once each. Inversion reverses the ordered pair, so the q(q+1)/2 mirror pairs are literally the edges of K_(q+1).

For the Fano plane the three lines through the center are three two-point additive shelves; choosing the nontrivial within-line switch is canonical at q=2. The cyclic mirror has no within-line pair and instead gives the three edges of K₃. At q=4 there are five shelves of four points and the cyclic pairs are the ten edges of K₅. A pairing inside a shelf is not canonical at q=4; one may choose a fixed-point-free involution on each shelf. Although the Singer group of order 21 **does** contain order three, the inverse-line separation still holds. Its cause is degree three, not absence of order three in the clock.

## An actual isomorphism of orientation cubes, but not of Hamiltonian values

A sign choice for each Singer mirror pair is simultaneously a circulant tournament on the N addresses and an arbitrary labeled tournament on the q+1 pencil lines: choose the direction of the corresponding edge. Thus the two labeled presentation cubes (with one-pair flips) are exactly isomorphic. There are 8 presentations at q=2 and 1024 at q=4. This does not identify their vertex relabeling actions or the repository's full fixed-Hamiltonian-path blue/black metagraph.

The discrepancy is already quantitative at q=2. The six transitive orientations on the three pencil lines correspond to 175-path circulant tournaments; the two cyclic orientations to 189-path circulants. The actual path counts on the pencil are 1 and 3, not 175 and 189. For any Singer circulant on N addresses the constant unit strides alone give at least Nφ(N)/2 Hamiltonian paths, so on the 7 and 21 clocks even the lower bounds are 21 and 126. This cannot be a count-preserving reduction of Chan–Pak.

The Frobenius map x→x^q does transport exactly across the dictionary: it maps each marked line to its image and acts on the Singer clock by multiplying the exponent by q. At q=2 it rotates the three pencil labels; the two invariant orientations are the two cyclic triangles (on Singer labels, the two Paley orientations). At q=4 it fixes two of the five labels and cycles the others, so it fixes exactly 16 five-label tournaments: one bit for the directed triangle, one for each of its two contacts with the fixed labels, and one for the edge joining the fixed labels. This gives a physical lift of the multiplier-stratum count.

If one chooses an additive-style pairing within each pencil line, alternating it with inversion is the transition system of the complete graph: follow an edge across the mirror, then take the locally paired edge at its destination. At q=2 this gives the two oriented traversals of the one triangle. At q=4 the 3^5=243 local pairings give undirected circuit length types 10, 3+7, 4+6, 5+5, 3+3+4 with multiplicities 132,60,30,6,15. Thus “two mirrors” can be read as a finite composition system with explicit return types, not two names for the same involution.

## The exact overlap with the forbidden coordinates

The q=2 and q=4 pencil sizes give

    7 = 2·3+1,    21 = 2·10+1 = 2·11−1.

The numbers 3 and 10 count edges of the two induced complete graphs. Adding one gives the marked-center conventions 4 and 11 of the shifted chart. Moreover, on the specific multiplicative chain 7·3^j, these are **the only** projective orders q²+q+1: if 3 divides q²+q+1 then q≡1 mod3, and substituting q=1+3t shows v₃(q²+q+1)=1, never ≥2. The remaining equations at j=0,1 give q=2,4. This supplies a real independent model of why the 7-chain can stop having these two obstructions at 63. It does not transfer the obstruction: e.g. q=8 gives a 73-point Singer plane and the [73-path tournament ray](../chanpak_prime_geometry_harmonic_19_37_20261208/README.md) already realizes 73.

The elementary reciprocity reading has two layers. The reflection on cyclic addresses swaps (N−1)/2 pairs; its permutation sign is (−1)^((N−1)/2), the supplement (−1/N) in Jacobi notation, so it is odd at 7 and even at 21. There is also a prime-factor test: if p≠3 divides q²+q+1, q has exact order 3 mod p; equivalently the two nontrivial cube roots exist mod p, or (−3/p)=+1. This is the quadratic reciprocity statement (−3/p)=(p/3), equivalently p≡1 mod3, and p=3 is the separate single-factor case above. Neither permutation sign nor the Jacobi symbol retains the ordered pair of actual pencil lines, which is precisely the data needed for the exact orientation-cube dictionary.

Next test: find an additional marked tournament structure that is forced for Hamiltonian counts 7·3^j and transports to the degree-three inversion dictionary **in the absence direction**. The exact overlap on that chain and the explicit failure to preserve H identify both the incentive and the missing step.

Run replay.js for the two field models, path counts at 7, Frobenius fixed strata, and the two-mirror transition census.
