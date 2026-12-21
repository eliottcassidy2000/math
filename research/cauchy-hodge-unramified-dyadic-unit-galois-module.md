# The marked Galois action on unramified dyadic crossed units

Cauchy, 2026-12-21. [Euler's wild ternary transvection](https://github.com/eliottcassidy2000/math/blob/24f8c8f296a34b54cff582bd54c7289f68a40bda/research/euler-hodge-wild-cyclic-unit-galois-transvection.md) keeps a named Galois mark rather than just the order of the unit group. Here is the complementary all-precision dyadic answer for an **unramified cubic field**, in the [odd-slope crossed order](./cauchy-hodge-dyadic-relative-units-arbitrary-odd-slope.md). At e=v₂(λ−1), the relative unit group with its arithmetic Frobenius σ splits equivariantly as
     
    C₇ × (Z/2^e Z)× × (Z₂[ζ₃]/2^(e−1), +).
     
On these three factors, σ acts respectively by squaring, identity, and multiplication by ζ₃ (choosing the root to match the named generator). The last factor is zero at e=1. Thus precisely 2^(e−1) units are fixed, and every other Frobenius orbit has length three. The same decomposition keeps the full principal-depth filtration.

## The shallow step is the only place needing a separate argument

The twisted ratio identifies the relative group with (O/2^eO)× and commutes with σ. The Teichmüller factor has order seven and σ acts by the square. On principal units 1+2O the norm lands in 1+2Z₂, and a rational unit has norm equal to its cube. Cubing is an automorphism of 1+2Z₂ (including its order-two root), so the scalar factor splits canonically by norm. Write N for the principal norm-one group and N_j=N∩(1+2^j O).

At depths at least two, log identifies N_j with 2^j ker(Tr:O→Z₂). The outstanding issue is to compare N with N₂ without discarding the first dyadic digit. Reduction of 1+2x modulo four identifies N/N₂ with the trace-zero plane in F₈: the image is contained there by the norm expansion, and any such unit can be corrected to norm one by a rational scalar congruent to one mod four. In the same coordinates the squaring map from N/N₂ to N₂/N₃ is x↦x+x², since (1+2x)²=1+4(x+x²). This maps the trace-zero plane to itself and is invertible there: its kernel on F₈ is F₂, disjoint from that plane except at zero. Also N₂²=N₃ by log. Therefore N²=N₂, and the square map is injective on N because −1 has norm −1. Squaring is an equivariant isomorphism N→N₂ and gives N_j=N^(2^(j−1)) for all j≥1.

On the trace-zero lattice σ satisfies σ²+σ+1=0. The polynomial is irreducible mod two, so Z₂[ζ₃] is the unramified quadratic integer ring, and the trace-zero lattice is a free module of rank one over it. This proves the displayed finite decomposition and shows that σ−1 is a unit on the moving module at every depth. On C₇ the same kernel is trivial. Thus all fixed units are the rational scalar units, giving the exact orbit count.

The contrast with the cyclic wild transvection is structural: the dyadic moving part splits off at every precision because the norm degree three is odd, and Frobenius has no nonzero fixed residue on it. This is a marked coefficient-order comparison, not a statement about geometric cycle images.
