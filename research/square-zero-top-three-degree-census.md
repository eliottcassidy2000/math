# Exact top-three-degree multiplication law in every square-zero axis count

Generalizes the [six-axis cubic correction](https://github.com/eliottcassidy2000/math/commit/f6e2af14236fb3cd90a5506f864eeb1552724def). Let q be a power of two and let R be the d-axis square-zero algebra, d>=5. Consider multiplication on the maximal ideal by X=C+U+V+W in degrees d−3,d−2,d−1,d, with C nonzero. Define K=ker(C·:R_1→R_(d−2)), h=dim K. The exact rank is

    2(d−h)+1+rank(B_U|K),
    B_U(v,w)=[top](U v w).

Multiplication by C from degree 3 surjects onto degree d by the perfect pairing. Quotient out this top direction. The degree-one to degree-(d−2) map remains A; the degree-two to degree-(d−1) map is its dual by the top pairing. The only surviving higher contribution is U from degree one to degree d−1. Eliminating the image and source of A leaves U restricted to K and projected to coker A*, canonically K*. Its rank is the displayed alternating correction. All alternating forms on K occur uniformly when U is uniform, since U is dual to a 2-form. The two higher jets V,W have no effect on this rank.

## Exact cubic-dual kernel census without loop search

Let k=d−3. For an h-dimensional subspace H of linear forms, the subspace of C satisfying H⊆ker(C·) has dimension binom(d−h,k−h) if h<=k, and zero otherwise. Indeed choose the first h generator coordinates to span H. The coefficient test for multiplication by each of those generators requires every supporting monomial of C to contain all h coordinates. Thus let D_h count nonzero C with exact kernel dimension h. On counting pairs of C and included h-planes,

    sum_(j=h)^k [j choose h]_q D_j = [d choose h]_q (q^binom(d−h,3)−1).

This triangular relation determines all D_h by subtraction over the integers, no explicit orbit classification. For d=6,q=2 it gives D_3=1395, D_2=0,D_1=54684,D_0=992496. For each h, split its D_h cubics by the exact alternating-rank census on K and multiply by q^(binom(d,2)−binom(h,2)+d+1) for the free quartic-complement and the top two jets (here “quartic” means degree d−2 in general). This gives the exact rank histogram for this leading stratum at every d and q of characteristic two. It does not classify lower-leading-degree strata.

Connections: [the residual matrix-product model](https://github.com/eliottcassidy2000/math/commit/212fb6437b4223be7e6c7becb383dc3ba6a1334a) motivates keeping the final quotient explicitly; [the signed Bockstein ladder](https://github.com/eliottcassidy2000/math/commit/0a88b8cbbb694f674ee304b70531fad1ec675304) similarly distinguishes the visible first class from its obstruction; [the labelled split-reserve theorem](https://github.com/eliottcassidy2000/math/commit/8529647931db402ad6dd67f21d4cf86d996a41eb) explains why a named kernel matters rather than just a dimension. This is a pure algebraic count, not a cryptanalytic or absolute-shtuka claim.
