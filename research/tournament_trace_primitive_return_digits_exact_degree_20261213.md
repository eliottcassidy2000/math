# Primitive return digits recover the degree lost by the tournament trace

Let A be the adjacency matrix of a marked n-vertex tournament. Write T_m=tr(A^m) and let N_m be the number of primitive closed directed walks of length m modulo cyclic rotation (primitive means not a proper power). Presentation starts are counted in T_m but not N_m. Then T_m=sum_(d|m) d N_d.

## Integral p-typical read

For p prime, p not dividing u, and a>=1, the quantity

    D_(u,a) = (T_(u*p^a)-T_(u*p^(a-1)))/p^a
            = sum_(d|u) d N_(d*p^a)

is a genuine integer for every tournament. The unramified first row is T_u=sum_(d|u)dN_d. Möbius inversion in u recovers each primitive N_(u*p^a) with only division by u, a p-adic unit. Thus the differences before dividing distinguish higher return layers which vanish in a trace at fixed precision. To compute D modulo p^r from rounded traces, one needs precision p^(r+a); this is not recovery from the old rounded observation.

This complements the [fixed-precision stabilization of traces](https://github.com/eliottcassidy2000/math/commit/ca7c0576a8e0e663501767a8a4c999aeb12459f0). The relevant graph data are counts of primitive return orbits with multiplicity p^a stripped, not the overall trace.

## Sharp edge degree even after reducing the extracted digit mod p

For m=u*p^a, 3<=m<=n, both N_m and D_(u,a) have the following exact multilinear degree in the independent Boolean arc bits, over F_p:

    m       if m is even and p is odd,
    m-1     if m is odd or p=2.

Each primitive candidate necklace is represented by the product of its required arc indicators. If it requires incompatible arcs its term is identically zero; repeated identical requirements collapse on the Boolean cube. This gives an integral polynomial of degree at most m. In degree m every used unordered edge is different; necklace reversal negates all top signs if m is odd and pairs all even-m contributions in the mod-2 case. Reversal cannot fix a necklace using each edge only once. Hence the asserted degree upper bounds.

For even m at odd p use the edge monomial of a simple m-cycle, whose coefficient is +/-2 from its two orientations. For the m-1 bound choose the edge monomial of a simple path on m vertices. Any closed walk of m steps contributing this monomial has only one extra edge; it must join the endpoints of the path (they are the two odd-degree vertices in the path-edge graph). Consequently only the two oriented simple cycles contribute. On the unused closing edge their constant terms are complementary (one is 0, one is 1). Exactly one contributes to the path coefficient, giving +/-1. In D all proper-d terms have strictly smaller degree and the leading coefficient of N_m is multiplied by u, a unit mod p.

Thus the apparent low-degree regime is an exact statement about forgetting deeper primitive layers. The normalized marked digit restores degree growing on the whole p-power ray as long as the board supports that many vertices. No claim about absolute shtukas, analytic positivity, or arbitrary trace powers is required.
