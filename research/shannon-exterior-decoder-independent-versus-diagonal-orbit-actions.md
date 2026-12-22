# Same vertex orbit partition, different degree-specific decoder conductor

The [exact free-action ideal](https://github.com/eliottcassidy2000/math/blob/65270fee67d276e9812ea0f1a943aa722c777fb4/research/shannon-poveda-semiregular-exterior-decoder-exact-denominator.md) is not determined by vertex orbit sizes alone when the action is nonfree. This gives an exact control for actual tournament-stabilizer comparisons.

Let p be prime, r>=2, and partition rp vertices into r disjoint p-cycles. Let G=(C_p)^r act by rotating each cycle independently; let D=C_p be the diagonal subgroup simultaneously rotating all cycles. Both groups have exactly the same vertex orbit partition. Write C_k=Λ^k R^{rp}, Z_k=ker ∂ for the augmented simplex complex. Then for every 1<=k<rp:

    I(D,k) = (p/gcd(p,k))R,
    I(G,k) = pR.

Here R is any commutative coefficient ring. The difference is precisely at multiples of p.

Proof: D acts freely, so its ideal follows from the free-action theorem. Restriction from G to D proves necessity pR for degrees prime to p; wedging the invariant sum in any single p-orbit and applying ∂ attains multiplication by p in every degree.

For k=tp, with 1<=t<r, choose a union S of t entire orbits, with oriented wedge e_S. Pick a in S, and choose b in a complementary orbit. Let d be the e_S diagonal coefficient of a putative G-equivariant c-retraction P. We use two literal coefficient equations:

1. The coefficient of e_(S\{a}) in ∂P(e_S)=0 is, up to orientation sign, d plus the sum of coefficients of all basis wedges obtained by replacing a by an outside vertex. In each outside orbit its independent rotation fixes S pointwise and permutes the replacement vertices transitively. In a common orientation these p coefficients coincide. Thus d belongs to pR.
2. Since ∂(e_S∧e_b) is a cycle, P∂(e_S∧e_b)=c∂(e_S∧e_b). Read only its e_S coefficient. The d term is multiplied by (-1)^k. The remaining sum involves wedges obtained by deleting one vertex of S and adding b. For the p possibilities in each constituent orbit of S, its independent cyclic rotation fixes b, preserves the oriented full-orbit wedge up to the same sign on both sides of the equation, and makes the signed contribution constant. Hence each orbit's contribution is a multiple of p. We get c-d in pR.

Therefore c∈pR even when k is a multiple of p. This argument needs no division by p and is valid in characteristic two too (orientation signs cancel in the coefficient comparison). It extends the same p-multiple necessity to independent regular factors of equal order p^a whenever k is divisible by p^a, by reading whole orbits.

## Literal tournament example

Take the ordered sum of two cyclic directed triangles (all arcs from first triangle to second). Its automorphism group is C_3×C_3: strongly connected components are the two triangles, their order is fixed, and each cyclic rotation acts independently. The diagonal subgroup C_3 has the identical vertex orbit partition 3+3 but is free. In exterior degree three, the diagonal group has an integral decoder and the full actual tournament stabilizer costs exactly 3. Thus an orbit histogram alone cannot read the degree-specific conductor.

For additional finite control an orbit-coefficient linear system modulo 3 on the six-vertex fixture has variables = signed orbits of pairs of k-subsets. For the independent group, degrees 1,...,5 have variable counts 8,29,48,29,8 and ranks 6,22,35,22,6; all scalar-one systems inconsistent. For diagonal group counts 12,75,136,75,12 and ranks 10,58,102,58,10; exactly degree three is consistent. At degree three the independent contradiction is already the two coefficient rows with S={0,1,2}, a=2, b=3. The proof above certifies every degree without this census.

This makes a new concrete distinction in Littlewood's orbit-conductor statistics: the common all-degree ideal is pR for both actions, but the exterior degree-specific ideals distinguish the hidden synchronization between two cyclic shores. It is an exact finite algebraic phenomenon, not an absolute-shtuka construction.
