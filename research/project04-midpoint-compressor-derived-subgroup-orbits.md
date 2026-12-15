# Midpoint collision components for every odd-order group

The [tournament-reflection dictionary and Frobenius example](https://github.com/eliottcassidy2000/math/blob/ef319f9cd231885be46eb758e229ccc6a8a58e00/research/project04-optimal-pair-compressors-tournament-reflections-and-nonabelian-midpoints.md) extend to a uniform formula. Let G be any finite odd-order group and N=[G,G]. Use the midpoint compressor F(a,b)=s with s a⁻¹ s=b. Then compatible tournaments are indexed by inversion-skew unions of N-conjugacy classes. If c_N is the number of N-conjugacy classes on G, there are exactly 2^((c_N−1)/2) compatible labelled tournaments. The collision component for a nonidentity d, up to inverse N-conjugacy, has size 2|G|[N:C_N(d)].

## Even transport, then one inversion

The reflections are π_s(x)=s x⁻¹s. Products of an even number of reflections are precisely maps x↦u x v with u and v having the same image in G/N. The containment is closed under composition, and π_sπ_1(x)=sxs. Write this last map as T_s. Then T_s T_t T_(st)^(-1) is right multiplication by (st)^(-1)ts. These commutators generate N, so all right multiplications by N are available. Composing T_u with such a right multiplication produces every map of the claimed shape. No assumption of a cyclic quotient is used.

An ordered change (a,b) with a≠b can be normalized to first endpoint 1 by the even map T_s with s=a^(-1/2), since s commutes with a. Among normalized changes (1,d), an even map fixing the first endpoint must have uv=1. Equality of their images in the odd abelian quotient then forces u,v∈N. Thus the even orbits of ordered changes correspond exactly to N-conjugacy classes of their normalized second endpoint. Their size is |G|[N:C_N(d)], since even maps act transitively on first endpoints and every fiber has the same size.

Inversion fixes the first endpoint of the normalized pair and sends d to d⁻¹. No nonidentity element in an odd group is conjugate to its inverse, even by the whole group: conjugating repeatedly by a putative conjugator of odd order gives a contradiction. Thus each collision component consists of two distinct even orbits, giving the sizes and independent orientation choices.

## Why these are exactly Cayley tournaments

Left translation of every ordered change is already an even map only by elements of N in general; for arbitrary left translation by g, its effect on the normalized relative difference can include conjugation outside N. The correct global description is therefore in **midpoint-normalized coordinates**, not arbitrary Cayley coordinates: orient (a,b) by membership of a^(-1/2)b a^(-1/2) in an inversion-skew union of N-classes. This gives all compatible tournaments.

An ordinary left Cayley tournament uses a⁻¹b instead. For this normalized formula to be left invariant, the chosen skew union must be invariant under all conjugations by G. Indeed a^(-1/2)b a^(-1/2) is conjugate to a⁻¹b by a^(1/2), and the set of squares ranges over G. Conversely full conjugation invariance yields ordinary Cayley form. Hence the number of compatible left Cayley tournaments is 2^((k(G)−1)/2), with k(G) the usual conjugacy class count. Burnside gives c_N=|N|⁻¹Σ_(n∈N)|C_G(n)|. The abelian and Frobenius examples are recovered directly.

These are exact finite transport statements about report compression, not arithmetic descent.
