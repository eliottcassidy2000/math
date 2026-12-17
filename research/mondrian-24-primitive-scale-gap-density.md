# Primitive axis scales at a prescribed Mondrian side gap

The [prescribed-valuation gap theorem](https://github.com/eliottcassidy2000/each-problem/commit/d6a61651a1d2e08641629a907259c24692fb2fdf) describes exactly which nonzero gaps 24|d| occur on the 24-tile affine pattern, where 672u−275v=d. Here add the requirement **gcd(u,v)=1**. This removes uniform dilations, retaining only the first integer representative of each shape ratio.

Fix a finite bank P of prescribed exponents a_p=v_p(u), b_p=v_p(v). If any a_p,b_p are both positive, no primitive solution exists. Otherwise **the attainable gaps are unchanged**: every previously feasible nonzero d still has infinitely many positive primitive solutions avoiding all forbidden shape ratios. More precisely use the transformed parameter z of the [gap theorem](https://github.com/eliottcassidy2000/each-problem/commit/d6a61651a1d2e08641629a907259c24692fb2fdf). The density of primitive legal solutions is its displayed prescribed-valuation density multiplied by
`∏_(p | d, p not in P) (1−1/p)`.
In particular without prescribed exponents the density is φ(|d|)/|d|, exactly; gap 24 gives a completely primitive Bézout family.

## Proof

If a prime divides u and v then it divides d. For a prime in P the legal solutions already have at least one of u,v a unit, by hypothesis. For p outside P, write U=∏q^a_q, V=∏q^b_q and G as in the gap theorem; all three are p-units. The solutions take the form u=u₀+(UV/G)·275z, v=v₀+(UV/G)·672z. Their simultaneous vanishing modulo p is possible exactly when p divides d: the line 672u−275v=d in F_p² is parametrized bijectively by z because 275 and 672 cannot both vanish modulo p. For p|d this excludes exactly one residue. CRT multiplies these new factors into the existing density. Removing the finitely many forbidden ratios does not alter it.

There is also an exact scaling relation, independent of coordinate enumeration. If a solution has gcd(u,v)=g, then g divides d and dividing both scales by g gives a primitive solution at signed gap d/g with the same forbidden-ratio status. Conversely multiplication by g recovers every solution with this exact gcd. With prescribed exponents, discard g unless v_p(g)≤min(a_p,b_p) for every p in P; the primitive test for the reduced exponents then requires equality at every such p. This decomposes the gap census both by geometric normalization and by arithmetic divisors, without identifying the tile count with a group order.
