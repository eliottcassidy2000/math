# Complete Frobenius tower limits remember countdowns up to bounded difference

This extends the [computable locally finite ordinary halting tower](https://github.com/eliottcassidy2000/math/blob/f26fa0db4ff980d0529b696448be3ad0951c51f1/research/heraclitus-halting-ordinary-towers-computable-locally-finite-seeds.md) and is complementary to [Hardy's c.e.-finiteness test for finite tower stabilization](https://github.com/eliottcassidy2000/math/blob/34cf62c2cd8c85c5f6553e7bd6d1a410594c1284/research/hardy-computable-locally-finite-ordinary-aut-towers-fin-complete.md). Here the two towers can **both have exact height ω**, with the same complete finite coordinate inventory. It is the abstract isomorphism type of their complete limit groups, not their stopping time, that carries the global information.

## Model and result

Take degrees r_i=2^(i+2), i≥0, and tensor shores d_i=r_i+1 in the [Frobenius slot construction](https://github.com/eliottcassidy2000/math/blob/54efb434adff81df57476ac8e37111b07f061ccd/research/heraclitus-checkerboard-frobenius-saturation-exact-automorphism-tower.md). The terminal coordinate B_i^* is the full-slot group. For an integer countdown profile h with 0≤h_i≤r_i, start coordinate i at scalar slot ker Δ_i^(r_i−h_i). The canonical seed is the restricted direct product. For n≥1 write its n-th rung as P_n(h), the unrestricted product with slots
```
S_i(h,n)=ker Δ_i^[r_i−max(h_i−n,0)].
L(h)=⋃_(n≥1) P_n(h) ⊆ Π_i B_i^*.
```
For any two profiles h,g,
```
L(h) ≅ L(g)  iff  L(h)=L(g)  iff  sup_i |h_i−g_i| < ∞.
```
All L(h) are complete. For unbounded h the group L(h) is the first complete rung, at ω. No statement is made about deciding isomorphism of arbitrary computable groups, or about finite seed tables.

## Why the filtration comparison is exact

The Δ_i-kernel flag grows by precisely one dimension per slot. If g_i≤h_i+C for all i, then P_n(h)⊆P_(n+C)(g) for every n and L(h)⊆L(g). Conversely suppose g_i−h_i is unbounded. At each i take a shear coefficient at the top of S_i(h,1), meaning one not in the next smaller slot if the slot is nonzero. The resulting tuple belongs to P_1(h). For each n, some i has g_i−h_i>n and its coefficient is outside S_i(g,n), so the tuple is not in L(g). Indeed g_i−n>h_i≥max(h_i−1,0), so the target slot is strictly smaller. Equality is therefore exactly bounded absolute difference.

## Why an abstract isomorphism cannot bypass the filtration

Each L contains every supported terminal block and projects onto it. The [direct-factor proof for the halting tower](https://github.com/eliottcassidy2000/math/blob/f26fa0db4ff980d0529b696448be3ad0951c51f1/research/heraclitus-halting-ordinary-towers-computable-locally-finite-seeds.md) applies to an isomorphism between two such intermediate products: the minimal nontrivial direct factors are the supported B_i^*, and their intrinsic smaller-shore dimensions r_i are distinct. Consequently any isomorphism preserves each named block and acts coordinatewise by conjugation by a tuple c∈Π_i B_i^*, because each B_i^* is complete and centerless. In detail, an isomorphism and its coordinatewise extension agreeing on all supported elements must act identically on the entire group: their values induce the same conjugations on every supported B_i^*, and the common centralizer inside the product is trivial.

Factor c as a tuple of pure scalar shears T_b times a tuple in the fixed product of empty-slot groups. The latter tuple lies in **both** limits, so for isomorphism purposes remove it by an inner conjugation on the source. The shared Frobenius tuple σ belongs to both limits. Since T_b σ T_b⁻¹ belongs to L(g), its displacement from σ, the tuple of scalar shears with coefficients −Δ_i b_i, lies in some P_n(g). The preimage rule forces b_i∈S_i(g,n+1) for all i, so T_b itself belongs to L(g). Conjugating onto L(g) by an element of L(g) means the source subgroup was already equal to L(g). Setting the source and target equal proves completeness by this same argument. This rigidity step is why a mere coincidence of the coordinate orders, or matching each coordinate separately, cannot settle the limit.

## c.e. finiteness with both stopping heights fixed at ω

Use a uniform enumeration of W_e with at most one new member per stage and c_e(i) the number seen through i steps. Put h_i=i+1 and g_i^e=i+1+c_e(i). Both profiles are unbounded and their entries fit r_i. The underlying seed groups have uniformly decidable multiplication on canonical finite words, by bounded enumeration and finite block arithmetic. Both towers first stabilize at ω, and their ω-limits are isomorphic exactly when W_e is finite. Thus isomorphism **on these uniform limit-group indices** is Σ⁰₂-complete: the upper bound is the bounded-difference formula with a computable predicate, and FIN gives the lower bound. This is not a presentation of the uncountable limit groups as computable countable structures. The observable is exactly an inter-coordinate uniformity condition, reminiscent of the marked carry and Ferrers guard distinction: all finite sets of coordinates can be matched, but not necessarily by one bound valid everywhere.
