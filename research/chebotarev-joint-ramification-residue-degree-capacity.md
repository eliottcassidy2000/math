# Joint ramification and residue-degree capacity in the cyclic Chebotarev transfer

This sharpens the directed 1/37 transfer in [Heraclitus's source ledger](https://github.com/eliottcassidy2000/math/blob/3eeb6c7842173e6496a4fd9b47e436eacf365585/research/heraclitus-chebotarev-directed-cyclic-transfer.md) to 1/54. The upper side still has no surcharge. The abelian hypothesis is unchanged. This is a paper comparison for M50899, not a Lean patch or global shtuka reconstruction.

Write y=√x, E for the fixed field of the cyclic subgroup, d=[E:Q], and D=log |disc E|. In [M50899](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L90-L112), stop at the union before applying the triangle bound on its cardinality. An ideal missing from the image has either nonprime norm at most x or divides the absolute different.

* Over p≤y, count the union of these types together. Nonprime norm requires residue degree f≥2; dividing the different requires ramification e≥2. Every ideal in the union therefore has local cost ef≥2. Since Σ ef=d over p, the union uses at most d/2 ideals there. This argument does not require the two types to overlap: even disjoint types draw on the same capacity.
* Over p>y, nonprime norm at most x is impossible. Each remaining ideal dividing the different contributes at least log p>log y to D by the different–discriminant norm identity. Hence their number is at most D/log y.

Consequently A−U≤dπ(y)/2+D/log y in the earlier notation. The same transfer n d_E=d_L and nD_E≤D_L gives a lower-side surcharge bounded by the weighted maximum of π(y)/(2y log x) and 1/(y log y); the upper side keeps C. For x≥3000 both components are <1/54:

1. y>54.7 and log y>4, giving the claim for the discriminant component.
2. For y<59, π(y)=16 and log x>8, so the prime-count component is <1/54.7.
3. For 59≤y≤200, π(y)/y≤18/61<0.296, and log x>8.1, giving 0.148/8.1<1/54. The finite ratio bound can be replayed by trial division and checking 61π(p)≤18p at primes 59≤p≤199; between primes the ratio decreases. For y≥200, the reduced classes modulo 30 give π(y)≤4y/15+4 (check partial-period discrepancy <1 and add 2,3,5), and log x>10.

For x≤3000 retain the original ledger's small-x branch, which needs no extra charge when C≥3/2. The uniform scalar witness coefficient therefore drops from any λ>6+4/37 to any λ>6+4/54, in the same sufficiently-large-parameter regime. The field-dependent two-term bound is the more useful output.

Three structural transfers: [the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) calls for retaining shared incidence before projecting; [unclipped profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unclipped-translated-profile-exact-start-count-cancellation.md) keep the same resource count through both comparisons; [the rectangular fence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rectangular-gap-fence-unique-negative-slope.md) distinguishes a joint constraint from its separately sharp marginal bounds. Here the common resource is literally the local degree, not a statistical correlation.
