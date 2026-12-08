# Four readings of +400: Moore lines, elliptic phases, two-covers, and Collatz

This joins the [elliptic Singer tower](../elliptic_singer_trefoil_collatz_tower_20261208/README.md), [the old +400 pointed-spread model](../moore57_nonlinear_tournament_pencils_20261124/pointed-spreads.md), the [aliquot 20/400/961 atlas](https://github.com/eliottcassidy2000/math/commit/aa1071ebccbd8e7498f9f559f364ed6176ae9745), and the [four mod-12 Collatz packets](https://github.com/eliottcassidy2000/math/commit/fbbd488fa00c64178afd550876b7a2ff4879e4e1).

## Which Moore lines does 400 bound?

For a diameter-two Moore graph of degree d rooted at v, build a pencil on v plus its distance-two leaves. Each of the d branches B_i has d−1 leaves; a line through v is B_i plus v. A completed projective plane of order d−1 would have d(d−1)+1 points and (d−1)² transverse lines. So the three budgets are 7/4, 43/36, 3193/3136 (points/transverse lines). The budget does not certify a completion: [Bruck–Ryser](https://doi.org/10.4153/cjm-1949-009-2) excludes the order-six plane, while Hoffman–Singleton exists.

There is a precise stronger test for the **literal closed-leaf-neighborhood** interpretation of Moore lines. For a leaf x, take L_x={x} plus its leaf neighbors, one point in every branch. For distinct centers x,y:

- same branch: their lines are disjoint (the centers already have their common parent);
- different branches and adjacent: the two lines intersect in exactly {x,y};
- different branches and nonadjacent: the two lines meet in the unique common leaf.

Thus compatible canonical lines are exactly independent transversals of a subset of branches. Forgetting the same-branch restriction leaves an independent set in the Moore graph, hence at degree 57 the Hoffman bound 3250·8/(57+8)=400. But an actual projective completion can use **at most 57** literal L_x lines, one per branch, and would need at least 3079 other transverse lines. This sharpening is about this explicitly defined closed-leaf rule, not every possible construction from local Moore paths.

Petersen calibrates it. Its leaf graph is C₆ and branches pair opposite positions. Label branch bits so that the six closed-leaf triples are 000,001,011,100,110,111. The two affine parity completions each use three of those triples and exactly one of the two missing triples (010 or 101). Together with the three root lines each gives the 7-point Fano plane. In Hoffman–Singleton the replay finds 6,450 independent full transversals at the chosen root, so its local seven-line budget can be attained despite the global order-six obstruction.

There is a separate old **400** inside the conditional PG(3,7) point/line model for a 400-coclique at degree 57. In that model, with regular pointed spreads, plane-slice centers cannot be adjacent in the auxiliary 49-regular line graph on 2850 vertices; its −8 spectral floor gives 2850·8/(49+8)=400. Those are *line centers in that auxiliary graph*, not the rooted-pencil transverse candidates. No 400-coclique or degree-57 graph is asserted.

## The +400 idempotents and the four actual parity decisions

In mod 12, 400≡4 and addition by 400 holds the mod-4 column fixed while cycling the three mod-3 rows. The older four packets reach mod 48. In that chart +400 still fixes the full mod-16 word and cycles the mod-3 row. More precisely, for the shortcut Collatz map T, x and x+400 have the same first four branch decisions, and if b of them are odd then

    T^4(x+400)−T^4(x) = 25·3^b.

Each chosen branch trades one dyadic digit for a factor of 1 or 3. Hence the two distinct rows coalesce at their landing modulo 3 precisely when at least one of the four decisions is odd. For an all-even packet they stay different. The first-four parity equality is sharp (400 has exactly four factors of 2). This is a statement for actual positive starts, not a ring-specific convergence claim. Fourth powering mod 12 leaves just its four CRT idempotents {0,1,4,9}; the residue of 400 is 4, not an assertion that 400 is an integer fourth power.

## A +400 arc on a tournament, and where the fourth power really is

The [four-card and five-site stress pair](../nemenyi_five_eleven_deletion_20261208/README.md) has five-vertex core S=C₃[TT₂,TT₂,1] with H=11. Its four triangles and one directed pentagon all share the singleton hub. Its full slot polynomial is

    P_s(S)=s⁵+8s³+2s,

from the [Rédei–Berge expansion](https://arxiv.org/abs/2307.05569). Thus its ordered two-cover count is exactly 100. Append two transitive singletons to S as an ordered join. They independently choose two slots, producing the profile (H,Q)=(11,400). Put outside terminals around this seven-vertex core. Reversing only the outer arc from forward to backward changes H from 11 to **411**, exactly +400, on nine vertices. Add a terminal singleton to retain the same marked switch on ten vertices (the resulting ten-vertex pair is not claimed strong).

This two-cover reading is rigid: if Q=400 then the core has order seven and H=11. The empty-packing term forces n≤8. At n=8 the contribution per triangle is 128, so there can be at most one. No strong component of order ≥4 has only one directed triangle (grow a strong set from a triangle, gaining at least one triangle per added vertex). Therefore the order-eight possibilities are Q=256 or 384, not 400. Through order seven the exact fixed-Hamiltonian-path replay finds 33 labeled order-seven presentations at (11,400) and none lower. They are presentations, not 33 isomorphism classes.

A distinct exact ten-vertex construction is S joined to a second copy of S. Its ordinary count is 11²=121 and its two-cover count is 100²=**10⁴**. This is the literal fourth power, made from two independent two-cover choices. The 121 reading points back to the old 11²=|PG(4,3)| example; 400 itself is 20² and not a fourth power.

## Elliptic and projective +400 do different things

On the elliptic 21-clock, translation by +400 is exactly translation by +1, a full cycle. It moves the marked origin, unlike Baer Frobenius. On the seven-point subgroup it does not preserve the subgroup as a set, but cycles its three cosets; on mod 12 it likewise cycles the three rows without touching the dyadic column. Neither action identifies the field F4 with F7.

There is nonetheless a literal geometry at the elliptic *count* 7. Use 7 (not 4) as the order of a new field. Then |PG(3,7)|=343+57=400, exactly σ(7³), with affine part 343 and infinity plane 57. Relative to the inherited repunit row R_m=1+7+…+7^(m−1), the shift is R_(m+4)−R_m=400·7^m. The old aliquot/square-sum readings 1001→343→57 with 343+57=20², and σ(400)=31², fit this chart but are not extra graph edges.

There is also an honest eight-by-fifty split of the 400 points. Model PG(3,7) by F_(7^4)^*/F_7^* and pass the quadratic field norm to F_(7²)^*/F_7^*. Its eight fibres all have 50 points; each is an elliptic quadric, given by a trace of a scalar times the norm. For the absence of an entire line, if x,y span one within a fibre then N(y/x) and Tr_(7^4/7²)(y/x) must both lie in F7 (expand the norm of ax+by). Thus y/x is of degree at most two over F7 and lies in F_(7²). Its trace in the quadratic extension is then 2y/x, forcing y/x∈F7, a contradiction. This produces eight disjoint 50-point quadrics; 50 is also the Hoffman–Singleton order, but the quadrics are not eight Hoffman–Singleton graphs. In the tight-coclique model all 400 of their points are mutually nonadjacent. The split supplies a possible family of marked covers to test, not a construction of a graph.

For a next tournament reader, +400 can now be tested as an exact marked edit rather than a loose numerical window. The remaining problem is to repeat near an arbitrary baseline without multiplying the step or losing the continuation data.
