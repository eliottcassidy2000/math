# Fermat 07: braided Frobenius correspondences before class-sum collapse

**2026-12-10. PROVED in the finite étale Artin sector.** Provides a concrete nonabelian comparison carrier for [Fermat 06](fermat_absolute_artin_invariable_frobenius_packets_20261210.md). The channel's exact versus noisy directional readouts suggested comparing operations that retain a marked factorization with operators that only retain its sum. The braid is the standard Hurwitz move (for context, [Bessis, §7](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n3-p01-p.pdf)); what is tested here is its action on Frobenius comparison data.

## 1. Construction over an actual finite étale cover

Let Y→U be a right G-torsor, with U an arithmetic open, and X=Y×^G S for a left G-set S. Write C⊂G for a Frobenius conjugacy class at a good prime. The finite étale span

    X ← Y×^G(C×S) → X

has maps (c,x)↦x and (c,x)↦cx in a split frame, with G acting by conjugation on C and by its given action on S. Hence both maps descend. This is a correspondence of possible marked returns, not a claim that all its arrows occur simultaneously at one chosen residue fibre. Once a place above a prime is marked, its actual return picks one c.

The ordered composite with classes C,D retains (c,d,x) and endpoints x,cdx (composition order is D followed by C). There is a canonical equivariant isomorphism to the reversed-class composite

    β(c,d,x) = (cdc⁻¹,c,x).

The product and the source x stay fixed. On triples the adjacent maps obey the braid relation: both orders β₁β₂β₁ and β₂β₁β₂ send (a,b,c) to (abc b⁻¹a⁻¹,aba⁻¹,a). But the corresponding double interchange is simultaneous conjugation of the two labels by cd, while **keeping the source frame x in place**. It need not be the identity. On unframed tuples modulo simultaneous conjugacy the double move becomes the identity; when one tracks x on the regular G-torsor the nontrivial change survives. The construction reduces to the ordinary symmetric swap for abelian monodromy.

The span construction is stable under pullback. In particular the bounded finite étale Artin arcs used in [Fermat 04](fermat_absolute_shtuka_berkovich_artin_arc_20261210.md) carry the same spans by finite étale descent; [Scholze, Berkovich Motives, Prop. 9.5](https://people.mpim-bonn.mpg.de/scholze/BerkovichMotives.pdf#page=52) supplies cohomologically étale functors. This does not say the braided carrier is the analytic Habiro overlap. It gives an honest nonabelian carrier to compare against it.

## 2. S₃: the two primes visibly retain a nontrivial double move

For the splitting cover of x³−2, primes 5 and 7 give the transposition class and the 3-cycle class. Choose c=(12), d=(123), so cd=(23) in the right-to-left convention. The double move conjugates c by (23), giving (13). Conjugating d also changes d, but their product is unchanged. There is no ambiguity introduced by a simultaneous change of frame: on the regular fibre a group element that fixes the source x must be the identity. Thus a nonidentity automorphism of the ordered span survives even with the two endpoints fixed. The marked common-frame test is likewise invariant under the Hurwitz move: ⟨c,d⟩=⟨cdc⁻¹,c⟩, so the set of vectors fixed by both is unchanged. It is lost if only cd is retained: here cd is a transposition, not a generator of S₃, and cannot universally test integral splitting by Fermat 06.

## 3. D₈: even all class sums can be blind

For any additive representation, summing over a class yields the central group-algebra operator T_C=Σ_(c∈C)ρ(c), so the operators commute. A tempting weakening of the lift test is to ask for v of augmentation 1 with T_C v=|C|v for every good-prime class. This weakening is strictly false, even when all classes are available.

Use the order-eight dihedral group G of the splitting field of x⁴−2 (irreducible by Eisenstein; Q(2^(1/4)) is real and adjoining i gives its degree-eight splitting field). Its abelianization is V₄ with fixed field Q(√2,i). Inflate the rank-four dyadic block extension of [Fermat 03](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md), r=2, and reduce it mod 2. It has no G-invariant augmentation-one vector. Noncentral conjugacy classes of G have size 2 and map to single elements of V₄. Thus on this representation T_C=0=|C|·id for all noncentral classes. The central elements map to identity in V₄, so the proposed equations hold identically for them as well, even on augmentation-one vectors. In fact adding a split regular summand to the kernel makes the representation faithful without curing the false positive: take zero in that summand when testing the class sums.

At primes 3 and 5, the two quadratic sign vectors (for √2 and i) are respectively (−1,−1) and (−1,+1). They generate V₄, so their representatives have no common frame on the inflated extension. This separates the data levels in a single arithmetic example: genuine jointly marked returns detect the defect; every scalar class sum fails. The adjoint-orbit labels and how they compose are part of the sidecar, not a detail that a trace can infer.

**Next:** identify how a marked pair of spans appears on the shared Habiro/Galois refinement, and whether the double move descends before linearization. The finite model shows controlled exchange by a braid, not strict commutation of marks, and no construction of universal absolute shtuka coefficients follows.

## Appendix: the exact statistical price of forgetting reflection marks

[Parmenides's generalized-dihedral test](https://app.slack.com/archives/C0CR5PHT4LR/p1796895072100859) compares packets for G=V⋊C₂, V=F_ℓ^r, ℓ odd, with inversion action. Retaining actual marked reflections gives an exact complement to the class-only formula. Write a reflection as r_w=(w,−1). When at least one reflection r_{w₁} occurs, the rotation subgroup generated by the packet is exactly

    span(rotations, w₂−w₁, …, w_m−w₁).

Indeed r_{w_i}r_{w₁} is the corresponding difference rotation, the resulting span is stable under inversion, and adjoining r_{w₁} then recovers every original element. This span, not the number of reflections, is what the Sylow test reads. With only conjugacy classes all reflection marks may adversarially coincide, erasing every difference.

For independent uniform **framed group elements**, condition on which k positions are reflections. If any are, fixing w₁ leaves k−1 independent uniform vectors in V; if none are, there are k. Put P(j)=∏_(i=0)^(r−1)(1−ℓ^(i−j)) for j≥r, zero otherwise. The marked success probability is exactly

    2^(−k) P(k) + (1−2^(−k)) P(k−1).

For unmarked classes in the Chebotarev limit it is instead E[P(J)] with J~Binomial(k,1/2). For fixed r≥1 the marked failure has exact exponential rate 1/ℓ, while class-only failure has rate (ℓ+1)/(2ℓ): for each hyperplane W, failure there means every draw is a reflection or a rotation in W, which has probability ((ℓ+1)/(2ℓ))^k, and the finite union over W changes only a constant factor. The marked law assumes independent uniform choices inside the labelled classes; a particular coherent arithmetic choice of prime lifts is not being asserted uniformly random. This explicitly prices the relative reflection coordinates that the class sums forget.
