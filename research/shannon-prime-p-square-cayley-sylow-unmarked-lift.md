# From marked to unmarked: Sylow bridge for prime tournaments of order p²

This upgrades the [level-11 normalizer census](./shannon-level11-prime-31-translation-subgroup-normalizer-orbits.md) from marked structures to actual tournament isomorphism classes for the prime regular-translation sector, for every odd p.

Let T be a prime tournament of order p² admitting a regular translation group R≅C_{p²} or C_p². The prior group-lattice proof shows that any linear automorphism of the marked translation group of order p fixes only decomposable orientations:
- on C_{p²}, its unique order-p multiplier subgroup makes the signs constant on nonzero cosets of the subgroup of order p;
- on F_p², a nonidentity unipotent similarly makes the signs constant on nonzero cosets of its fixed line.

Consequently N_{Aut T}(R)/R has order prime to p. If R lay properly inside a Sylow p-subgroup S of Aut T, the normalizer condition for finite p-groups would give N_S(R)>R, a contradiction. (The normalizer condition follows from the center of S, and induction on S/Z(S).) Hence R is a Sylow p-subgroup of the full automorphism group.

Now any isomorphism between two prime marked Cayley tournaments conjugates their regular groups to Sylow p-subgroups in the target automorphism group. Sylow conjugacy lets us correct that isomorphism by a target automorphism to carry the first marked group to the second. Such a corrected map, after composing by a translation to fix zero, is a group isomorphism: from f τ_a f^{-1}=τ_{g(a)} we get f(a)=g(a), so f is additive. Thus normalizer orbits are exactly unmarked tournament isomorphism classes in each prime regular-translation sector. The cyclic and elementary sectors are disjoint, since their Sylow p-subgroups would otherwise be isomorphic.

In the level-11 reduction at 31, this means **213 distinct prime vertex-transitive tournament isomorphism classes**, 204 cyclic and 9 elementary. This is a genuine contribution to A000568 at n=25, but it does not include primitive tournaments without regular translation groups or decomposable ones.

Further simple consequence for the prime masks with trivial linear stabilizer: the Sylow p-subgroup is central in its normalizer. Burnside's normal p-complement theorem gives a normal p'-complement. Its orbits have equal size (because the whole group is transitive and the complement is normal); that size divides p² and also the p'-order, so it is one. Faithfulness kills the complement. The full ordinary automorphism group of each such tournament is exactly R, not merely its marked subgroup. Thus the 204 cyclic and 8 generic elementary classes have full automorphism group C25 or C5², respectively. The exceptional elementary class has a marked C3 extension of order75; we do not need to classify its full automorphism group to establish the isomorphism count.

## Exceptional full group at p=5

The remaining elementary tournament has automorphism group exactly C5²⋊C3 of order 75. Its marked normalizer acts primitively: a block system for a regular translation subgroup is a partition into cosets of a subgroup, and the order-three linear map is irreducible over F5 (its minimal polynomial is x²+x+1). Therefore the full group is primitive as well. By the Feit–Thompson odd-order theorem the full group is solvable, since tournament automorphism groups have odd order. A minimal nontrivial normal subgroup of a finite solvable group is elementary abelian; primitivity makes it transitive, and an abelian faithful transitive group is regular. Its order is therefore 25, so it is a normal Sylow 5-group and coincides with R. Hence the full group equals its computed normalizer, as asserted. This argument uses the classical odd-order theorem, not a new classification of finite simple groups.
