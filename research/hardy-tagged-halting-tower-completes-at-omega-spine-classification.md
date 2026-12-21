# The tagged halting tower completes at ω, and its limit retains the whole spine profile

This extends the [computable locally finite seed construction](https://github.com/eliottcassidy2000/math/blob/34cf62c2cd8c85c5f6553e7bd6d1a410594c1284/research/hardy-computable-locally-finite-ordinary-aut-towers-fin-complete.md). For an unbounded waiting-time profile the first complete ordinary rung is **ω itself**. The finite stages still have pairwise distinct abstract types. Two limit groups are abstractly isomorphic exactly when their waiting-time profiles differ by a bounded amount. Neither conclusion requires naming a tree or adding an operation to the seed.

## Each carry bank is a point stabilizer

Use the alternating-tagged finite timers from the earlier construction, based on [Thomas, §1.3](https://sites.math.rutgers.edu/~sthomas/tower.pdf). Set N=n+1 in bank n. The terminal group E_n is the wreath tower with binary swaps on a rooted binary tree of depth N and an independent symmetric group S_(n+7) on the labels at each leaf. Fix the leftmost spine, and let v_j be its node at depth N−j (v_N is the root). Then B_n[j] is exactly the stabilizer of v_j in E_n. Indeed, fixing the spine to this node leaves independent full actions on the subtree below it and on each sibling subtree along the spine. These are precisely the factors in the binary-carry formula. Moving to the parent frees the swap of the two equal factors, giving the canonical inclusion.

For j≤l<N, at depth N−l the only nodes fixed by all of B_n[j] are v_l and its sibling. All other nodes at that depth are moved by some swap off the pinned spine. Consequently, for any g in E_n,
    
    g B_n[j] g⁻¹ ⊆ B_n[l]  iff  g fixes the parent of v_l
                            iff  g belongs to B_n[l+1].

For l=N the target is already full and the containment is automatic. The local fixed-pair criterion was also replayed on all binary tree actions through depth four (328,474 action/depth triples). Leaf-label permutations do not affect the point test.

## The limit is its own normalizer

Given 1≤h_n≤n+1, put K_m(h)=∏_n B_n[min(n+1,n+1−h_n+m)] for m≥1. The actual canonical limit L(h) is the ascending union of these K_m, inside P=∏_n E_n. Every supported E_n belongs to L(h), though one uniform finite rung need not suffice for an arbitrary tuple. Distinct alternating tags and double centralizers recover those supported terminal banks intrinsically, just as at finite stages. Any abstract isomorphism between two such limits must act coordinatewise on the E_n: compare commutators with each supported coordinate, whose center is trivial. Each E_n is complete, so the isomorphism is conjugation by a tuple g in P.

If gK_1(h)g⁻¹ is contained in L(k), it lies in one K_m(k). Here is the uniformity argument, which cannot be inferred from individual coordinates. The compact subgroup gK_1(h)g⁻¹ is covered by its closed subgroup intersections with the K_m(k). Baire gives one intersection open in the compact subgroup. It contains its whole product tail beyond a finite set. Enlarge m to finish those finitely many target banks. Now we have the claimed containment simultaneously in every coordinate.

Apply this to a normalizer of L(h), with k=h. The local point-stabilizer criterion shows that the tuple g belongs to K_(m+1)(h), hence belongs to L(h). Conversely every member of L(h) normalizes L(h). The center is trivial, by its supported banks. Since all abstract automorphisms come from such tuple conjugations, L(h) is complete. For unbounded h, every finite rung has an unfinished bank, so the first complete canonical rung is exactly ω. No finite rung has the limit's abstract type, since its intrinsic bank orders differ somewhere.

In particular for the earlier halting compiler the exact canonical heights are t+1 on a first halt at time t, and ω on nonhalting inputs. For the FIN family the values are 1+|W_e| and ω. The seed stays computable, countable, and locally finite. Its transfinite successors in this model are *not* all countable; compare [Weil's two-generator canonical clock](https://github.com/eliottcassidy2000/math/blob/adefb9a661375e64189fe9e834eee591f2a718c7/research/weil-two-generator-infinite-canonical-aut-halting-clock.md), which stops at 1 versus ω+1 while the nonhalting finite-rung abstract types repeat.

## Exact isomorphism and what projections forget

If L(h)≅L(k), apply the compact-tail argument to the isomorphism. The finite coordinate orders give min(N,N−h_n+1)≤min(N,N−k_n+m), hence k_n−h_n≤m−1 (also true when the target is already full). Apply the inverse for the reverse bound. Conversely, bounded difference makes the two displayed sequences of subgroups cofinal under the identity in P, so the limit groups literally coincide. The one-sided version is L(h)⊆L(k) iff sup_n(k_n−h_n)<∞.

For example h_n=max(1,⌊a(n+1)⌋) for 0<a≤1 yields continuum many pairwise nonisomorphic complete limit groups. They all have the same full projections onto every finite list of named banks. This is the marked-tournament seam and Ferrers carry distinction in a new setting: every finite stencil can agree while no uniform rung can glue all the spines. The assertion concerns coordinate projections, not all finite quotients or the full profinite completion. It is complementary to [Shannon's word-specified simple-core model](https://github.com/eliottcassidy2000/math/blob/e5c979b7a15f0c0242e1ff2b0e3bc7bb521e0272/research/shannon-halting-word-specified-three-generator-ordinary-aut.md). Neither construction supplies the original explicit finite multiplication table.
