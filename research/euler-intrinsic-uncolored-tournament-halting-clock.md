# A fixed uncolored tournament with an intrinsic halting-clock action

The [cyclotomic clock](https://github.com/eliottcassidy2000/math/blob/8901027781123309121c04cfa0da7ec32dbdf812/research/shannon-halting-finite-normalizer-rungs-fixed-three-generator-ambient.md) encodes halting in a relative normalizer tower. The [earlier uncolored tournament clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-normalizer-erase-edge-colors-with-one-rigid-spine.md) still names a spine to restrict its automorphisms. The spine can be removed altogether: there is one fixed computable uncolored tournament whose **full** automorphism group supports the halting reduction, with all relative rungs finite. The input is a computably specified cyclic subgroup of its automorphism group, not a finite tournament.

## 1. Build the ambient tournament

Let K be the computable free product of Shannon's cyclotomic clock factors D_(T_e), using p=3. Equality and multiplication are computable by reduced free-product forms and the finite arithmetic in the clock proof. K has no element of order two: an element is conjugate to a cyclically reduced word, and a cyclically reduced word of length at least two has powers of strictly growing reduced length. Each free factor has only 3-power torsion. Therefore the nonidentity elements split into two-element inverse pairs with a computable transversal S, by a computable order on the canonical forms.

First build the quotient tournament on P, Q and W_s (s in S), each a copy of K. Within each copy, orient x to y exactly if x^(-1)y is in S. Between copies use
- P_x to Q_y and P_x to (W_s)_y exactly if x=y;
- Q_x to (W_s)_y exactly if x=ys;
- between distinct W_s use a fixed order of the indices of s.

Now **replace every vertex of each copy by a finite tournament of a size unique to that copy**, using distinct sizes at least 4. For size n use the transitive order 1→2→…→n (all increasing edges), reversing only the edge 1→n. Between fibers, use the direction from the quotient. An explicit effective enumeration of canonical words and fiber indices makes the result a computable tournament.

## 2. The colors can be read from the uncolored arcs

A module is a set seen uniformly by every outside vertex. The n-vertex marker is strongly connected (it contains a directed spanning cycle), and rigid: its only repeated outdegrees are the two vertices at each extreme, and their mutual arc distinguishes the two members of each degree class. Every directed triangle contains both end vertices. A strongly connected subset of size >1 contains a directed triangle, and if it contains both ends it cannot be a proper module, since each omitted interior vertex relates oppositely to the two ends. Thus the marker has no proper nonsingleton strongly connected module.

Each fiber in the blown-up tournament is a module. If a module M intersects a fiber F properly and also meets an outside fiber, choose y in M outside F. For every z in F minus M, the direction between z and y is the same, by the inter-fiber rule. By the module condition for M, this is also the direction between z and every vertex in M intersect F. Thus F has a uniform one-way cut, contradicting strong connectivity. So a module that meets multiple fibers contains each of them whole. It follows that the fibers are **exactly the inclusion-minimal nonsingleton strongly connected modules**. This argument does not assume the quotient is prime or even that it has no repeated local patterns.

Every automorphism therefore preserves fiber size and hence the named copy in the quotient, though no name is part of the data. The two equality seams impose the same bijection f on P,Q,W_s; the third imposes f(ys)=f(y)s. Since every group letter is a representative or its inverse, this implies f(y)=f(1)y on K. Conversely these common left translations preserve all arcs and lift uniquely because the fibers are rigid. Thus the full abstract automorphism group of the fixed tournament is K, acting effectively. Only pair orientation is used in the input; the size mark is reconstructed from the internal directed triangles and module structure.

## 3. Relative halting theorem and what would be needed next

For machine e start with the explicitly computable automorphism left translation by the seed s_e of order 3. Identify the ambient group with K as above. Free factors are malnormal, so each nontrivial finite rung stays in its own factor. Writing A_j=(1−ζ_3)^(-j)Z[ζ_3]/Z[ζ_3], the conjugation condition is (1−ζ_3)x in A_j. Hence before halt there is one fresh factor-three layer per step, with order 3^(j+1), and the first self-normalizing rung is exactly the rung indexed by the halting time. If the machine does not halt, the tower grows forever.

This links the Recamán distinction between a value and its marked history, the tournament tiling distinction between a labeled seam and its quotient, and the ternary Frobenius-slot predecessor register. The mark identifying each copy can be recovered from arcs. The **choice of seed automorphism still matters**: abstractly every seed is C3, and two different machine addresses are not identified merely because the subgroups have the same multiplication tables. This does not encode halting under ordinary Aut of a finite seed; indeed Aut(C3)=C2. In fact the same tournament theorem also works with the three-generated ambient L in place of K.

## 4. Both relaxations at once: finitely generated full automorphism group

In Shannon's compression, the HNN base B=K*F(a,b) has no involutions, by cyclically reduced free-product normal form. An involution in an HNN extension is necessarily conjugate into the base: otherwise conjugate to a word of minimal positive stable-letter length; the join between two copies cannot pinch (a pinch there would allow conjugating to a shorter word), so its square is still Britton-reduced with twice that length. This excludes every involution in L. In particular computable inverse-pair representatives exist in L, using its decidable word problem and first shortlex representative.

Apply sections 1–2 with L in place of K. The resulting fixed computable tournament has full abstract automorphism group the **three-generated** group L. Shannon's malnormality check transports each finite normalizer rung unchanged. Thus we can remove the named spine and keep finite generation simultaneously. The corresponding problem on an ordinary finite multiplication table still requires an intrinsic transition; no finite tournament is claimed.
