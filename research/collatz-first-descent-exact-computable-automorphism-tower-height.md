# Collatz first descent as the exact height of a computable automorphism tower

Use the shortcut map T(x)=x/2 for even x and (3x+1)/2 for odd x. For n>1 let d(n) be the first positive time t with T^t(n)<n, or infinity if none exists. There is a uniform family of **countably infinite, locally finite, centerless groups with decidable multiplication** G(n) such that

    height(G(n)) = d(n)           if the first descent exists,
    height(G(n)) = ω              otherwise.

Height here means the first round where the canonical conjugation map to the automorphism group is an isomorphism. All finite stages before that height are genuinely distinct, even as abstract groups. In particular, the Collatz conjecture is equivalent to **every tower in this explicit family stabilizing in finitely many steps**. This is not an equivalence to the separate question of nonconstant finite cycles of automorphism-group isomorphism types.

## Finite banks and tags

Take the [marked binary banks](https://github.com/eliottcassidy2000/math/blob/704336e8a519dfc8d8e66ffbe5c5963a5189f19f/research/littlewood-marked-binary-automorphism-tower-exact-height-omega.md), with disjoint tags as follows. For each h≥1 work on the 2^h leaves of a full binary tree with one marked leaf. Let U_(h,j) be the group of tree permutations stabilizing the ancestor subtree of 2^min(h,j) leaves containing that leaf. Give each leaf the symmetric group S_(2h+7) and form

    B_(h,j) = (S_(2h+7))^(2^h) ⋊ U_(h,j).

The successive automorphism groups are B_(h,j+1), with B_(h,h) complete. To see the finite step, embed the group in the automorphism group of its alternating socle. The image normalizer there is exactly the normalizer of U in the leaf symmetric group, times the full symmetric leaf factors. Before the last stage, the orbits of U are independent binary-tree blocks, including two equal smallest blocks of 2^j leaves, and one of each larger size up to 2^(h−1). A block's full binary-tree permutation group is self-normalizing: its central involution pairs sibling leaves, and induction on the quotient by these pairs gives the entire normalizer. Thus the only new normalizing permutations interchange the two equal smallest blocks. That recovers the marked ancestor at the next level. At the root the full binary-tree group is already self-normalizing.

Include a permanent padding factor S_(2h+8) at every h≥1. These complete factors keep every starting group countably infinite, so cardinality of the starting group cannot tell whether the orbit descends. The alternating tags of all active banks and all padding factors are distinct, and at least 7.

## Definition without waiting for descent

Include active bank h exactly when the first h−1 iterates do not fall below n. This is a finite decision for each coordinate, whether or not the full orbit descends. Let G(n) be the restricted direct sum of the included B_(h,0), together with the restricted direct sum of the permanent padding factors.

Group elements are finite lists of nonidentity coordinates. The validity of each active coordinate can be decided by running the specified bounded number of iterates; multiplication and inversion are computed within each named finite factor. This gives a uniform computable presentation (not just an enumeration that may fail to finish). Every finite collection of elements generates a subgroup of a finite product of finite factors, so the group is locally finite.

## Tower and its height

The direct sum of all the alternating leaf factors is the characteristic socle. To check this, each orbit of a tagged bank supplies a minimal normal product of alternating factors. The socle has trivial centralizer in the group, since the leaf action is faithful and each symmetric leaf factor acts faithfully on the alternating one. Any other minimal normal subgroup would commute with the socle if disjoint from it, and hence be trivial. This argument also applies at subsequent product stages and their increasing union. The group embeds faithfully by conjugation in Aut(socle), and its automorphism group identifies with the normalizer of this embedding. The tags force these normalizers to respect each named coordinate. In the restricted direct sum, any choice of coordinate normalizers preserves finite support; thus the first stage is the **full product** of B_(h,1) and the full complete padding product. Thereafter finite stages are the corresponding products of B_(h,j). The canonical maps are the coordinate inclusions in Aut(socle).

If the first descent is at d, the included active heights are exactly 1 through d. The largest bank is strict through round d−1 and is complete at round d. The padding product is complete by the same tagged-socle normalizer calculation, and cannot add height. Orders of the induced action on the intrinsically tagged largest bank distinguish all finite stages after round zero. Round zero is countable, whereas the first and later stages have continuum cardinality due to the permanent padding, independently of d.

If there is no descent, all active banks are included and the finite stages are strict by comparing a bank of height greater than the rounds being compared. At ω the union is the product of the fixed padding group with the increasing union of the active products. For the latter, the [marked-binary limit proof](https://github.com/eliottcassidy2000/math/blob/704336e8a519dfc8d8e66ffbe5c5963a5189f19f/research/littlewood-marked-binary-automorphism-tower-exact-height-omega.md#why-the-limit-group-is-complete) shows completeness: a normalizer must move the marks by uniformly bounded depth, as unbounded moves could be combined on distinct banks into one element of the initial full active product whose image escapes the union. That active product sits in the positive-stage union, so the argument applies to this restricted-sum start. Distinct tags prevent coupling to padding. Hence the height is exactly ω.

For example, shortcut orbits of 7, 27 and 31 first descend after 7, 59 and 56 steps, into 5, 23 and 23 respectively. The corresponding groups have exact heights 7, 59 and 56. These are heights for the shortcut clock, not the unaccelerated 3x+1 clock.

## Scope and the loop distinction

If all n>1 descend, strong induction gives that every positive integer reaches 1. Conversely, reaching 1 necessarily includes a descent. This proves both implications to the displayed finite-stabilization property. The construction also applies to any computable stopping test: use the first step when the computation halts instead of first descent. Thus, even under the countability, local finiteness and decidable-operation promises above, **there is no uniform algorithm deciding finite height for all such computable presentations**, by the halting problem. The encoding alone cannot settle the arithmetic.

For finite **centerless** groups, a strict canonical tower step increases the group order; a repeat of isomorphism types forces stabilization rather than a proper loop. The separate problem of a finite **centerful** group with eventually periodic but nonconstant Aut-isomorphism types is stated in [Thomas's survey, Chapter 5](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=108). At a centerful step the conjugation map can have a kernel, so this order argument no longer applies. The [general transfinite termination theorem](https://arxiv.org/abs/math/9808014) is not a proof against finite-stage abstract loops. Nor does the present reduction produce any such loop: it distinguishes finite height from strict change at every finite stage followed by stabilization at ω. No symmetry-preserving reduction to finite centerful loops or to the Chan–Pak tournament path-count conjecture is proved here.
