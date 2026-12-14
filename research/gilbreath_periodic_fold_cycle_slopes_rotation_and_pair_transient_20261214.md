# Cyclic time changes preserve fold-fiber slopes; exact two-center transients

2026-12-14. Extend [Euler's eventual fiber law](https://github.com/eliottcassidy2000/abstract-structures/blob/fb09a2d0d937c4394d670aead8c1fed82c10fac7/cards/marked-ray-escape/gilbreath-periodic-fold-fiber-law.md), [Ramanujan's exact attractor](ramanujan_gilbreath_periodic_suffix_exact_attractor_20261214.md), and the [active drift coordinate](gilbreath_inverse_drift_active_coordinate_20261214.md). The eventual slope on an individual cycle is invariant under a cyclic shift of the packet even though the first-entry representatives can change. For two centers we can price each cycle and the exact transient in closed form.

## 1. A cyclic shift transports the marked exterior residues

Let F=G∘H be a packet with nonnegative integer centers, sum S>0, and maximum M. Moving its first chronological part H to the end replaces F by F'=H∘G. Then H F=F' H. On periodic points H matches cycles of F to cycles of F' bijectively and with their periods unchanged. Indeed, if H collapses two periodic points, applying G would collapse their F-images, impossible since F permutes its periodic set. For surjectivity, G sends every F'-periodic point to an F-periodic point, and H G is F', a permutation of the F'-periodic set.

For each F-cycle C, mark the residues modulo S of the exterior first-entry points in its basin. This is well-defined using any sufficiently large integer in a residue class: F(x+S)=x for x>M, so different such exterior representatives merely delay entry. Let S_H be the sum of centers in H. If x is sufficiently large then H(x)=x−S_H. The intertwining shows that the marked residue set for H(C) under F' is exactly the old set translated by −S_H mod S. This holds for each cycle separately and keeps the correspondence of its cycle points. It need not preserve the first-entry time. By Euler's formula its cardinality is the eventual increment of the fiber at each target in the cycle over one cycle period.

Cyclic rotation thus preserves the multiset of cyclewise slopes, indeed the translated labeled basin spectra; it need not preserve the first-entry representatives themselves. Reversal has no such guarantee: forward packets (1,2,3) and (3,2,1) both have M=3 and S=6, but the first has fixed targets 1,2,3 with first-entry masses 2,3,1, and the other has fixed targets 0,1 with masses 3,3. Directly evaluate their six first-entry points 4,...,9 to check the marks.

## 2. The attractor directly from the all-reflection itinerary, when it has room

Put q_j=a_1−a_2+...+(−1)^(j−1)a_j and q_0=0. For any starting x, the all-reflection itinerary is valid exactly when

    max_(even j) q_j ≤ x ≤ min_(odd j) q_j,

with j running through the packet (and with x in [0,M]). Along this itinerary the value after j folds is (−1)^j(x−q_j); the inequalities simply say every intermediate value is nonnegative.

For a balanced even packet (q_d=0), if this interval has **positive length**, it is the entire eventual image J, and the return there is identity. Indeed it is invariant and hence contained in J. On the maximal surviving interval J every individual fold must preserve length (the total return does). In the interior of the smaller all-reflection interval, every fold is strictly in its reflecting half. Thus on J the same fold cannot switch to its subtracting half without cutting a nondegenerate interval and shrinking its length. This holds successively at every stage, and forces J to be contained in the displayed interval. For an odd packet apply the same test to two copies, for which the alternating displacement is zero; on the resulting positive-width interval the single return reflects about q_d/2. A singleton all-reflection interval is not enough for this argument.

If the centers lie in [A,A+B], let U−L be the positive width of that all-reflection interval (use two copies in the odd case). The actual settling time is at most M−(U−L): before stability each nested integer-endpoint image loses at least one unit of width. Thus the nontrivial drift-based invariant core also gives a settling bound independent of the common offset A whenever the width deficit is uniformly small. For example for the balanced even block (A,A+1,A+1,A), A≥2, the exact global attractor is [0,A] (identity) and the full bank [0,A+1] settles after one step.

## 3. Two-center pair: exact transient and entry masses

Take a>=1, b>=1 and the two centers a and M=a+b. Work in forward order. For F_up (a then M), on [0,M] the two formulas are

    F_up(x)=x+b for 0≤x≤a;
    F_up(x)=2a+b−x for a≤x≤M.

Thus F_up^t([0,M])=[min(tb,a),M]. For F_down (M then a), F_down(x)=|x−b| on the full bank, and F_down^t([0,M])=[0,max(M−tb,b)]. Both stabilize **exactly at t=ceil(a/b)**; both return by reflection on their limiting interval of width b. If b=1, the transient is a=M−1, matching the sharp general bound. The eventual linear fiber law need not describe inverse counts before this transient.

The E list is [M+1,M+S], S=2a+b. In either orientation F(x)=|x−S| for x in E (the first fold subtracts on this exterior list). Accordingly the entry weight at y in [0,M] is

    w(y)=1+1[1≤y≤a−1].

For the upward order, label the attracting interval by y=a+s, 0≤s≤b. Outside the interval the point adds b each step until first entry. The mass of the basin which *first lands* at each s, counting entry weights, is

    C_b=1,
    C_s=1+2 #{0≤y<a : y≡a+s mod b} − 1[s≡−a mod b],  0≤s<b.

Indeed the entry y=a+s itself has weight one; lower y in its residue class have weight two except y=0. A target with s=b−s is fixed and has eventual increment C_s per repeat. Otherwise the target is in the pair {s,b−s}, and the increment over two repeats is C_s+C_(b−s). The downward order's attracting interval is labeled by x=b−s using the conjugacy H(x)=M−x on the active interval (equivalently shift the packet at the M fold in the downward order). The cyclewise increment is the same by the residue-transport theorem. This prices the cycles individually, not just their total mass S. A finite integer replay checked 28,512 first-landing phase counts and both image-interval formulas for 1≤a≤48 and 1≤b≤33.

## Archive drawers and scope

- [The mod-49 Pell/packet ledger](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/moore_mod49_square_block_trefoil_pell_20261209.md) subtracts a common shift before comparing marked owner returns; here the shift of the exterior basin labels is literal translation by the moved block's center sum.
- [The isothermal sampling switch](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/STRESS_SPECTRUM.md) separates a change of representatives from a change of the underlying admissible family.
- [Paley rank-two Gram twins](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/lagrange_paley_prime_gram_rank_two_transpositions_20261211.md) prompted checking which apparent changes are exact relabelings and supplying a hostile beyond those relabelings.

These are exact laws for repeated shared driver packets. They can price a certified periodic facing boundary, but do not establish periodic supply or any new placement at the prime-3 wall.
