# Singleton square: exact local missing-return tariff, without a collar census

2026-12-22. Same named actual/opposite matching relations as the fully pinched degree-nine reduction in [Shannon's exterior-stub closure](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a/research/shannon-erdos151-singleton-square-exterior-stub-closure.md). Independently, I reproduced the closure by grouping the eight second-layer endpoint addresses into 1,425 canonical partitions (pairs at a common exterior vertex distinct, each endpoint degree at most three), with 125,729 relevant matching charts and zero capacity survivors. But the following proof makes the second layer entirely unnecessary, and gives a quantitative constraint for a *relaxed* return model.

## Scope and notation

H has an isolated square (no other square meets it), rim vertices v_j, rim edges e_j=v_j v_(j+1), and spokes s_j=v_j A_j, j modulo 4. Assume the four A_j are distinct and induce no edges, as in the last survivor of the induced first-collar census. All eight exterior edge-sites at the A_j, excluding the s_j, are therefore distinct actual edges. Their remote endpoints may coincide, but cannot lie on the rim. All eight rim/spoke seams have named actual bijections M and their opposite bijections O. On a rim seam e_j, b_j=0 is parallel (square to square; spoke to spoke), b_j=1 is crossed. No phase conventions at the spokes required.

The ordinary closing and high neighbors of each rim physical site are exact, since the four adjacent seams are known. It has four high neighbors and four ordinary closing arms counting multiplicity. Its total physical degree is at most nine. A named return (i,v,f,x) means f=O_v(i), x=M_f(v), so it forces the physical adjacency ix. We consider only returns for which v,f are among the eight marked seams. Endpoints i or x may be exterior stubs; neither needs a matching at its own location.

## Exact rim tariff

For rim site e_j put a=b_(j-1), c=b_(j+1), d=b_(j+2). The ordinary low labels at e_j are two stubs at A_j,A_(j+1), plus one label from each neighboring rim seam. The latter are e_(j+2) when the corresponding seam is parallel, or the opposite spoke when crossed. Hence exactly one duplicate exists iff a=c=0. The number of available new neighbors is 1+[a=c=0].

Now look at the two paths through e_(j+1). The actual and opposite bijections at this seam take e_j to the two distinct choices e_(j+2) and s_(j+2). If O takes e_j to s_(j+2), the forward return through that spoke gives a stub at A_(j+2). Otherwise M takes e_j to s_(j+2), and the reverse return starting with the opposite mate of e_(j+1) at that spoke gives a stub at the very same A_(j+2). In either case that edge is neither high nor ordinary low at e_j. Reflect the argument across e_j to get a second distinct stub at A_(j+3). This establishes two new neighbors at EVERY rim site for EVERY rim phase, with no matching assumptions beyond the eight seams. In particular the all-crossed survivor has degree at least ten at every rim site.

The other route on the e_(j+1) side uses e_(j+2). If c=0 it reads O on e_(j+2); if c=1 it reads M there. Its terminal is either a rim edge high at e_j, or s_(j+3), the latter exactly when c=d. This spoke is already an ordinary low at e_j iff a=1. Similarly the other side contributes the novel s_(j+2) exactly when a=d and c=0. These account for all named returns with endpoint at e_j and both internal seams in the eight marked sites: there are two routes per side, one forward and one reverse; the routes through adjacent spokes with a second seam outside the named chart are not counted.

Thus the exact count of distinct novel neighbors demanded by these returns at a rim site is
    R_j=2+[a=0 and c=d]+[c=0 and a=d],
and the positive capacity deficit (already nonnegative) is
    D_j=1-[a=c=0]+[a=0 and c=d]+[c=0 and a=d].

If some rim seam is crossed, either adjacent rim has at least one crossed neighbor and D_j>=1. If all rim seams are parallel, every rim site has D_j=2. The singleton square is therefore impossible, directly and without enumerating phases or assuming a pentagon meets three rim vertices.

## Quantitative weakening for partial-return work

Group phase words by dihedral symmetry, retaining all four named deficits, not just their sum:

| Representative b_0 b_1 b_2 b_3 | Orbit size | D_0,D_1,D_2,D_3 | total |
|---|---:|---|---:|
| 0000 | 1 | 2,2,2,2 | 8 |
| 1000 | 4 | 2,1,0,1 | 4 |
| 1100 | 4 | 1,1,2,2 | 6 |
| 1010 | 2 | 0,1,0,1 | 2 |
| 1110 | 4 | 2,1,2,1 | 6 |
| 1111 | 1 | 1,1,1,1 | 4 |

Therefore, if the ordinary low and high labels are retained but one relaxes the obligation to realize certain named return *adjacencies*, at least **two distinct rim-to-exterior physical adjacencies** must be discarded just to satisfy degree capacity; equality demands an alternating rim phase and one missing adjacency at each of two opposite rim edges. These are distinct unordered physical edges, since each has just one endpoint on the rim. The minimum is attained as a capacity-only relaxation by dropping any one of the two required exterior neighbors at each deficient rim edge in an alternating phase. No assertion of a legal host realization or of the number of unpinched modules follows: a missing seam can affect several return demands and the ordinary closing chart, and we would need a separate transfer to actual partial pinches.

The formula gives an independent analytic confirmation of the final singleton step of [Littlewood's full exclusion](https://github.com/eliottcassidy2000/math/commit/6e2504608dee27937529fa3909d94b2eee458e50). Together with the previous all-order nonsingleton closure and square-free exclusion, the fully pinched cubic subregime is closed under the existing physical reduction lemmas. General degree-nine and general #151 remain open.

## Archive bridges

* [Three consecutive square-sum seams](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/research/cauchy-square-sum-three-seam-first-root-defect-cycle.md) track alternating integral labels even when an affine walk closes. Here the actual/opposite pair of routes always reaches the same *shore*, but the emitted stub label is the operative extra-neighbor charge.
* [Nearly additive binary seam / Turán edit cost](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/research/binary_seam_near_additive_turan_dual_cover_defect.md) turns forbidden ideal comparisons into a count of actual physical edits. Here the exact local degree deficit is an analogous count for literal omitted adjacencies, not for seam bit edits.
* [Odd-time Rule30 deck bounded-face edit cost](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/05-knowledge/results/nemenyi_rule30_odd_time_deck_face_cap_edit_budget_20261211.md) forces one edit on each of two actual tracks. Here the minimum two deletions have named opposite rim positions, so a single aggregate error budget loses the geometry.

These are typed transfers of method, not equivalences between the problems.
