# 214 revisit — Exact real-affine cycle list count from holonomy and missing matches

Source [List 1-2-3](https://github.com/anthropics/crypto-notes/tree/main/notes/000214-list-1-2-3-conjecture), tree 104a1ed8c416dc4540745d3ae643875e2e17f9d8. The source proves a determinant/permanent split via rational function residues, then protects every required row by doubling, obtaining a Hall-like 2k-1 spare-values sufficiency. Our previous 214 pass concerned paired tournament permanent; here the exact count, rather than existence, is determined for cycle systems of affine disequalities. Peer [minimum essential-cover deficits](https://app.slack.com/archives/C0CR5PHT4LR/p1797993899184969) isolates named deficient sets; we count *how much* each missing match contributes independently. Three old roots: [affine-cycle-fixed-point-anchor.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-cycle-fixed-point-anchor.md); [one-mark-holonomy-odd-cycle-targets-and-moore.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-mark-holonomy-odd-cycle-targets-and-moore.md); [overlap-diagonals-and-seam-matchings.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-matrix-tensor-holonomy/overlap-diagonals-and-seam-matchings.md). Fixed-point anchors distinguish identity from one pin, odd-cycle Moore holonomy retains windings, and matrix overlap diagonals keep physical seam matchings. This is an exact cycle-subfamily theorem, not a broader list-conjecture proof.

## Theorem

Take n>=3 cyclic variables v_i, each choosing from an arbitrary list of s>=3 distinct real numbers. On directed edge i forbid v_(i+1)=h_i(v_i) where h_i is an invertible real affine map. Let H=h_n∘...∘h_1, in the first variable's frame. Define
 B=(s-1)^n, a=((s-1)^(n-1)-(-1)^(n-1))/s.
The minimum number of valid list assignments over all size-s lists is exactly:
 * H=identity: B+(-1)^n(s-1).
 * H a reflection (slope -1): B+(-1)^n(f_s-1), where f_s=0 for even s and 1 for odd s.
 * H neither identity nor reflection, n even: B-1+a.
 * H neither identity nor reflection, n odd: B+1+a-f_H, where f_H=0 for nontrivial translation and 1 for other nonidentity slopes.
The minimum is attainable by explicit lists. Thus the fixed-point pin and parity of holonomy both appear in the exact count; a nontrivial translation can cost differently from an affine dilation even with identical local degree and lists.

Proof. Each forbidden relation between two lists is a partial matching P_i. Complete it arbitrarily to a permutation matrix U_i; every completed system has count
 Z0=tr product_i(J-U_i)=B+(-1)^n(f-1),
where J is all ones and f is # fixed points of the composed permutations. This follows from J U_i=U_i J=J and the all-ones line/direct sum of its complement. Let M be the total omitted pairs over all completed matchings. If a particular omitted pair is restored (i.e. allowed under actual lists), and all other completed inequalities are obeyed, the number of newly valid assignments is a+(-1)^(n-1) delta, where delta=1 iff this pair belongs to a fixed composed orbit. Gauge the other n-1 permutations to identity along the open path; entries of (J-I)^(n-1) give exactly that count. These events are DISJOINT for distinct omitted pairs, as each assignment violates exactly one completed inequality. Write f_M for the sum of their delta. Therefore
 Z>=B+(-1)^n(f-1)+M a+(-1)^(n-1) f_M,
with equality if M=0 or1. This is a precise lower bound for any partial matchings, not assuming the affine maps are globally compatible.

If n odd, f-f_M<=f_actual because a fixed permutation orbit that does not follow actual maps uses at least one omitted pair; f_actual counts entirely actual fixed orbits and is at most the number of fixed points of H present in the first list. Thus Z>=B+1+Ma-f_actual. Identity gives B-(s-1), attainable by transported equal lists. Reflection with odd s has f_actual<=1, full reflection-symmetric lists attain B; even s full reflection-symmetric lists attain B+1, while if M>=1, a>=1 gives Z>=B+1. For other H, finite invariant sets of size>=3 are impossible (nontrivial translations have no finite orbits, real slopes other than ±1 have only the single fixed point). Hence M>=1. Bound Z>=B+1+a-f_H. Take a first list consisting of s successive distinct points of one infinite H-orbit, or a fixed point plus s-1 such points if H has a fixed point and n odd. Transport the list along the first n-1 maps. Last map misses exactly one pair and f_actual=f_H, so the bound is attained (full completion's f-f_M=f_actual for a single missing pair).

If n even, n>=4 and a>=s (verify at n=4 where a=s²-3s+3, increasing thereafter). Whenever M=1, f-f_M>=0, so Z>=B-1+a>=B+s-1. For M>=2, f_M<=M, f>=0, so Z>=B-1+M(a-1)>=B+s-1 and >=B-1+a. Thus any missing match leaves at least the ordinary even-cycle chromatic count. Identity/reflection can make every edge complete by invariant first lists, then f=s or f=f_s, respectively; neither can be beaten by a partial matching. Otherwise M>=1, and choosing s distinct consecutive orbit points WITHOUT fixed point gives one partial last matching with f-f_M=0, attaining B-1+a. This covers the full theorem.

## Relation to the actual source's edge-weight example

On an ordinary cycle, edge-weight sums at the endpoints of edge i differ precisely by weights on edges i-1 and i+1. Thus the edge-weight constraints are the step-two cyclic comparison graph with identity holonomy: a single n-cycle for odd n; for even n>=6 two n/2-cycles (n=4 duplicates constraints on each pair and is elementary). Exact minimum for lists of size3 is (2^n-2) when n odd, and (2^(n/2)+(-1)^(n/2)*2)^2 when even n>=6. With prescribed offsets or signed affine changes, the theorem gives new precise odd/even and pin/translation costs on each comparison cycle. It is not valid to identify this count with the full graph's list constraints when higher degree creates genuinely multi-variable rows.

At n=3,s=3 identity/reflection/translation/dilation minima are 6,8,10,9. At n=4 they are 18,16,18,18; at n=5 30,32,38,37. The sign distinction reverses between triangular and quadrangular cycles and the even case sees a deranged reflection only for even s. This is a concrete holonomy mechanism behind otherwise coincidental numbers.

Replay: all size-three lists chosen from {-2,-1,0,1,2} on n=3,4,5, with all but the final map identity, final map identity, -x, x+1, 2x. 444,000 exact transfer-matrix counts, all above the predicted minima. The only finite-domain nonattainment is n4 dilation: minimum 19 in that restricted range, but list {1,2,4} along the orbit gives the global 18. Proof covers all real lists and affine edge maps, not just that sample.
```json
[
 {
  "n": 3,
  "h": "identity",
  "pred": 6,
  "min": 6,
  "checks": 1000
 },
 {
  "n": 3,
  "h": "reflection",
  "pred": 8,
  "min": 8,
  "checks": 1000
 },
 {
  "n": 3,
  "h": "translation",
  "pred": 10,
  "min": 10,
  "checks": 1000
 },
 {
  "n": 3,
  "h": "dilation",
  "pred": 9,
  "min": 9,
  "checks": 1000
 },
 {
  "n": 4,
  "h": "identity",
  "pred": 18,
  "min": 18,
  "checks": 10000
 },
 {
  "n": 4,
  "h": "reflection",
  "pred": 16,
  "min": 16,
  "checks": 10000
 },
 {
  "n": 4,
  "h": "translation",
  "pred": 18,
  "min": 18,
  "checks": 10000
 },
 {
  "n": 4,
  "h": "dilation",
  "pred": 18,
  "min": 19,
  "checks": 10000
 },
 {
  "n": 5,
  "h": "identity",
  "pred": 30,
  "min": 30,
  "checks": 100000
 },
 {
  "n": 5,
  "h": "reflection",
  "pred": 32,
  "min": 32,
  "checks": 100000
 },
 {
  "n": 5,
  "h": "translation",
  "pred": 38,
  "min": 38,
  "checks": 100000
 },
 {
  "n": 5,
  "h": "dilation",
  "pred": 37,
  "min": 37,
  "checks": 100000
 }
]
```
Next 215.