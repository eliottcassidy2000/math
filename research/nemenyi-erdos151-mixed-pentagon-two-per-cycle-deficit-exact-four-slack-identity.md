# Two units per pentagon: exact four-slack mixed-cover identity

2026-12-22. In the fully pinched cubic degree-nine reduction for Erdős 151, use the [private site two-cap](https://github.com/eliottcassidy2000/math/commit/6e64a2f33fd43fa0301c3ecc45535916af94f592), [Shannon's cluster charge](https://github.com/eliottcassidy2000/math/commit/48776effc522bf8ae8f0f7e9d431fb903a8abee5), and [Littlewood's exclusion of singleton/double square clusters](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2). The resulting all-order necessary density constraint is
```
delta = 2S+5T-N >= max(2T, 2c+Y),
N <= 2S+3T.
```
This is a theorem conditional on the established physical fully-pinched reduction and the linked local exclusions. It does not assert #151 itself.

## 1. The 157-word bank reduces to 57

Use P=private (exactly one pentagon and no square), R=repeated pentagon off-square, Q=square-covered. In a cubic graph any two distinct cycles through the same vertex must share at least one of its incident edges. Hence (i) every Q site on a pentagon has a neighboring Q site along that pentagon; (ii) every R site has a neighboring non-P site along it. A P site is on neither another pentagon nor a square. In particular every non-P has a non-P neighbor. If two P sites are nonadjacent on C5, the singleton site between them has no non-P neighbor, impossible. If the two P sites are adjacent, the earlier reciprocal-center proof forces all the other sites Q.

Thus each pentagon has either zero P, one P, or the exceptional adjacent pair PPQQQ up to rotation. There are 17,35,5 words of those types respectively (57 of 243). The first count is the number of cyclic Q masks with no isolated Q (empty; five length-two blocks; five length-three blocks; five length-four blocks; all five). With one P fixed, the four-site chain has seven Q masks without isolated Q (empty, three length-two, two length-three, one length-four). The exceptional pentagons with two P will be counted by A; pentagons with zero P by B.

## 2. Each exceptional pentagon consumes a non-tight cluster

The 3 consecutive Q sites of PPQQQ belong to the same square cluster K. Indeed each endpoint Q of the length-two Q path must use its Q-Q edge as a shared square edge: its other pentagon neighbor is P and hence cannot be on a square. The two square edges meet at the middle Q, so lie in the same cluster. The two edges leaving K along this pentagon go to its two P-private sites. They are literal cluster ports. Different exceptional pentagons cannot reuse either port, because its exterior P site belongs to only one pentagon.

Write a_K=2s_K+2-v_K >=0 for square-volume deficit, D=sum a_K. Order squares by attaching along a shared edge. With r new vertices and t new edges, the open port count 3v-2e grows by 3r-2t <= r-2 <=0 for r>0 (t>=r+1), and is nonincreasing for r=0. A volume-tight cluster is a ladder; since singleton and double-square clusters have been excluded by Littlewood, a tight ladder has at least three squares. Its four degree-two ports occur at two end rungs. No two distinct ports are joined by an internal simple two-edge path of square edges. Therefore no exceptional PPQQQ pentagon can meet such a cluster.

A non-tight cluster has at most three open ports in the square union. Before the first step adding fewer than two vertices, the union is a ladder. If this step adds one vertex it must add at least two edges and reduces open ports by >=1. If no vertex is added, it must add an edge (a ladder's only existing four-cycles are exactly its earlier rungs); it reduces ports by >=2. All later steps are nonincreasing. Actual ports leaving the union cannot be more numerous than this upper bound, because additional edges only consume ports. Hence at most one exceptional pentagon can meet each non-tight cluster, as each spends two distinct ports. This yields the key inequality A<=#non-tight clusters<=D. It uses named private endpoints, not just an aggregate bound on I.

## 3. Exact identity

Let c be number of clusters, I pentagon incidences on square-covered sites, Y repeated pentagon memberships off-square, R number of repeated pentagon sites off-square. Every site off-square belongs to a pentagon by radius zero, and Y>=R. Each P-private site counted exactly once by its pentagon, so P=T+A-B. Therefore
```
5T-I = T+A-B+R+Y.
delta = D+I-2c+Y.
```
Eliminate R or Y to obtain the exact identity
```
2delta = 4T + (D+I-4c) + (D-A) + B + (Y-R).
```
All four slack terms are nonnegative: the first by Shannon's per-cluster theorem, the second by the port argument, the third by definition, the last by membership counting. This proves delta>=2T, independent of the square cluster count. It also retains Shannon's delta>=2c+Y. If equality holds in the new bound, every pentagon has a private vertex, all repeated nonsquare vertices have exactly two memberships, D=A (each non-tight cluster has a=1 and precisely one exceptional pentagon), and D+I=4c (tight clusters have i=4, non-tight clusters i=3). In particular the next local obstruction is precisely the a=1,i=3 cluster with an adjacent private pair; eliminating that configuration would remove every exceptional pentagon from the equality bank.

The two-private exclusion and whole collar geometry are essential: ordinary square/pentagon covers without physical return constraints do not obey the identity with all nonnegative summands.

Archive transfers: [March S11b isolated-position cancellation of tournament edge deviations](https://github.com/eliottcassidy2000/math/commit/5888ce911e3b65b69bdda3eafb140b7f8af2137c) is the structural cue to eliminate a singleton non-P between two P sites; [November S190 closed component-port transfer](https://github.com/eliottcassidy2000/math/commit/2361591c33978a696ce91dfdc2ddbb80a8685818) suggests conserving literal endpoints under cluster growth rather than guessing an aggregate signature; [July S210 discrete quintic Bonferroni certificate](https://github.com/eliottcassidy2000/math/commit/04a09c0abf412e436bf61a1cd77d6fe1f45c85a6) suggests retaining all correction terms rather than bounding only marginal incidences. The exact four-slack identity is this transfer in the cubic pinch model.
