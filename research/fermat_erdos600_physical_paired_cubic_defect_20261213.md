# The paired cubic improvement occurs in the actual four-center chart

For the central chamber with four centers and page cap two, put b=2u,c=2v and W=u+v mod 5. Use units of one fifth of an edge. The exact eventual local loss table, indexed by W=0,1,2,3,4, is
```
L = (0,8,11,14,12).
```
Thus the [paired double-cover bound](https://github.com/eliottcassidy2000/math/commit/a5cdb02cc5cbb64dca88407912c6aa0affa2acff) is genuinely stronger for physical charts, not just synthetic tables. The proof below supplies an exact integer exclusion and verified simple graphs. It uses the [central period lattice](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) but does not infer numerical losses from that lattice.

## Certifying the loss table
For a chart with E edges put D=48(b+c)-10E, twice the loss in the table units. From the [local charge proof](https://github.com/eliottcassidy2000/math/commit/12f5eabf5a59ff111c78f79d17d5e79169c74004), each empty-type vertex costs 48, each missing page on a spoke of type size s costs A_s=(19,7,3,1)_s, and each cross contact between nonempty types S,T costs |S∩T|(A_|S|+A_|T|)-10. All these are nonnegative. Zero-cost cross contacts are exactly a size-two and a size-three type meeting at one mark.

For even b,c, the integer value L=D/2 must be congruent to 3W mod 5. To exclude every strict improvement on the claimed five values, it suffices to test D≤18. The [integer-only replay](https://github.com/eliottcassidy2000/math/blob/7499c025ccfda16e9e031c1ce85936ccefc89507/research/fermat_erdos600_four_center_loss_certificate_20261213.cpp) exhausts 6,098,444 multisets of positive-cost contact types. For each such multiset let P_(S,i) be the number of charged, non-tight pages incident to the indicated pool and center mark. Here is why the search covers every actual graph, without a bound on b,c:
1. There are no empty-type vertices at this budget. A size-one or size-four pool has no zero-cost contacts. Its count n is therefore between max_i ceil(P_(S,i)/2) and min_i P_(S,i), and its spoke deficit cost is fixed by that n.
2. For each size-two or size-three type S and center i in S, there is exactly one tight opposite type T=(A minus S) union {i}. Each tight edge contributes one page on both ends, so the sum of non-tight pages and missing pages at marks (S,i),(T,i) has difference 2(n_S−n_T). Only nonnegative integers for missing pages need to be tried, each charged by A_s.
3. The resulting differences must agree around cycles. In each of the two connected orientation components, integrate them up to one additive constant. Those two constants change (b,c) by (6,4) and (4,6), preserving both width parities and (b+c)/2 mod 5. Thus the representative chosen by the replay loses no tested residue. Relaxing nonnegativity of core pool counts here is harmless for a necessary exclusion. It is not used as a sufficiency test.

562 core profiles pass the difference-cycle check. The only candidate (W,D) pairs are (0,0),(0,10),(1,16). In particular every strictly better value proposed by the congruence test is excluded. Compile the certificate with C++17 and optimization; no optimization solver or floating bound is used for the exclusion.

For the opposite inequality, these [five simple witnesses](https://github.com/eliottcassidy2000/math/blob/9adb28e917440edb4b93581b96b7bf452e00eb7a/research/fermat_erdos600_four_center_witnesses_20261213.py) have widths (40,40+2W) and edge counts (384,392,401,410,420). The replay reconstructs every spoke and contact and checks the one-to-two page condition. These attain the table. Adding either orientation's exact zero-loss blocks lifts each to every sufficiently deep pair in its central lattice class: the differences in that class have integral coefficients in (6,4),(4,6), and sufficiently deep widths make both coefficients at least two. This proves eventual equality in the whole stated regime.

## Sharp physical cubic comparison

Index the following vectors by W=0,1,2,3,4 and continue using fifths of an edge. The old independent double-cover bound d L(2W)/2 together with L(dW), lifted to the compulsory residue class 3dW mod 5, gives
```
(0,19,18,12,21).
```
Putting the actual table into the conserved paired ledger gives
```
(0,19,23,22,26).
```
Three residues improve, by 5,10,5, i.e. one, two, and one actual edges. A cubic charge graph has three off-diagonal labels a,b,c; its loops are W−(a+b)/2, W−(a+c)/2, W−(b+c)/2 in F_5. The following standard-library replay checks all cases:
```python
from itertools import product, combinations_with_replacement
L=(0,8,11,14,12)
old=[]; paired=[]; hub=[]
for W in range(5):
    old.append(next(x for x in range(1,200) if x%5==9*W%5
                    and 2*x>=3*L[2*W%5] and x>=L[3*W%5]) if W else 0)
    paired.append(min(L[a]+L[b]+L[c]+L[(W-3*(a+b))%5]
                      +L[(W-3*(a+c))%5]+L[(W-3*(b+c))%5]
                      for a,b,c in product(range(5),repeat=3)))
    rows=[]
    for ms in combinations_with_replacement(range(5),3):
        h=(W-sum(ms))%5
        rows.append((sum(L[2*m%5]+L[(h+m)%5] for m in ms),h,ms))
    best=min(x[0] for x in rows)
    assert [x for x in rows if x[0]==best]==[(best,0,(0,0,W))]
    hub.append(best)
assert old==[0,19,18,12,21]
assert paired==hub==[0,19,23,22,26]
assert paired==[L[W]+L[2*W%5] for W in range(5)]
```
The [bridged cubic construction](https://github.com/eliottcassidy2000/math/commit/374867ff88f99f5b4a390ed27b69864a907f91dd) attains L(W)+L(2W). So the universal lower bound across cubic marked charts is sharp for each residue, already on triangle-free shores. The [three-lobe hub construction without a perfect matching](https://github.com/eliottcassidy2000/math/commit/6b1549d3851938707316237f07599908ce8c1764) also attains it; within its contracted hub model all nonzero mass must optimally sit on one lobe, up to lobe permutation. This last assertion is only about reduced mass coordinates, not uniqueness of the underlying graph.

These are actual edge losses in a fixed projection with four centers, cap two, central widths, and cubic shore. They do not decide either limit of [unrestricted Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i?mode=counterexample). A new step would have to show that enough useful projected charts coexist in an unmarked extremal sequence, or replace the projection entirely.
