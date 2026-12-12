# A fixed-size pivot improves the explicit Darby capacity gap to 2·10^-19

**Strongest bound (same-session addendum): 28/43 minus 2·10^-19.** First the fixed-size pivot scheme below improved Shannon's 10^-104 to 10^-44. Then [Gauss's independent square-root/tent argument](https://github.com/eliottcassidy2000/math/blob/9737ac6090c16840356cc50442da1e73b25863f94eb/05-knowledge/results/gauss_erdos592_explicit_capacity_gap_ferrers_cluster_stability_20261212.md) reached 10^-23. Combining Gauss's sharp scalar slack estimate and tent transfer with the fixed-size pivot and aggregate open-path edits below gives the stronger value. See the addendum at the end. The finite witness size is still not explicit, and #592 is not settled.

2026-12-12. [Shannon's quantitative Darby theorem](https://github.com/eliottcassidy2000/math/commit/b2c4283aca4c8b598da27b97c20a3dc52338d9c4) gives the nested moment transfer and an explicit gap 10^-104. Keep its ordered Ferrers compression and the same moment transfer. Two changes to the ordinary-kernel estimate yield
```
capacity(Darby Gamma_1) <= 28/43 - 10^-44.
```
The changes are to take **fixed-size** pivot neighborhoods, paying for the final residual by its missing degree, and to charge repairs of all cross rectangles against **one** open-path budget. This is still not a practical witness size, a finite palette, or a resolution of Erdős #592.

## Use the two moments before throwing away small clusters

Write D=h-(11/18)m+1/6 for the original kernel's slack. For 0<eta<=10^-8 assume D<=eta^4. Use Shannon's packing/deletion and endpoint estimate as inputs, with the same notation F for the Ferrers board and V for its upper-triangular subkernel. Put Q=1-(V+V^T), the binary complement, with degree d_Q. There is K in {3,4} for which, writing beta=80 eta² and s=1/K, the original estimates give:
```
w <= beta,   open directed two-path mass of V <= beta,
int |d_Q - s| <= sqrt(beta)+24 eta² <= 10 eta.
```
Here w is the defective complement-wedge probability. The first two bounds use 6D+72 sqrt(D)<=beta, and the degree estimate uses the variance bound and |m-m_K|<=12 sqrt(D). Also ||F-V||_1<=3D and h(W)-h(F)<=D.

As in Shannon's pivot algorithm, let b(x) count defective wedges with x as middle plus twice the count with x as one specified endpoint. Its integral is 3w. Remove the set B_0 with b>sqrt(beta), of measure at most 3 sqrt(beta). On the remainder, while there is a pivot x whose residual Q-neighborhood has size at least 1/16, take that neighborhood as a clique class. Missing edges within it and Q-edges to the remaining set cost at most 3 b(x) in total L¹ edits. There are at most 16 classes, so these edits cost at most 48 sqrt(beta); removing edges incident to B_0 cost at most 6 sqrt(beta).

The final residual R has internal Q-degree below 1/16. Its **original** degree can also meet B_0 or the already separated classes, costing at most 3 sqrt(beta) and 48 sqrt(beta) in integrated degree respectively. Hence
```
(s-1/16)|R| <= 51 sqrt(beta)+10 eta <= 469 eta.
```
Since s>=1/4, the cost to wipe its internal edges, at most |R|/16, is <=157 eta. The resulting disjoint union Q' of clique squares plus a zero residual is within Delta<=700 eta of Q.

The sum of the degree deviations from s in Q' is at most 710 eta. Discard the classes of size less than s/2 and the zero residual; they have total mass <=8*710 eta=5680 eta. For the retained classes their total absolute size deviation from s is also <=5680 eta, since each contributes its size times its deviation to the degree integral and has size >=s/2. If there are L such classes, |1-Ls|<=11360 eta<s, so L=K. Every retained class has size at least 1/5. This avoids the extra square root from making the tolerance on each class small before knowing how many substantial classes exist.

## Pay for direction repairs once

On the retained classes make the orientation complete between classes and empty within classes; orient a pair in rank order. This agrees with V on every retained original support edge because V is upper triangular. Call the cross orientation Z. The total support edit on such pairs is <=Delta. Let P be the probability of a directed two-step path in Z whose endpoints are in the same class and whose middle is in another retained class. A changed triple must meet one of the edited pairs, so
```
P <= beta+3 Delta <= 2101 eta.
```
For classes I,J let P_(I,J) denote that subintegral when the middle is in I and the endpoints in J. In the I-by-J rectangle, the row-majority approximation has unnormalized error <=2 P_(I,J)/|J|<=10 P_(I,J): the integrated row tie probability is p(1-p), and min(p,1-p)<=2p(1-p). The column-majority cost is likewise <=10 P_(J,I). The two majority predictions disagree on at most the sum of their errors. Since independent uniform choices of the two coordinates give independent row and column predictions, replacing all row majorities by the more frequent one costs at most their disagreement with the columns. The total constant-direction cost for I-by-J is therefore at most 20 P_(I,J)+10 P_(J,I). Sum once over each unordered pair; the total cost over one rectangle per pair is at most 20P, and reversing each wrong direction in the whole ordered kernel costs at most 40P.

The resulting directions cannot contain a cycle on three classes: independent uniform labels in a putative cycle of classes would follow all three prescribed directions with probability at least 1-25*20P>0, because each class size is >=1/5. But the actual pre-repair orientation is by a single label order, so this is impossible. Thus the repaired directions order the K classes. Now assign the discarded mass and balance to equal sizes, moving or assigning at most 11360 eta of labels in total. Charging at most twice this amount for pairs touching them gives a canonical equal-part ordered kernel C satisfying
```
||V-C||_1 <= 700 eta + 40*2101 eta + 2*11360 eta < 110000 eta.
```

## Undo the Ferrers packing and reuse the moment gap

The row mass of F differs from that of C by at most 110000 eta+3D in L¹. As in the original proof, sorting the canonical row masses cannot increase this discrepancy to the sorted row profile of F. Apply the same row-fill penalty for rank-Ferrers boards, namely error <=2K times (D+3 times the sorted row discrepancy). We get, with room in the constants,
```
||W-F_K||_1 <= 3000000 eta     whenever D <= eta^4.
```
Use eta=10^-10 and delta=10^-44 in Shannon's nested subsequence and moment transfer. Its original bound E D <= (43/18)delta makes the mean replacement error at most
```
alpha <= 3000000 eta + (43/18)delta/eta^4 < 1/1600.
```
The same outer-versus-inner moment bounds are then incompatible because 19/1032>29/1600+34 delta. This proves the claimed capacity gap using the actual-host nested diagram. No new thinning assumption is made.

## Exact arithmetic receipt

```js
const E=10n**10n,D=10n**44n,A=1600n;
const n=3000000n*18n*D+43n*E**5n,d=18n*D*E;
if(n*A>=d || 29n*1032n*D+34n*1032n*A>=19n*A*D)
  throw Error("no final margin");
```
The receipt checks the final parameter margin, not the graph edit lemma. An invalid alternative is to discard a residual merely because its neighborhoods are small; without the degree charge, its vertex mass can remain near one.

Archive cues: [residual degree filtration](https://github.com/eliottcassidy2000/math/commit/50c8a5bf), [Galois ramification cluster trees](https://github.com/eliottcassidy2000/math/commit/7b8787b0), and [exact pivot/endpoint decoders](https://github.com/eliottcassidy2000/math/commit/56fbaf23).


## Addendum: Gauss's linear wedge estimate meets the fixed-size pivot

Use the scalar gate and Goodman identity from Gauss's proof as inputs. Let eta=sqrt(D). After Ferrers deletion they bound the defective complement wedge mass by beta=18 eta² and give
```
int |d_Q-1/K| <= 3 eta+72 eta² <= 4 eta   (eta<=10^-6).
```
Gauss uses increasing rank for the outdegree, so the retained kernel is lower triangular rather than upper triangular. Reflect that rank for the fixed-pivot argument, or use the reversed order consistently. The retained Ferrers orientation is transitive, so its open directed two-path mass is zero. In particular the fixed-pivot/aggregate repair proof applies with the new beta and degree bound.

Here are all the modified constants:
- sqrt(beta)<=4.25 eta. The same residual inequality yields (s-1/16)|R| <= (51*4.25+4)eta. Its internal edit is <=74 eta, so Delta<=54*4.25 eta+74 eta<305 eta.
- The degree deviation of the cluster union is <=310 eta. The mass outside substantial classes and the sum of their size deviations are each <=2480 eta. For eta<=10^-6 their number is K, their sizes are >=1/5, and at most 4960 eta labels need assigning or moving.
- P<=beta+3 Delta<=916 eta. The constant-direction edits summed over one rectangle per pair are at most 20P as before. The cyclic-class gate is valid since 25*20*916 eta<1 in the stated range. Consequently the full distance from the retained Ferrers kernel to the balanced ordered kernel is <=(305+40*916+2*4960)eta<47000 eta.
- Sorting the degree values and reversing the row fill now costs at most 8(D+3(47000 eta+3D))<1200000 eta, exactly as in the earlier reverse-packing step.

For eta>=10^-6 the resulting bound ||W-F_K||_1<=1200000 sqrt(D) is automatic from L¹ distance <=1. The zero-slack case follows by the equality theorem or applying the proof with arbitrarily small positive eta and choosing one of the two rank models. Thus the estimate is global and can be averaged by Jensen, not truncated at a threshold.

For delta=2·10^-19 the mean per-bit replacement cost is at most epsilon=1200000 sqrt(43 delta/18)<1/1200. Gauss's tent contradiction requires 1/86 <= (41/3)delta+13 epsilon, which is impossible. Its nested Ramsey reduction and its treatment of arbitrary special-spoke dependence are unchanged. The rational checks are:
```js
const Z=10n**19n,A=1200n,C=1200000n;
if(C*C*43n*2n*A*A>=18n*Z || 86n*(82n*A+39n*Z)>=3n*Z*A)
  throw Error("no final tent margin");
```
