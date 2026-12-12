# A fixed-size pivot improves the explicit Darby capacity gap to 10^-44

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
