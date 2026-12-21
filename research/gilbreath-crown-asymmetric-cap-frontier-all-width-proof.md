# The sharp asymmetric three-color crown frontier, all widths

This finishes the all-width upper bound conjectured in [the cap-box rank theorem](https://github.com/eliottcassidy2000/math/blob/cc4100e272278d56de4a2e6f39205e2297f8ae41/research/gilbreath-crown-cap-box-rank-all-characteristics-asymmetric-frontier.md), using [Euler's even central-slice proof](https://github.com/eliottcassidy2000/math/blob/7d026cedd06e71fa77189903a65b051e38ca370f/research/euler-gilbreath-crown-even-central-cap-bound.md). No width enumeration remains.

For an all-one directed edit rectangle on three-color K-site inventories, cap each coordinate on the row shore by c_i. The column shore has caps K−c_i. The maximal product of simultaneously independent integral read capacities is exactly:
- K=2h≥4: U², U=binomial(h+2,2)−3. The only maximizing sorted row caps are (h−1,h,h+1).
- K=2h+1≥5: UV, U=(h²+3h−2)/2, V=U+h−1. Up to permutation, there are precisely six maximizing row cap triples: (h−1,h,h+2), (h−1,h+1,h+1), (h−1,h+1,h+2), (h,h,h+1), (h,h,h+2), (h,h+1,h+1).

The integral near-balanced constructions of the linked rank theorem attain these products. The same exterior reciprocal repair preserves *all* their independent matrix coordinates and removes the old cyclic torsion at K≥8.

## A universal ordinary-cell bound

Write T(n)=(n+1)(n+2)/2 for n≥0 and zero otherwise, L(x)=|x|(|x|+1)/2. Put s=Σc_i, n=s−K, x_i=n−c_i. The complementary box has n'=K−n and x'_i=−x_i. Under b_i=c_i−a_i a capped inventory becomes a composition of n with b_i≤c_i. No two cap violations can coexist because n−c_i−c_j−2=c_k−K−2<0. Hence the ordinary box sizes are exactly
```
N+ = T(n) − Σ_{x_i>0} L(x_i),
N− = T(K−n) − Σ_{x_i<0} L(x_i),
Σ x_i=2n−K.
```
Negative n or K−n means no carrier. Every hidden rank is bounded by its ordinary size. Given two nonnegative starting sizes B+≥B−, loss sum at least l, if B+−B−≥l then the product is at most (B+−l)B−: for total loss exactly l, the maximum is attained by subtracting all l from the larger side, and more loss cannot increase the product. In all cases product ≤(B++B−−l)²/4. Also T(n)T(K−n) decreases monotonically as n moves away from K/2, by the decreasing ratio T(k+1)/T(k).

## Even: off-central caps

By swapping shores assume n=h+D, D≥0, and write T=T(h), U=T−3. D=0 is Euler's proved case. For D≥3, if both sides are nonempty then
```
T(h+D)T(h−D) ≤ T(h+3)T(h−3) < U².
```
Indeed the last gap is (3/2)h²+(9/2)h−6>0 for h≥3. For D=2, Σx_i=4 gives total loss at least 5 (convexity of L, minimum at 1,1,2), and initial side difference 4h+6≥5. Thus
```
U²−(T(h+2)−5)T(h−2) = (3h−8)(h−1)/2 >0  (h≥3).
```
For h=2 the smaller ordinary box has at most one cell, while total hidden rank is just three; no tie.

For D=1, initial total ordinary size is 2T+1. If loss≥8, its sum is <2U and product<U². If loss=7, only x=(-1,0,3) up to permutation has sum2 and this loss. Its ordinary sizes T+h−4 and T−h−2 differ by 2h−2>0, so their product is strictly below the equalized U². For loss≤6, the complete sorted stencils are
```
x              exact hidden ranks
−1,1,2         T+h−5, T−h−2
0,0,2          T+h−5, T−h−2
0,1,1          T+h−5, T−h−2
```
These follow by direct substitution in the cap-box rank theorem (c_i=h+1−x_i); clamping caps at K=4 yields the same table. Their rank sum 2T−7<2U excludes them all. The central equality is therefore the unique even maximizing stencil from Euler.

## Odd: central and off-central caps

Write A=T(h), B=T(h+1), target P=(A−2)(B−5)=UV. Up to swapping shores put n=h+1+e, e≥0. For e≥3 the monotonicity bound T(h+4)T(h−3) falls below P (gap (5h²+23h−26)/2>0 for h≥3; otherwise one box is empty). At e=2 the sum of the x_i is 5, so loss≥7, with initial difference at least seven. Hence
```
P−(T(h+3)−7)T(h−2) = 3h²−4h+2>0.
```
At e=1 the x sum is 3, initial size difference 3h+6. For loss≥9 the ordinary-cell product is strictly too small since
```
P−(T(h+2)−9)T(h−1) = 2(h−1)²>0.
```
For loss≤8 all sorted stencils and their exact ranks from the theorem are
```
x              exact hidden ranks
−1,1,3         B+h−7, A−h−2
−1,2,2         B+h−7, A−h−2
0,0,3          B+h−7, A−h−2
0,1,2          B+h−6, A−h−1
1,1,1          B+h−7, A−h−2
```
Even the largest of these products misses P by exactly 2(h−1)². These identities include h=2 directly; no width cutoff.

At e=0, initial size sum A+B=(h+2)². Loss≥8 gives a product at most (A+B−8)²/4. Subtracting from P gives (h²+10h−8)/4>0. The remaining x sum1 stencils are
```
x              exact hidden ranks
−2,1,2         B−6, A−3
−1,0,2         B−5, A−2
−1,1,1         B−5, A−2
0,0,1          B−5, A−2
```
Precisely the final three attain P. Taking c_i=h+1−x_i and complementing gives the six sorted cap profiles stated in the theorem.

This completes the width-free optimization. The finite enumerations are just the fixed triangular-loss stencils in the tables, independent of K. Odd widths genuinely prefer unequal shore capacities; even widths restore equality at exactly one staircase offset. This is the finite tensor counterpart of the earlier odd/even tournament distinction, Ferrers two-shore partitions and the hexagon's third hidden direction. Actual consecutive-prime tape realization is not claimed.

## Small-stencil audit

The formulas in the tables can be independently checked by substituting into: 
```js
function fast(K,a,b,c){let F=x=>x<0?0:(x+1)*(x+2)/2,N=F(K)-F(K-a-1)-F(K-b-1)-F(K-c-1)+F(K-a-b-2)+F(K-a-c-2)+F(K-b-c-2)-F(K-a-b-c-3);let A=Math.max(0,K-a-1),B=Math.max(0,K-b-1),C=Math.max(0,K-c-1);if(!A&&!B&&!C)return (K-1)*(K-2)/2;let x=Math.max(0,Math.min(K,a+1)-Math.max(B,C)),y=Math.max(0,Math.min(K,b+1)-Math.max(A,C)),z=Math.max(0,Math.min(K,c+1)-Math.max(A,B));let r=Number(a<K&&x>0)+Number(b<K&&y>0)+Number(c<K&&z>0)+Number(a<K&&x===0||b<K&&y===0||c<K&&z===0);return N-x-y-z-1+r}
```
The all-width proof uses algebra and the cap theorem, not the range of any finite numerical audit.
