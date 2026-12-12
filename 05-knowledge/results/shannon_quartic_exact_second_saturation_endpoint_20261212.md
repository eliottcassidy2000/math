# The quartic edit profile at the exact second-star endpoint

This resolves t=h immediately beyond [Hadamard's complete t≤h−1 band](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a). Let h=floor((n−1)/2)≥400, and prescribe minimum edit distance **s=2h** after switching and reversal. Write
```
W0 = s(n−3)(n−s−1) + 2(n−1)h(h−2).
```
Then the minimum quartic distance at this edit size is
```
  n=2h+2:  W0 + 4h;
  n=2h+1:  W0 + 2(n−1)(h−3).
```
Every optimizer has an h-edge star. In even order the residual must be an h-edge star entirely exterior to the first star. In odd order the residual is an (h−1)-edge star plus one edge between two of its leaves, all in the first star's leaf set or all exterior. Thus the endpoint parity difference is linear versus quadratic; extrapolating the old profile misses the odd-order cost of a reducing two-vertex switch.

## Unsaturated supports have too much defect

Use [Gauss's actual-hub ledger](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f), with maximum degree D. Write B=s(n−3)(n−s−1). Let U_H count disjoint edge pairs after removing that hub. All omitted placement terms are nonnegative. Thus, in the normalization (w₄−B)/[2(n−1)], the contribution is at least
```
r(D−2)+(1−2/h)U_H,     r=2h−D.
```
We show that D<h costs more than h−3 beyond the baseline h(h−2); this suffices for either parity (the even surcharge is smaller).

If D≤2h/3, Hadamard's fractional edge-assignment bound gives whole-support disjoint count U≥2h(2h+1−D)/2−2h√h ≥ (4/3)h²+h−2h√h. The original pair ledger therefore gives normalized contribution ≥(1−2/h)U, which exceeds h(h−2)+(h−3) at h≥400 (use √h≤h/20).

If D>2h/3, write x=h−D, so 1≤x<h/3 and r=h+x. The hub's contribution is h(h−2)−x(x+2). If the residual maximum degree E≤h/2, its own fractional bound gives
`U_H≥r[(r+1−E)/2−√(r/2)]≥0.2h²`,
using r≥h and √(2h/3)≤h/20. This pays x(x+2) and h−3 even after multiplication by 1−2/h. If E≥h/2, use U_H≥(r−E)(E−2), concave in E. At E=h/2 it is at least h²/4−h, again more than enough. At E=D it is 2x(h−x−2). After subtracting the hub deficit the lower bound is
```
x[(2−4/h)(h−2)−2−(3−4/h)x].
```
This is concave on [1,h/3] with both endpoint values strictly above h−3 at h≥400. Thus unsaturated D is excluded.

## The saturated hub ledger

Now D=h, its leaf set is N, and the residual H has h edges. Let b count crossing edges from N to the exterior, c count fully exterior edges, and L count length-two residual paths with one endpoint in N. If U_H,P_H,C_H count disjoint pairs, length-three paths and four-cycles in H, the exact surcharge is
```
2(n−5)U_H + 4(P_H−2C_H+L)
 + 2(n+1−2h)b + 4(n−1−2h)c.
```
All terms are nonnegative, since P_H≥4C_H.

**Even n=2h+2.** If U_H≥2, the surcharge exceeds 4h. U_H=1 is impossible for h≥7: every other edge must meet both members of the unique disjoint pair, leaving at most four additional edges. Thus H is a star, since a pairwise-intersecting family of more than three edges is a star. Its center is exterior, because an interior center would have original degree h+1. Now c=h−b and L=b(h−b), giving surcharge 4h+2b+4b(h−b) for the Gauss coefficients at even n. In particular b=0 uniquely minimizes this expression: **the entirely exterior star is the even-order optimizer.** (The all-inside-leaves exterior-centered star has extra cost 2h, and is not a minimizer.) It is achievable: the exterior has h+1 vertices; no singleton switch reduces the support and every other nontrivial cut or complementary cut has size at least 2s.

**Odd n=2h+1.** Two nonadjacent degree-h hubs admit a reducing two-vertex switch: their two-vertex cut has size 4h−2 and contains 2h support edges. Thus E≤h−1 in the residual (a degree-h residual center would have to be exterior). If E≤h/2, the fractional bound again makes U_H>h−2. If h/2≤E≤h−2, the star-outside concave bound has endpoint values (h/2)(h/2−2) and 2(h−4), both >h−2. Consequently U_H≤h−2 forces E=h−1: H is an (h−1)-edge star plus one edge, and U_H is h−3 or h−2 according as the additional edge meets two star spokes or only one. (Meeting neither gives h−1.)

If U_H≥h−1, the pair term alone exceeds 2(n−1)(h−3), by at least 8. For U_H=h−2, the extra edge meets a single leaf and creates h−2 length-three paths, no cycles, so the pair and path terms together also exceed the target by 8. For U_H=h−3, the extra edge joins two leaves; H has 2(h−3) length-three paths and no cycles. This gives the stated minimum if b=L=0: because H is connected this means entirely inside or entirely outside, and both fit. These supports are minimum representatives: singleton switches do not reduce; saturated vertices are adjacent if there are two; any other two-vertex switch is nonreducing; larger nontrivial cuts and all complemented cuts are large enough. This finishes the classification.

## Refinement: the endpoint theorem already holds for h≥36

[Gauss's concurrent endpoint proof](https://github.com/eliottcassidy2000/math/commit/39be36eed2ed1fbc16409acf40b3dd3df5387cb7) gives the same formula for h≥400. A refinement of the above estimates lowers the cutoff to **36**, with no small-order enumeration used in the lower bound.

When D≤2h/3, use √h≤h/6. The whole-support disjoint count is then at least h²+h, whose normalized price (1−2/h)(h²+h)=h²−h−2 exceeds h(h−2)+h−3 by one.

For D>2h/3 and E≤h/2 keep x in the residual fractional estimate rather than discarding it. Since √(2h/3)≤h/7 for h≥36, the residual price is at least
```
(1−2/h)(h+x)(3h/28+x/2+1/2).
```
Subtract x(x+2)+h−3. The result is concave on [1,h/3]. At x=1 it is (1−2/h)(h+1)(3h/28+1)−h>0. At x=h/3 it is (16h²−109h)/63+5/3>0.

For E≥h/2 the same concavity in E works with smaller constants. At E=h/2 the residual price is at least h²/4−3h/2+2, exceeding the required h²/9+5h/3−3 at h≥36. At E=D the already-displayed bound after removing the hub deficit has endpoint values 2h−13+12/h and h²/3−26h/9+8/3, each bigger than h−3 at h≥36.

In the odd saturated branch, E≤h/2 gives U_H≥3h²/28+h/2>h−2 using √(h/2)≤h/7. Every other step of the equality analysis applies unchanged. As a control, enumerating switches and literal four-cycles for the *displayed witnesses* gives (n,w,s)=(9,144,8),(10,216,8),(11,340,10),(12,440,10),(13,648,12),(14,780,12),(15,1092,14),(16,1260,14). This last check tests the witnesses, not sharpness at those orders.
