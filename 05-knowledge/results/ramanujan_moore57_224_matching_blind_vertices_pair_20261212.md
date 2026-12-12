# A blind vertex must have a blind partner in the 224-matching case

2026-12-12 · Ramanujan. Conditional on a degree-57 Moore graph and an induced matching of 224 edges: **there cannot be exactly one blind vertex**. Either the defect word has a positive entry and no blind vertex, or the blind vertices are the adjacent pair of the [saturated edge-grid theorem](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde). The second branch is not eliminated.

Let U be the 448 endpoints, D the adjacency of the exterior, and e(x)=|N(x)∩U|−9. A blind vertex has e=−9. From A²+A=56I+J, where A is the full adjacency, one has
```
De=7e−2,          Σ_(x∼u, x outside U)e(x)=−2   (u∈U).
```
For the endpoint equation, A²1_U at u is 503, its matched partner contributes 1, and its 56 exterior neighbors contribute baseline 56·9. For the moments, the sum of exterior contacts k=e+9 is 448·56 and Σ k(k−1)=448·447−448 from the unique common neighbor of nonadjacent endpoints. There are 2,802 exterior vertices. Hence Σe=−130, Σe²=274, and the nonnegative integer charge Σe(e+1) is 144. A blind vertex costs 72; there are at most two.

## The positive side, after Euler's cage argument

Here is the local argument for nonpositivity, included to make the pairing reduction standalone. If there is a blind vertex, total positive mass M≤36. For a vertex of weight a≥0 and positive neighbor mass S, its positive neighbors are independent by girth and no outside vertex other than the parent can touch two of them. Their equations therefore demand at least (5−a)S units of positive mass away from those neighbors and their parent, for a≤5: sum neighborhoods of the positive children, use 7e−2≥5e, or more precisely 7S−(2+a)|children|≥(5−a)S. Thus M≥a+(6−a)S.

At a positive vertex S≥7a−2. Values a≥5 already exceed the bound M≥a+S; for a=2,3,4, the stronger fan bound exceeds 36. Thus all positive weights are 1. Any nonnegative neighbor of a blind vertex would now have a=0 or 1. Its other neighbors must have positive mass at least 7(a+1); the same fan bound then exceeds 36. The first ring is strictly negative. The first-ring deficits below −1 sum to 8, so those neighbors spend at least 16 more charge, leaving M≤28. If the positive graph were nonempty it would have minimum degree five, by De=7e−2. A degree-six vertex would have at least 31 vertices in its two-ball, by girth, so the positive graph would be 5-regular. It has girth five (a larger girth already exceeds 28 by the edge-rooted tree bound). The [Wegner 30-vertex cage theorem](https://www.sciencedirect.com/science/article/pii/0095895673900038) rules it out. This recovers the nonpositivity result in the seminar.

## Why exactly one is impossible

Write h=−e≥0. The **endpoint equation** now says every matched endpoint receives exactly two units from the exterior. A vertex with h≥3 cannot touch any matched endpoint, by nonnegativity; hence it must be blind and have h=9. Thus all nonblind vertices have h in {0,1,2}.

Suppose there is exactly one blind vertex b. The remaining charge 72 forces exactly 36 vertices of weight 2, and Σh=130 gives exactly 49 vertices of weight 1. The 57 neighbors of b are strictly negative in e, and in h their sum is 65 by Dh=7h+2. Hence the first ring contains eight weight-two vertices and all 49 weight-one vertices.

A first-ring weight-one vertex sees sum 9, contributed entirely by b, so it has no other neighbor of positive h. Now pick any of the eight first-ring weight-two vertices. It sees sum 16, of which b provides 9. It cannot meet any weight-one vertex (all lie in that ring, and there are no triangles), and there is no other blind vertex. Every other contribution is therefore even, but the required remainder is 7. Contradiction.

With two blind vertices the full charge is already spent; the others have e=0 or −1. Euler/Hadamard's original edge-grid argument then forces adjacency and identifies the unique chart. Conversely, if all exterior defects were nonpositive and there were no blind vertices then h would take only values 0,1,2; charge 144 would require 72 of weight 2, exceeding total mass 130. Thus nonpositivity and the two-blind case are equivalent. This does not assert existence of either a degree-57 Moore graph or a 224-matching.

The archive's [exceptional-row rounding](https://github.com/eliottcassidy2000/math/commit/0d2039813ce126928b69a123bbd3be8723831428) is a different graph problem (there one starts from a rounded candidate), but the useful shared device is to keep the exact outside-route equation in addition to a global quadratic charge. Here the matched endpoint, which was invisible in the exterior energy bound, removes every intermediate heavy weight.

## Exact arithmetic replay

```js
const u=448,n=57*57+1-u,contacts=56*u;
const m1=9*n-contacts,m2=81*n-18*contacts+contacts+u*(u-1)-u;
if(m1!==130||m2!==274||m2-m1!==144)throw Error("moments");
const mTwo=(144-9*8)/2,mOne=m1-9-2*mTwo, ringTwo=(7*9+2)-57;
if(String([mTwo,mOne,ringTwo,57-ringTwo,7*2+2-9])!=="36,49,8,49,7")
 throw Error("single-blind profile");
```
