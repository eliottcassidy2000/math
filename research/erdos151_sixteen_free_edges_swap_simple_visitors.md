# Erdős #151: seventeen arbitrary free edges at order forty, via a swap

**Theorem.** Let G have maximum degree 9 and at least 40 vertices. If at most **17** edges lie in no triangle, G has a safe ten-set: a set containing no ambient maximal clique of size at least two. No placement or regularity hypothesis is imposed. If **no** free edge touches a degree-nine vertex, the proof permits **25** free edges instead. This is a swap result, not necessarily an extension of a whole neighborhood, and does not solve unrestricted Erdős #151.

The [matching exchange](https://github.com/eliottcassidy2000/math/commit/82edb4202882b8ceecba7793216b69992118aa56) replaces a link endpoint with clean outsiders from its edge. The [arbitrary-placement approach](https://github.com/eliottcassidy2000/each-problem/blob/56f5d993bd8fe94f1fa4b8f08052043086992c89/erdos-151/twelve-arbitrary-free-edges-order-forty.md) removes isolated link sites first. We keep two kinds of exceptional outsiders separate: those with **zero** and with **one** contact into the part of the link that remains. The first class cannot be assigned a fictitious baseline contact.

Fix a degree-nine center v. Use any 30 vertices outside N[v] for the ledger; all degrees and maximality are still in the entire graph. Put j equal to the number of isolated link sites, T equal to the other m=9−j sites, and e=|E(G[T])|. An exceptional outsider has a free edge to N(v); let b count them. Among these let z,s be the numbers with zero and one T-neighbor, respectively. Call an ordinary outsider clean if it has exactly two T-neighbors. Ordinary outsiders must see an edge of G[T], or they already extend N(v) safely. A clean outsider is assigned to its unique link edge. Write C for their number and c_ac for the number assigned to edge ac. Let s_a be the number of exceptional outsiders whose unique T-neighbor is a.

## Three exact swap rules

1. Removing the j isolates and a, then adding j+2 visitors all adjacent to a with no retained T-neighbor other than possibly c, is safe: cliques involving any added site extend by the omitted a, and cliques entirely among retained T-sites extend by v. In particular c_ac+max(s_a,s_c)≤j+1 in a counterexample, and s_a≤j+1 by itself. As every link site has degree at least one in T, summing gives C≤(j+1)e−ceil(s/2). This last inequality uses max(s_a,s_c)≥(s_a+s_c)/2.
2. If j≥1, assign each zero-contact exceptional outsider to one isolated link site it meets by a free edge. Each group is independent, as a triangle at the assigned isolate would contradict freeness. Any group of j+1 would extend T to a safe ten-set. Thus z≤j².
3. If z>0, fix one zero-contact exceptional outsider y. Any bucket of j+1 clean visitors for an edge must contain a neighbor of y; otherwise that bucket plus y gives the required j+2 additions after removing the j isolates and one edge endpoint. With y anticomplete to the retained T-sites and to the bucket, all resulting cliques are safe. The full buckets are disjoint and y uses at least one contact at an isolate; hence at most eight buckets are full and C≤je+8.

## A marked center: fourteen surviving numerical profiles, both impossible

Use a center with j≥1 when one exists. We have b≤17−j. At the active link the exterior capacity is 8m−2e. Each ordinary outsider uses two contacts, plus at least one extra if dirty. The exceptional outsiders consume at least s+2(b−z−s). Therefore
```
2e ≤ 8m−60+2z+s,
C ≥ 90−b−2z−s−8m+2e.
```
These maintain the correct zero-contact budget. Along with C≤30−b and the three swap rules, fourteen profiles remain, of the form (j,b,z,s,e,C,L), where L=8m−2e−2C−s counts the available capacity not assigned to clean and single-contact visitors:
```
2,14,4,10,7,16,0;
2,15,3,12,7,15,0;
2,15,4,10,6,13,8;
2,15,4,10,7,15,2;
2,15,4,11,6,12,9;
2,15,4,11,7,14,3;
2,15,4,11,7,15,1;
3,13,9,4,5,17,0;
3,14,8,6,5,16,0;
3,14,9,4,4,14,8;
3,14,9,4,5,16,2;
3,14,9,5,4,13,9;
3,14,9,5,5,15,3;
3,14,9,5,5,16,1
```
The following is the full integer replay; it enumerates counts, not graphs.
```js
const out=[];
for(let j=1;j<=9;j++){
 const m=9-j;
 if(m===1)continue; // a singleton cannot be the nonisolated part
 for(let b=0;b<=17-j;b++)for(let z=0;z<=Math.min(b,j*j);z++)
 for(let s=0;s<=Math.min(b-z,(j+1)*m);s++)
 for(let e=Math.ceil(m/2);e<=m*(m-1)/2;e++){
  if(2*e>8*m-60+2*z+s)continue;
  const lo=Math.max(0,90-b-2*z-s-8*m+2*e);
  let hi=Math.min(30-b,(j+1)*e-Math.ceil(s/2));
  if(z>0)hi=Math.min(hi,j*e+8);
  for(let C=lo;C<=hi;C++)out.push([j,b,z,s,e,C,8*m-2*e-2*C-s]);
 }
}
if(JSON.stringify(out)!=="[[2,14,4,10,7,16,0],[2,15,3,12,7,15,0],[2,15,4,10,6,13,8],[2,15,4,10,7,15,2],[2,15,4,11,6,12,9],[2,15,4,11,7,14,3],[2,15,4,11,7,15,1],[3,13,9,4,5,17,0],[3,14,8,6,5,16,0],[3,14,9,4,4,14,8],[3,14,9,4,5,16,2],[3,14,9,5,4,13,9],[3,14,9,5,5,15,3],[3,14,9,5,5,16,1]]")throw Error("profiles");
```
Finish with the capacity at individual sites. For a site of link degree ℓ, its leftover capacity after paying clean and single-contact visitors is
```
8−ℓ−s_a−Σ_(ac)c_ac ≥ 8−(j+2)ℓ+(ℓ−1)s_a,
```
where the actual left side is nonnegative. The actual left sides sum to L. In particular a leaf costs at least 6−j.

- For j=3,e=4,m=6 there are at least four leaves, costing ≥12; the listed L is at most nine. For j=3,e=5,m=6 there are at least two leaves, costing ≥6; L is at most three.
- For j=2,e=7,m=7 the listed L is at most three, so there can be no leaf; every site then has degree two. Degree-two sites cost at least s_a at j=2, so L≥s≥10.
- For j=2,e=6,m=7 there are at least two leaves, each costing four. Since L≤9 there can be only two leaves. The other five sites therefore all have degree two by the degree sum. At most six of the single-contact visitors can be assigned to the two leaves (at most j+1 per site), so degree-two sites need at least s−6≥4 additional capacity. This again exceeds L.

This rules out every marked-center profile through seventeen arbitrary free edges. The at-least-two-leaves estimates use only minimum degree one and the degree sum, not a census of link graphs.
## Unmarked centers: the 25-edge bound

If no degree-nine center is incident to a free edge, use any such center. Then j=z=0, e≥5. Let D be the sum of ambient degree deficits in S=T. Every exceptional site sees a deficient inside endpoint; each such endpoint can serve at most six exterior sites because it also sees v and a link neighbor. Therefore D≥ceil(b/6). Rule 1 gives s_a≤1, so D≥s as well. The previous contact comparison, now with exterior capacity 72−2e−D, yields
```
C−e+ceil(s/2) ≥ 90−b−72+e+D−floor(s/2)
             ≥ 23−b+ceil(ceil(b/6)/2).
```
This is positive for every 0≤b≤25: for b≤22 the first two terms suffice, for b=23,24 the final term is at least two, and for b=25 it is three. This contradicts Rule 1, finishing both assertions.

The [two-ledger twin proof](https://github.com/eliottcassidy2000/math/commit/a635086705c81f1ac6abf22f10de08707108cb3c) separates the charge before and after a center switch. The [local matching-exposure chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/erdos-151/local-matching-exposure-parity.md) distinguishes repeated marks from distinct sites. The [marked trimer boundary example](https://github.com/eliottcassidy2000/math/commit/2402fabd5c222df036a48c1f3eea0f89a5d6cce7) suggests finishing saturated aggregate profiles at the individual site, where a missing local degree invalidates an apparently feasible total.
