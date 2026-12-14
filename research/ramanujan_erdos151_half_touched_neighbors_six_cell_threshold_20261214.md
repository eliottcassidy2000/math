# Almost half of the neighbors may be touched at an untouched center

**Restricted theorem.** Let G have maximum degree d, order at least floor(d²/2), and an untouched degree-d center v (none of its incident edges is free, where free means in no triangle). Let at most k of its neighbors be degree-d vertices incident to some free edge. For every fixed ε>0, once d is sufficiently large it suffices that
```
k <= d/2 − sqrt(d)/4 − 45/16 − ε
```
to guarantee a safe (d+1)-set, i.e. one containing no ambient maximal clique of size at least two. The finite integer test below is stronger than using that asymptotic inequality. At d=100 it certifies k=44 rather than 37 from the earlier quadratic Mantel test; at d=1000 it certifies 489 rather than 410. This increases the asymptotic fraction from sqrt(2)−1 to 1/2 in the same untouched-center model. The result neither handles every touched center nor solves unrestricted Erdős #151.

## Use the full support obstruction after the contact count

Take the [many-mark contact ledger](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md) up to, but not including, its final application of Mantel. If no safe (d+1)-set exists, d>=2k+10 implies x<=k+2 nonsimple parents. The support graph on w=d−x simple parents has at least
```
L(d,k,x)= floor(d²/2) − (x+2)d + 5x − 3 − 2k − min(C(x,2), floor((x+(d mod 2))/2))
```
distinct support edges. Each simple parent has a marked outsider with exactly that one free contact into the center link. Each support comes from a distinct double-free outsider whose two parent contacts are its only contacts into that link. The exchanges here depend only on these clean incidences, not on a degree-eight cap for all those parents.

That simple support graph cannot contain a triangle: the three mate–mate edges would be forced free, giving a triangle of free edges. It also cannot contain K₂,₃ by the [six-cell wedge obstruction](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce). Even though that was used to prove an uncapped result for degree nine, the local argument is independent of d: remove two parents to add a representative and two mates, or remove three parents to add two representatives and two mates. The count of seven mutually exclusive roles in six cells is unchanged when there are more retained link sites.

The decisive joint bound is now elementary. If the simple support graph has m edges and degrees h_i, adjacent pairs have zero common neighbors and nonadjacent pairs have at most two. Thus
```
Σ_i binom(h_i,2) <= w(w−1)−2m .
```
For a fixed integer m, the left side is minimized by degree counts differing by at most one: with q=floor(2m/w) and j=2m−wq the minimum is w·binom(q,2)+jq. This increases with m while the right side decreases. Therefore for the **exact finite sufficient test**, check d>=2k+10 and for every x in [0,k+2] set w=d−x, m=L(d,k,x), and verify
```
m>=0 and w·binom(floor(2m/w),2)+(2m mod w)·floor(2m/w) > w(w−1)−2m .
```
The checked inequality contradicts every residual chart, without needing to reconstruct it. In particular it counts common-neighbor capacity against *nonedges only*, not against all pairs.

## Asymptotic threshold and the square-root term

By Cauchy–Schwarz the same upper bound implies
```
m <= Z(w) = w(sqrt(8w−7)−1)/4 .
```
For 0<=x<=k+2 and d>=2k+10, L(d,k,x) decreases by at least d−5 per unit x. On the same range w>=8 and Z'(w)<(1/√2+1/√7)√d<d−5. Hence L(d,k,x)−Z(d−x) is decreasing in x and it suffices to check x=k+2. Also the resulting lower bound minus Z(d−k−2) decreases with k; the drop in L is at least d−3, which exceeds the fall in Z. This justifies checking only the largest allowed k, rather than assuming a particular shape of the nonsimple set.

Use L(d,k,k+2)>=d²/2−(k+4)d+(5/2)k+5. Write k=d/2−a√d−b. Then at bounded a,b,
```
L lower bound = a d^(3/2) + (b−11/4)d + O(sqrt(d)),
Z(d−k−2)     = (1/4)d^(3/2) + (3a/4−1/8)d + O(sqrt(d)).
```
Setting a=1/4 gives a positive d coefficient in their difference when b>45/16. This proves the displayed threshold (rounding k down only helps). It is a sufficient bound, not a limit for the underlying graph problem.

## Numerical replay of the finite test

```js
function sufficient(d,k){
 if(k<1||d<2*k+10)return false;
 for(let x=0;x<=k+2;x++){
  const C=Math.min(x*(x-1)/2,Math.floor((x+d%2)/2));
  const m=Math.floor(d*d/2)-(x+2)*d+5*x-3-2*k-C,w=d-x;
  if(m<0)return false;
  const q=Math.floor(2*m/w),j=2*m-w*q;
  if(w*q*(q-1)/2+j*q<=w*(w-1)-2*m)return false;
 }
 return true;
}
for(const [d,k] of [[20,5],[40,15],[60,25],[80,34],[100,44],[200,93],[500,241],[1000,489]])
 if(!sufficient(d,k)||sufficient(d,k+1))throw Error([d,k]);
```

Structural crosswalk: the earlier [joint wedge degree test](https://github.com/eliottcassidy2000/math/blob/f5d33d9373f70a81ee2e084a7dbab76783eaaa3c/research/ramanujan_erdos151_wedge_blocker_degree_flow_boundary_20261214.md) governs what to do once a support chart is fixed. Here the same six-cell obstruction acts earlier, as a cap on how much local codegree the chart can have before any degree-flow assignment is attempted. It is a quantitative change to the ledger, not a sharper bound on a single swap.

### An explicit uniform statement

A convenient (slightly weaker than the exact replay) closed bound is **d>=20 and k<=d/2−sqrt(d)/4−5**. To see this, set q=d/2−k, and bound Z(w) by B(w)=w/4+w^(3/2)/sqrt(2). At w=d/2+q−2≤d, convexity and the largest derivative at d show B(w)<=B(d/2)+qB'(d). Meanwhile L>=q(d−5/2)−11d/4+5. Their difference is therefore at least
```
q[d−11/4−3 sqrt(d)/(2 sqrt(2))] − 23d/8 − d^(3/2)/4 + 5.
```
The coefficient of q is positive at d>=20. Substitute q=sqrt(d)/4+5 to get
```
[17/8−3/(8sqrt(2))]d − [11/16+15/(2sqrt(2))]sqrt(d) −35/4 > 0.
```
The last quadratic in sqrt(d) is positive at d=20 and increasing thereafter. This supplies a direct uniform comparison to [Satake's independent bound](https://github.com/eliottcassidy2000/math/blob/4c4ac752ee8c86b3efffa56dc128d065b5495e3b/research/erdos151_nearly_half_touched_link_parents_20261214.md), which uses the codegree count without the adjacency-zero rebate.
