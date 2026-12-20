# Paired repairs remove the per-root rounding in mixed triangle banks

This improves the crossed-anchor repair of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md), rather than changing the anchor bank. For k roots, m leaves (k≤m), and distance 2≤d≤k, there is a bank of distinct mixed triangle reads with exactly
```
d [C(m,2)+C(k,2)] + ceil((k−d)d(m−1)/2)
```
reads. This saves floor((k−d)/2) on the earlier bound when d is odd and m is even, and coincides with it otherwise. For example k=m=8,d=3 takes 221 rather than 223 reads. The same-shore lower bound is attained in the [wide Euler–Gauss regime](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md); this calculation is useful for the more balanced intermediate cases, and is not a claim of a global optimum there.

## Pairing the two rounding defects

Only odd d and even m require a new construction. On m+1 vertices take the odd-order, odd-degree Harary graph from Kaczynski's construction. It is d-edge-connected and has one degree-(d+1) vertex, all other degrees equal to d. Name its extra-degree vertex *. Delete one edge *–u. The remaining d neighbors of * are the anchor leaves H; in particular u is not in H. Use identical leaf labels for every copy. The original reads already give every edge *–h at each nonanchor root b, as the triangle a,b,h with a the gauged anchor root.

Pair the nonanchor roots. For a pair b,c, make two copies of the graph after deletion, sharing only *, and connect their two copies of u. This one added cut read is the triangle b,c,u. In the star gauge its value is the XOR of the two U-to-root bits **plus** the root-edge bit for b,c, which is not yet known. To cancel it, use any one anchor-leaf triangle b,c,h and the two *–h edges. To avoid reusing raw reads across paths, use the argument below rather than treating this as an independent additional coordinate.

## Distance proof in the raw query bank

Compare two possible full sign tables and suppose fewer than d raw queries differ. Kaczynski's first anchor recovery argument forces every anchored leaf-edge and anchored cross bit equal. Work in the same gauge, so the only changed bits pertinent to a repaired pair are a binary cut labeling v on each copy and the difference e of the root edge b,c. Within each copy every cut crossing is one differing raw query, including the d ground edges *–h.

If both copies have nonzero labelings, their internal cut weight is at least 2(d−1)≥d. If one copy is active and its cut already has weight d, we are done. Otherwise the active cut has weight exactly d−1 and contains u, since the sole missing edge went from * (outside the cut) to u. If e=0, the added raw triangle b,c,u changes, supplying the last difference. If e=1 and every existing triangle b,c,h stayed unchanged, then in the active copy every h in H would have label 1. The ground edges alone would give d differences, a contradiction. Hence at least one b,c,h changes and supplies the last difference in this case as well. Therefore all nonanchor cross bits are forced equal in any disagreement of weight less than d. The d anchor-leaf triangles then force each root edge equal. Conversely flipping a root edge other than one of the paired b,c edges has weight exactly d; an edge between two anchors suffices.

This argument proves distance in raw reads, without assuming the shared derived contrast is noiseless. For a final leftover nonanchor root use the old one-root repair with the same anchor labels. Every paired block uses d(m−1) new reads in total, and a leftover root uses ceil(d(m−1)/2), yielding the formula. No geometric labels in the quaternionic volume construction are changed.

## Small cut replay

The following verifies the ideal paired cut graph and counts. The raw-query case split above separately handles the unknown root-edge sign.
```js

function pair(m,d){
 const n=m+1,l=(d-1)/2,t=m/2,E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
  if(Math.min(j-i,n-j+i)<=l||(j-i===t&&i<=t))E.push([i,j]);
 const move=x=>x===t?0:x===0?t:x;
 for(let i=0;i<E.length;i++)E[i]=E[i].map(move).sort((a,b)=>a-b);
 if(E.filter(([a])=>a===0).length!==d+1)throw Error("star");
 const i=E.findIndex(([a])=>a===0),u=E.splice(i,1)[0][1];
 const mask=a=>a?1<<(a-1):0;
 const M=E.concat(E.map(([a,b])=>[a?a+m:0,b+m]),[[u,u+m]]).map(([a,b])=>mask(a)^mask(b));
 let least=Infinity;
 for(let s=1;s<1<<(2*m);s++){let w=0;for(const e of M){const r=e&s;if(r&&(r&(r-1))===0)w++;}least=Math.min(least,w);}
 if(least!==d||M.length-2*d!==d*(m-1))throw Error([m,d,least]);
}
for(let m=4;m<=8;m+=2)for(let d=3;d<=m;d+=2)pair(m,d);

```
