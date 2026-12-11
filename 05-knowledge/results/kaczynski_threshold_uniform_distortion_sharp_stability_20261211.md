# Sharp stability of the uniform-sign flop distortion and its block partition

2026-12-11. Euler's sharp ratio for b columns with all U-first at one endpoint and all V-first at the other is 2−1/b. Here is an exact structural refinement and a sharp quantitative stability bound. Let D count their inversions between different columns, so the ordinary distance is b+D. Let J be the legal distance. A reversed-block extremizer means one of Euler's pairs U_R V_rev(R) → V_rev(R) U_R.

* **The lower linear branch J≤b+2D is saturated exactly by concatenations of reversed-block extremizers**, allowing any positive block sizes. There is no other way to saturate this branch, even with interleaving.
* **The flat branch J≤b+4 binom(b,2) is saturated exactly when every pair has type (2,4) or (4,4)** in the table below.
* Put Z=(2−1/b)(b+D)−J. There is a single reversed-block extremizer pair whose total ordinary edit distance from the two endpoints is at most **2b Z**. This constant is sharp.
* Correspondingly there is no dimension-free stability bound from the unscaled ratio deficit. For k equal blocks, the ratio is exactly 2−k/b, while the total edit distance to *every* single-block extremizer is 2b²(1−1/k).

Scope is the uniform-sign endpoint case in the threshold arrangement, not a statement about general projective Segre resolutions.

## Pair types and saturation

Take the four candidate whole-column rankings read respectively from the U-order and V-order of each endpoint. As in Euler's sweep, let C be the mean of their packed costs excluding the b compulsory flips. Each column pair contributes d inter-column endpoint inversions and a mean cost c. The possible (d,c) are

    (0,0), (1,1), (2,2), (2,3), (2,4), (3,3.5), (3,4), (4,4).

Thus J≤b+C≤b+2D. Equality requires every pair to have type (0,0) or (2,4). Type (0,0) consists of disjoint intervals in the same order at the two endpoints. Type (2,4) consists of nested intervals, with their containment reversed between the two endpoints and both within-row orders preserved. In particular at each endpoint the intervals are laminar, meaning pairwise disjoint or nested.

If an interval contained two disjoint children at the first endpoint, both children would contain the parent at the second endpoint. They would then overlap, contradicting the disjoint type. Thus every component of the laminar containment forest is a single chain. Different chains are contiguous independent blocks in the same order at both endpoints, and each chain is exactly a reversed-block extremizer. Conversely for such a concatenation every legal route projects to its block routes, which contribute at least their own sharp costs. Their concatenation realizes equality. If the block sizes are s_j, then b+D=sum_j s_j² and J=b+2D.

## The flat ceiling

Equality in the flat bound first requires c=4 on every pair. For types (2,4) and (4,4), both possible packed orders cost exactly four. In the only other c=4 type, namely (3,4), one packed order costs three and the other five (included in the replay below). Thus, if there is any such pair, the packed cost is not constant as a function of the total column order: place that pair adjacent and swap it, changing its own cost by two and no other cost. The uniform average over all total orders is 4 binom(b,2), so some order has strictly smaller cost. Conversely when there is no (3,4) pair, every packed order has the same flat cost and the exact packed-ranking formula gives saturation. This criterion is expressed only in two-column interval types, even though the minimization within the flat region may itself require all the columns.

## Quantitative estimate

For every pair define its deficit

    delta = (2−1/b)d + 2/b − c.

Since there are binom(b,2) pairs, their total is (2−1/b)(b+D)−(b+C)≤Z. The pair table shows delta=0 for type (2,4), delta=2/b for type (0,0), and delta≥1 for every other type. Hence the number B of pairs not of type (2,4) satisfies B≤bZ/2.

Choose R to be the initial U-order. For every pair of type (2,4), all four inter-column comparisons at both endpoints agree with the reversed-block pair for that R. Across any other pair the combined cost of repairing both endpoints is at most four, as the same pair table checks. Thus the total edit cost is at most 4B≤2bZ. There are no changes to a column's own two marks.

For a concatenation of k equal blocks, the only bad pairs lie in different blocks and are type (0,0). Any single-block extremizer costs exactly four comparisons in total for each such pair regardless of its column rank; the prescribed initial U-order pays nothing inside any block. This gives equality in the estimate and proves the last assertion.

## Literal pair replay

```js
const W=[];
function perms(x,r){if(!r){W.push(x);return;}
for(let i=0;i<r.length;i++)perms(x+r[i],r.slice(0,i)+r.slice(i+1));}
perms("","aAbB");
const ord=(w,x,y)=>+(w.indexOf(x)<w.indexOf(y));
const K=(s,t)=>[...s].reduce((a,x,i)=>a+[...s.slice(i+1)].filter(y=>ord(t,y,x)).length,0);
const actual=new Set();
for(const p of W.filter(s=>ord(s,"a","A")&&ord(s,"b","B")))
for(const q of W.filter(s=>!ord(s,"a","A")&&!ord(s,"b","B"))){
 const d=K(p,q)-2;
 const r=ord(p,"a","b")+ord(p,"A","B")+ord(q,"a","b")+ord(q,"A","B");
 const c=(r*(K(p,"aAbB")+K("AaBb",q))+(4-r)*(K(p,"bBaA")+K("BbAa",q)))/4;
 actual.add([d,c].join(","));
 if(c===4){const cuts=[K(p,"aAbB")+K("AaBb",q),K(p,"bBaA")+K("BbAa",q)].sort().join(",");
  if(cuts!==(d===3?"3,5":"4,4"))throw Error("flat type");
 }
 const x=ord(p,"a","b")?["abBA","BAab"]:["baAB","ABba"];
 const cost=K(p,x[0])+K(q,x[1]);
 if(cost>4||((d===2&&c===4)!==(cost===0)))throw Error("repair");
 if(d===0&&(cost!==4||K(p,"abBA")+K(q,"BAab")!==4||K(p,"baAB")+K(q,"ABba")!==4))
  throw Error("sharp cross-block cost");
}
if([...actual].sort().join("|")!=="0,0|1,1|2,2|2,3|2,4|3,3.5|3,4|4,4")
 throw Error("pair table");
```
