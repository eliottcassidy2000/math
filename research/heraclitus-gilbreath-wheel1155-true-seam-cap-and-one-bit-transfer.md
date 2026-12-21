# True cuts of a fixed wheel word: intrinsic span and one persistent seam bit

This extends [Riemann's escaping-quarter calculation](https://github.com/eliottcassidy2000/math/blob/6f3928e837e365ce6eabb49f6da5f0e44cd3c907/research/riemann-gilbreath-optimal-skeleton-vs-observation-fiber.md), for the **same four recorded observation words**, marked endpoints and wheel-1155 frame. It does not optimize over all observation words.

At each time, run the forward and backward counts conditioned on the fixed word. Keep exactly the states with both counts positive. A full-state seam is shared by every path iff this active set is a singleton. Cutting at every such time gives a unique finest factorization into intervals with no further shared full-state seam. The maximum interval span is the **least possible local cap** of any product factorization through single universal states. Any other such factorization uses a subset of the cuts, so cannot reduce that maximum. The argument uses that physical span is fixed by wheel residue here. The words have fewer than 200 appends, all at most five, so no modularly aliased path can give a different physical span.

| Cutoff used to choose the word | Full-fiber factors, ignoring factors 1 | Intrinsic full-fiber cap |
|---:|---:|---:|
| 18 | 2^16·3^3·4^3 | 21 |
| 21 | 2^16·3^2·4^4 | 21 |
| 28 | 2^15·3^3·4^4 | 28 |
| 30 | 2^15·3^3·4^4 | 28 |

For the first word, its sole 21-span primitive under the true cuts is 340–361. Thus the extra paths cannot be restored by any other set of single-state cuts at cap 18. For the word selected at cutoff 30, the least cap of its full transfer is still 28, not 30.

## Keeping cap 18 with a one-bit interface instead

On the offending local transfer, the active states at times 90,94,95,96 occur at exactly the physical offsets 340,355,357,361. In order, each intermediate column admits two states:
```
355: (82,4,1,1,1), (82,4,1,3,3)
357: (86,2,2,1,0), (86,2,2,1,2)
```
The local rectangular transfer on these exact active supports is
```
[3 1]  ·  [[1,0],[0,1]]  ·  [1;1] = 4.
```
Thus there are three physical subintervals of spans **15, 2, 4**, and one bit sent through the two cuts recovers the missing quarter. The last coordinate alone distinguishes the states at both cuts (threshold ≥2). No need to read the full state or to carry two independent bits. Physical position alone gives no such distinction. If one incorrectly allows all pairings of the *two marked state labels* across the middle interface, the all-ones substitution for I gives eight rather than four. One state cannot implement the named two-pair relation exactly: the two columns have distinct continuation support and the identity has rank two over every field. This is an interface lower bound for correct path membership, not a claim that one cannot tabulate the final scalar count.

The four-word product replay below uses `autom` from Euler and `words,start,end,S,T` as in [Riemann's replay](https://github.com/eliottcassidy2000/math/blob/6f3928e837e365ce6eabb49f6da5f0e44cd3c907/research/riemann-gilbreath-optimal-skeleton-vs-observation-fiber.md). Its `maxes` reports true primitive intervals of span at least 18. The local three matrices can also be reproduced by the same segment transition calculation with both active states, rather than only a singleton at each end.

```js
function get([cut,w]){
 let F=[new Map([[start,1n]])];for(let e of w){let L=new Map;for(const [i,v] of F.at(-1))for(const j of T[i][Number(e)])L.set(j,(L.get(j)??0n)+v);F.push(L)}
 let B=[new Map([[end,1n]])];for(let t=w.length-1;t>=0;t--){let L=new Map;for(const i of F[t].keys())for(const j of T[i][Number(w[t])]){let z=B[0].get(j)??0n;if(z)L.set(i,(L.get(i)??0n)+z)}B.unshift(L)}
 const span=r=>(((r-527+1155)%1155)*578)%1155;
 let rows=B.map((L,t)=>[...L].map(([i,z])=>({i,span:span(S[i][0]),state:S[i],paths:String(z*F[t].get(i))}))),uni=rows.map((R,t)=>[t,R]).filter(x=>x[1].length===1).map(([t,[s]])=>[t,s.span,s.i]);
 let pieces=[];for(let i=1;i<uni.length;i++){let [t,a,x]=uni[i-1],[u,b,y]=uni[i];let L=new Map([[x,1n]]);for(let j=t;j<u;j++){let M=new Map;for(const [i,v] of L)for(const k of T[i][Number(w[j])])if(B[j+1].has(k))M.set(k,(M.get(k)??0n)+v);L=M;}
 pieces.push([a,b,b-a,u-t,String(L.get(y))]);}
 return {cut,n:String(F.at(-1).get(end)),hist:pieces.filter(p=>p[4]!=="1").reduce((o,p)=>(o[p[4]]=(o[p[4]]??0)+1,o),{}),max:Math.max(...pieces.map(x=>x[2])),maxes:pieces.filter(p=>p[2]>=18),flag:cut===18?rows.map((y,t)=>[t,y]).filter(x=>x[1].some(v=>[355,357].includes(v.span))):[]}
}

const A=words.map(get);
if(A.map(x=>x.max).join()!=="21,21,28,28")throw Error("intrinsic cap");
const H=A.map(x=>JSON.stringify(x.hist));
if(H.join()!==['{"2":16,"3":3,"4":3}','{"2":16,"3":2,"4":4}','{"2":15,"3":3,"4":4}','{"2":15,"3":3,"4":4}'].join())throw Error("products");
```

This is the clean distinction between a single-state marked factor, an exact two-state transfer, and failure of a scalar seam. It recovers the full fiber only of the specified word and does not certify consecutive-prime realization.

## Exact physical-cut budget for all four words

The same active layers give the complete cap-versus-memory tradeoff when a cut must have a single physical position but may carry at most m distinct actual states. Retain *every* layer whose active states lie at one physical offset and number at most m. Inserting such a cut can never increase the largest span, and every allowed cut is on that list, so the largest gap between consecutive retained offsets is the exact optimal cap. This proves both directions without making any minimality claim for compressed state encodings other than the explicit local rank argument above.

| Selected cutoff | m=1 | m=2 | m=3 | m≥4 |
|---:|---:|---:|---:|---:|
| 18 | 21 | 18 | 18 | 14 |
| 21 | 21 | 18 | 18 | 14 |
| 28 | 28 | 18 | 18 | 14 |
| 30 | 28 | 18 | 18 | 14 |

No physical-common layer has more than four active states in these examples, which proves the plateau for all m≥4. To replay, for each m select `C=rows.filter(R=>R.length<=m && R.every(v=>v.span===R[0].span))` inside `get` and take `Math.max(...C.slice(1).map((R,i)=>R[0].span-C[i][0].span))`. No transfer path is discarded when carrying the full list of active states across a chosen cut.
