# Four noisy site reports still coalesce by row 101

[One wrong site report is fatal to exact rank pinning](https://github.com/eliottcassidy2000/math/blob/d34bb9481d78334fc442f6e58bff36842b78b23f/research/gilbreath-unindexed-witness-min-plus-subset-compiler.md#fault-tolerance-the-single-swap-graph-forces-the-first-layer). It is not fatal to compressing the actual folded language. Use the [same four unindexed sites](gauss-gilbreath-peak-four-composite-checks-width61.md), with answers interpreted as whether the candidate value is present in the ordered prime tape. All four actual answers are absent, but allow one wrong report. A completion must agree with all but at most one of the received answers, rather than merely dropping a flagged erasure.

In the finite P=2909 peak window [967754,968226], results are:

| Received transcript | Peak width | Peak row | Agreement row |
|---|---:|---:|---:|
| All absent | 176 | 23 | 80 |
| Only 14957561 reported present | 428 | 23 | 101 |
| Only 14957581 reported present | 426 | 23 | 101 |
| Only 14957741 reported present | 313 | 24 | 90 |
| Only 14957801 reported present | 316 | 24 | 101 |

Thus with one unannounced error and **no indexed digit added**, the complete compatible language peaks at at most **428**, instead of 2359, and agrees with the genuine trace by row 101. This is a local guarantee with the original indexed mod-4 tape. It does not assert exact reconstruction, a new full-panel cutoff, or any optimality over banks.

A cross-check follows from [the two-erasure certificate](gauss-gilbreath-peak-composite-erasure-width.md): each received transcript is within one flip of the true absent quartet, so every completion is within at most two flips of the quartet. It belongs to at least one of the six retained-pair languages, and all six agree with the genuine folded trace by 101. This alone certifies agreement but its union-width upper bound is 1269. The exact noisy automaton below gives the sharper measured bound 428.

## Replay

Use the wheel setup, halfGaps, count, reduce, singleton and foldNFA in the linked composite note and its trim routine. The noise-state register records the number of mismatches spent. At each edge the word newly resolves every named site equal to its endpoint (present) or strictly between its endpoints (absent). Each site resolves exactly once since the tape is strictly increasing and the four site values lie strictly between the fixed anchors. All allowed terminal mismatch states are accepting.

```js
function makeNoise(z,l,h,C,ones,e){
 const G=[[[]]],{E,L,pr}=z,V=z.C;let curr=[[E[l],0]];
 for(let i=l+1;i<=h;i++){
  let rows=[],nodes=[],ids=new Map();
  for(let j=0;j<curr.length;j++){
   let [x,f]=curr[j];
   for(let y=Math.max(x+1,E[i]);y<=L[i];y++)if(!((V[y]^pr[i])&2)){
    let g=f;for(let j=0;j<C.length;j++) {
     let want=(ones>>j)&1;
     if((V[y]===C[j]&&!want)||(V[x]<C[j]&&C[j]<V[y]&&want))g++;
    }
    if(g>e)continue;
    let key=y+","+g, k=ids.get(key);
    if(k===undefined){k=nodes.length;ids.set(key,k);nodes.push([y,g]);rows.push([]);}
    G.at(-1)[j].push([(V[y]-V[x])/2,k]);
   }
  }
  curr=nodes;G.push(rows);
 }
 return G;
}
const z=setup(2909,halfGaps()),l=967754,h=968226,C=[14957561,14957581,14957741,14957801],out=[];
for(let ans of [0,1,2,4,8]){
 let G=reduce(trim(makeNoise(z,l,h,C,ans,1)),2),peak=0,at=0;
 for(let t=0;;t++){
  let w=count(G).width;if(w>peak){peak=w;at=t;}
  if(singleton(G)){out.push([ans,peak,at,t]);break;}
  G=reduce(foldNFA(G,60000),2);
 }
}
if(JSON.stringify(out)!=="[[0,176,23,80],[1,428,23,101],[2,426,23,101],[4,313,24,90],[8,316,24,101]]")
 throw Error("one-lie replay");
console.log(out);
```
