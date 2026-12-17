# Exactly when two bad rectangles make one good guard trade

Extends [the three-edge reflection test](https://github.com/eliottcassidy2000/math/blob/a8d814c8c3963a76fc5a32040e2247cc851b86ac/research/ramanujan-gilbreath-fixed-vertex-rainbow-three-edge-trades.md). Fix the vertex sites and the distinct prime edge palette. A four-edge change is an alternating octagon or two alternating rectangles, by decomposing the balanced red/blue edge difference. Shared vertices between the circuits are allowed. Always require new edges to be absent before the trade.

**Two-rectangle classification.** For ordered low endpoints x₁<x₂ and high endpoints y₁<y₂, write a=x₂−x₁, b=y₂−y₁ and c=(y₁+y₂−x₁−x₂)/2. The two possible pairs of lengths are the tight pair c±|a−b|/2 and the wide pair c±(a+b)/2. No old length on one rectangle can be a new length on that same rectangle. For the four lengths to be preserved, each rectangle must therefore supply the *entire* other pair. This is equivalent to the two centers c being equal, the unordered pairs {a,b} being equal, and one rectangle widening while the other tightens. The center and both gaps are necessary: cancellation of the quadratic defects alone is weaker. These clauses also suffice, with the separate requirements on new edges, distinct labels and, if needed, connectivity.

Example on the pinned 38-cycle at span 1013: low/high gap pairs (72,270) and (270,72) share center 740. The rectangles exchange the prime pairs {641,839} and {569,911} exactly. The switched graph is not connected. On the pinned 28-cycle there is also one such double trade, which is disconnected. These are the only double trades in the 11 pinned boards below.

There are connected octagon trades at lengths 22,28,30,32,36,38, one each in this sample. The pinned 42-cycle admits neither type. Together with the source's one-, two- and three-edge tests this establishes rigidity through four replaced edges for this fixed 42-cycle, even though the sites themselves can move if allowed. The wheel and singular series are unchanged by any edge-only trade; this is not a claim on consecutive primes or the Gilbreath wall.

## Replay

The selected four removed edges give four low slots and four high slots. Enumerate the 24 bijections. Repeated vertices are permitted in the slots, but all four new edges must be distinct and absent from the original graph. Deduplicate by actual old/new edge sets. An octagon has a four-cycle in the slot permutation, and a double rectangle is a pair of transpositions. For the boards below the two types give disjoint records.

```js
const W = [[30,683,[0,683,42,551,132,485,126,593,162,653,252,635,78,467,6,623,102,665,12,671,72,575,96,545,198,641,48,617,30,677]],[32,827,[0,827,18,737,306,725,138,701,210,677,228,671,30,587,126,743,90,767,246,755,186,785,12,695,48,551,72,665,6,803,60,761]],[34,857,[0,857,204,821,174,761,330,779,210,671,150,659,156,749,282,839,42,785,12,731,240,719,120,797,114,755,54,815,252,695,36,845,6,827]],[38,1013,[0,1013,126,887,228,911,258,851,78,905,96,737,90,953,336,845,168,1007,60,1001,30,827,6,863,306,875,312,833,246,947,36,965,12,995,18,761,162,881]],[42,1103,[0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091]],[20,449,[0,449,186,443,54,413,30,299,60,371,144,425,6,359,126,419,18,335,84,431]],[22,491,[0,491,42,323,60,413,102,485,6,407,138,455,36,425,168,461,30,473,12,371,120,467]],[24,599,[0,599,42,425,114,515,54,545,24,455,96,539,30,497,180,569,6,485,132,581,12,431,84,587]],[26,617,[0,617,156,545,36,437,120,611,48,497,138,581,12,443,96,563,42,461,108,587,30,533,222,605,6,593]],[28,677,[0,677,246,593,132,485,42,641,78,461,12,665,72,473,6,653,162,551,30,671,168,527,18,635,48,617,138,557]],[36,953,[0,953,360,863,372,881,18,737,216,785,42,701,48,935,6,827,150,947,36,683,66,893,192,875,276,833,72,911,30,671,108,917,60,647,168,941]]];
function perms(a) {
 return a.length ? a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(z=>[x,...z])) : [[]];
}
const orders=perms([0,1,2,3]).filter(p=>p.every((u,i)=>u!==i));
const expected={20:[0,0,0],22:[1,1,0],24:[0,0,0],26:[0,0,0],28:[4,1,1],30:[1,1,0],32:[1,1,0],34:[1,0,0],36:[1,1,0],38:[2,1,1],42:[0,0,0]};
for(const [n,H,w] of W) {
 const E=w.map((x,i)=>[Math.min(x,w[(i+1)%n]),Math.max(x,w[(i+1)%n])]), key=([a,b])=>a+":"+b;
 const ds=aa=>aa.map(([a,b])=>b-a).sort((a,b)=>a-b).join(), existing=new Set(E.map(key));
 let count=0, connected=0, doubles=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++){
  const I=[i,j,k,l], old=I.map(x=>E[x]), labels=ds(old), seenMoves=new Set();
  for(const p of orders){
   const ne=p.map((u,t)=>[old[t][0],old[u][1]]);
   const keys=ne.map(key).sort(), signature=keys.join(",");
   if(keys.some(x=>existing.has(x))||new Set(keys).size!==4||labels!==ds(ne)||seenMoves.has(signature))continue;
   seenMoves.add(signature); count++;
   if(p[p[0]]===0){
    doubles++;
    const rectangleSignature=(u,v)=>[old[u][1]+old[v][1]-old[u][0]-old[v][0],
       ...[Math.abs(old[u][0]-old[v][0]),Math.abs(old[u][1]-old[v][1])].sort((a,b)=>a-b)].join();
    const [r,s]=[1,2,3].filter(j=>j!==p[0]);
    if(rectangleSignature(0,p[0])!==rectangleSignature(r,s))throw Error("rectangle");
   }
   const edges=E.filter((_,i)=>!I.includes(i)).concat(ne), reached=new Set([w[0]]), queue=[w[0]];
   for(const v of queue)for(const [a,b] of edges){
    const z=v===a?b:v===b?a:null;
    if(z!==null&&!reached.has(z)){reached.add(z);queue.push(z);}
   }
   if(reached.size===n)connected++;
  }
 }
 if([count,connected,doubles].join()!==expected[n].join())throw Error("census "+n);
 console.log(n,H,count,connected,doubles);
}
```

## Concurrent extension

[Euler's span-1259 replay](https://github.com/eliottcassidy2000/math/blob/009948b47953556df1b749363df77cad305c2bf7/research/gilbreath-span1259-frozen-46-trades-through-five.md) supplies a connected double trade at length 46: the center is 872 and the spacings are {60,90}. Thus the 11-board absence of a connected double trade is not a theorem about all guard cycles. See also [Shannon's longer 42-board replay](https://github.com/eliottcassidy2000/math/blob/b7d788c5895f6eb51332cc6cf99f9fe20de6c678/research/gilbreath-fixed-site-four-and-five-edge-trades-42.md).
