# Width-28 Rule 30 gap fraction is at most 7/39

Using the full width-25 subset graph and transported branch information, an alternating-center width-28 strip satisfies
    
    39K − 7m ≤ 224,
    
where K counts complete gaps with exactly three zeros and m counts all complete gaps. Thus the asymptotic fraction is at most **7/39**, below the sharp 3/16 at width 27. This is a necessary conditional bound, not a singleton aperiodicity claim and not sharpness at width 28.

## Exact 28-site branch test

Use the [joint branch bank](https://github.com/eliottcassidy2000/math/blob/f27b9b9f2fe79f4b51adb00df0481860857bc079/research/rule30-width28-breaks-three-over-sixteen-gap-plateau.md) from the width-25 tight graph. The shared branch is vertex 5885. Its post-mark bank is contained in the specified stable 1050-state projection. Instead of widening by one at a time, lift that bank directly by all eight three-bit outer assignments, a safe 8400-element superset. Use the exact exterior transitions on that superset. A=`3424414134113411` leaves 0 states, whereas B=`1341411134113411` leaves 1066. Neither A nor B is possible from that B image. So even with arbitrary starts at the common branch, a *complete* tight A return is impossible and at most one complete B return is possible. Partially following A before a slack edge remains legal.

In the graph retain the number of visits to that branch since the most recent positive-slack edge, and a single bit saying the current tight excursion took the initial A edge. Clear the bit on slack. Reject a completed A return, and reject a third branch visit in any tight run. The only tight closed walks in the base graph are concatenations of the two named cycles, so those transitions are sound. The resulting graph has 34,159 vertices and 59,279 edges, and alone bounds the share by 9/49.

## Combine with raw cuts

Add these five forbidden gap factors as suffix tracker intersections, in order:
    
    1341113414111341134111341
    1113411341113414111341413
    4113411134141113411134141113414134113
    4113411342441413411341
    411341113414111341134113424414134113424
    
The first three are from [the elapsed-share certificate](https://github.com/eliottcassidy2000/math/blob/011c32488d2ee1e9cc14f3f71e59e26b182dd4f4/research/hadamard-rule30-width27-exact-gap-share-and-width26-time-bound.md). The fourth is [Weil's width-28 pure-cycle cut](https://github.com/eliottcassidy2000/math/blob/d1fa8101ea7666cb9ebaecfeb29ea218bef32fea/research/weil-rule30-width28-78-sample-gap-cycle-cut.md). The fifth comes from testing `41134111341411134113411342441413411342441413`. Keep 2,470 width-24 states after 32 samples, lift to all 39,520 width-28 assignments, then test the periodic word until the bank vanishes at sample 132. The last eight sizes are 3172,3659,4303,4937,5620,6563,7484,0. The complete gap prefix fixes 134 samples. This uses the same [hybrid replay](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md) at arguments `(28, word, 0, 32, 134)`.

The final graph has 30,631 vertices and 53,325 edges. Its integer potential at weight 39·1{g=3}−7 has maximum 224. The model's single critical cycle is `411341113414111341113414134111342441413`; it still needs a real width-28 lift.

## Replay of new checks
Use E and audit from the linked [full width-25 graph](https://github.com/eliottcassidy2000/math/blob/f6e8c154fcf8f751aed76f56c4a3ea3ccf2adeb3/research/hadamard-rule30-width25-exact-both-rates-and-critical-cycles.md), and cut from the [suffix tracker](https://github.com/eliottcassidy2000/math/blob/ec48fbd5ad8701735e7336205d9db60b31401b88/research/rule30-width25-exact-time-rate-and-gap-refinement.md).
```js

function cutTight(E,loopsAllowed){
 const P=new Int32Array(E.length);
 let dirty=true;while(dirty){dirty=false;for(let i=0;i<E.length;i++)for(let g=1;g<=4;g++){const j=E[i][g-1],v=P[i]+16*(g===3)-3;if(j>=0&&P[j]<v){P[j]=v;dirty=true;}}}
 const tight=(a,b,g)=>P[b]===P[a]+16*(g===3)-3;
 const W=loopsAllowed+2,K=E.findIndex((row,a)=>row.filter((b,g)=>b>=0&&tight(a,b,g+1)&&core.has(a+":"+b+":"+(g+1))).length===2);
 if(K<0)throw Error("branch");
 const root=0,Q=[root],seen=new Map([[root,0]]),G=[],map=[];
 for(let l=0;l<Q.length;l++){
  const id=Q[l],raw=id>>>1,j=Math.floor(raw/W),n=raw%W,far=id&1;map[l]=[j,n,far];
  G[l]=E[j].map((k,g)=>{
   if(k<0)return -1; const keep=tight(j,k,g+1),z=keep?n+Number(k===K):Number(k===K);
 const a=keep&&(far||(j===K&&g===2&&core.has(j+':'+k+':3')));if(a&&k===K)return -1;
   if(z>=W)return -1;
   const i=2*(k*W+z)+Number(a);if(!seen.has(i)){seen.set(i,Q.length);Q.push(i);}return seen.get(i);
  });
 }
 return {G,K,map};
}

const core=new Set(audit(E,3,16,0).edges.map(z=>z.join(":")));
let {G:J,K}=cutTight(E,1);
if(K!==5885||J.length!==34159||J.flat().filter(x=>x>=0).length!==59279)throw Error("branch states");
for(const b of ["1341113414111341134111341","1113411341113414111341413","4113411134141113411134141113414134113","4113411342441413411341","411341113414111341134113424414134113424"])J=cut(J,b);
const v=audit(J,7,39,0);
if(J.length!==30631||J.flat().filter(x=>x>=0).length!==53325||v.peak!==224||v.tight!==39||v.wit!=="411341113414111341113414134111342441413")throw Error("rate");
```

For the direct bank replay, take S from Abel's stabilized output x.out[7]. Replace the incremental lift by S.flatMap(s=>Array.from({length:8},(_,j)=>BigInt(s)+BigInt(j)*2n**25n)), set w=28, and use the same run function. Record A and B, then run both words again from the B image. The four lengths are 0,1066,0,0.

## Follow-up: gap ceiling 8/45

Three more raw cuts from the successive product-maximizing cycles give the stronger finite bound **45K−8m≤259** (asymptotic fraction **8/45**). Apply them in this order to the final graph J above. The `hybrid` function is the same marked prefix lift, not a stable-bank test.

| Candidate word | `hybrid(width, word, 0, prefix, L)` | First failure in this superset | Additional forbidden complete-gap factor |
|---|---|---:|---|
| `411341113414111341113414134111342441413` | width 26, prefix 25, L=84 | 84 | `41134111341411134111341413` |
| `4113411342441413411342441413` | width 28, prefix 26, L=84 | 82 | `41134113424414134113424` |
| `4113411134141113411342441413` | width 28, prefix 24, L=115 | 115 | `4113411134141113411342441413411341` |

The final bank counts for these checks are respectively (4827,5607,1968,2257,1136,1311,0); (5847,6614,7517,8697,9882,0); and (2397,2753,3172,3659,4303,0). The final reduced product has 30,000 vertices, 52,268 edges, and `audit(J,8,45,0)` gives peak 259 and the 77-edge tight recurrent core. One equality cycle is `411341113414111341134113424414134111342441413`. The current sharpness statement is still only for the product graph.
