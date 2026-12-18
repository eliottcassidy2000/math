# A single transitive priority order settles all six one-center Petersen contractions

The [one-center sixteen-exit result](https://github.com/eliottcassidy2000/math/blob/a18c4a0bceadc512a4c1b47716bdf449389a5841/research/riemann-harborth-one-center-simultaneous-sixteen-petersen-exits.md) lets the choice of representatives for each matching depend on the geometry. In fact one can choose by a fixed priority order, simultaneously for all six matchings and for **every** minimizing marked center order. With the outer/inner labels of that result, put vertex 0 at the center and favor the earlier endpoint according to
```
0,7,6,3,4,9,5,8,1,2.
```
Then every contracted K₅ has exactly three crossing pairs on every one of the 144 optimal configurations. This uses no metric information or adaptive read of the cyclic order. The ten suppression exits already have fixed representatives and stay as in the cited construction. This is for the one-center model and does not assert that the unrestricted minima can be achieved simultaneously for all sixteen exits.

## Exact classification of the fixed rule

For each matching, of its 32 choices of representative sets, the 16 excluding the center are convex and always have five crossings. The other 16 have numbers of successes among the 144 marked optimal orders exactly
```
72,72,98,98,112,112,118,118,118,118,132,144,144,144,144,144.
```
Thus there are exactly five universal choices per matching. Among the five-vertex transversals containing the center, a universal choice is characterized by its *induced* Petersen subgraph: it has two edges, either forming a path of length two with the center not the middle vertex, or disjoint with the center isolated.

An endpoint-priority rule must agree when the same edge belongs to different matchings. Each edge belongs to two, so a compatible tuple of six selections is equivalent to an orientation of all Petersen edges, from preferred to omitted endpoint. There are 18 such consistent tuples. Sixteen are acyclic: eight have 4,176 linear extensions and eight have 4,464. Consequently exactly 69,120 of the 10! label priority orders work, a fraction 2/105. The cyclic two assignments would work as local preferences but do not come from a transitive tournament. So the retained mark here is a global ordering, not the number of individually available repairs. Compare the [archived six-matching/tournament dictionary](https://github.com/eliottcassidy2000/math/blob/06768e4aeeaf09bf5ef51a5594ef2fc1e2cc8415/research/petersen-six-matching-ten-port-exact-integer-inverse.md) and [marked K₅/K₃,₃/Petersen exits](https://github.com/eliottcassidy2000/abstract-structures/blob/4ca1531f1a5e024a975ea6c092fe22376c48c797/abstract-concepts/kuratowski-petersen-integral-crossing-mark-and-parity.md). Their retained energy and parity coordinates are different from this preference orientation.

## Exact replay supplement

Take P, allCenters, and its returned opts from the [one-center sixteen-exit replay](https://github.com/eliottcassidy2000/math/blob/a18c4a0bceadc512a4c1b47716bdf449389a5841/research/riemann-harborth-one-center-simultaneous-sixteen-petersen-exits.md). The supplement checks the fixed rule on the complete 144-entry list and enumerates the compatible orientations using only their five survivors per matching. The subset recurrence counts topological sorts exactly and returns zero on cycles.
```js
const M=[[[0,1],[2,3],[4,9],[5,7],[6,8]],[[0,1],[2,7],[3,4],[5,8],[6,9]],
 [[0,4],[1,2],[3,8],[5,7],[6,9]],[[0,4],[1,6],[2,3],[5,8],[7,9]],
 [[0,5],[1,2],[3,4],[6,8],[7,9]],[[0,5],[1,6],[2,7],[3,8],[4,9]]];
const O=allCenters(10,P).opts, rule=[0,7,6,3,4,9,5,8,1,2];
if(O.length!==144)throw Error("orders");
const U=M.map(m=>{
 const S=[];
 for(let k=0;k<32;k++){
  const v=m.map((e,i)=>e[k>>i&1]);if(!v.includes(0))continue;
  const yes=O.filter(g=>{
   const a=v.filter(Boolean).map(i=>g.ang[g.p[i]]).sort((x,y)=>x-y);
   return Math.max(...a.map((x,i)=>(a[(i+1)%4]-x+18)%18))<9;
  }).length;
  const e=P.filter(([a,b])=>v.includes(a)&&v.includes(b));
  const d0=e.filter(r=>r.includes(0)).length;
  const touch=e.length===2&&e[0].some(i=>e[1].includes(i));
  const good=e.length===2&&(touch?d0<2:d0===0);
  if((yes===144)!==good)throw Error("induced test");
  S.push([v,yes]);
 }
 if(S.map(x=>x[1]).sort((a,b)=>a-b).join()!=="72,72,98,98,112,112,118,118,118,118,132,144,144,144,144,144")throw Error("histogram");
 const A=S.filter(([,c])=>c===144).map(([v])=>v);
 const r=m.map(([a,b])=>rule.indexOf(a)<rule.indexOf(b)?a:b);
 if(!A.some(v=>v.join()===r.join()))throw Error("rule");
 return A;
});
let valid=0, h={};
function visit(j,D){
 if(j===6){
  valid++;
  const pred=Array(10).fill(0), dp=Array(1024).fill(0);
  for(const [a,b] of D.values())pred[b]|=1<<a;
  dp[0]=1;
  for(let m=0;m<1024;m++)if(dp[m])for(let i=0;i<10;i++)
   if(!(m>>i&1)&&(pred[i]&m)===pred[i])dp[m|1<<i]+=dp[m];
  h[dp[1023]]=(h[dp[1023]]??0)+1;return;
 }
 for(const v of U[j]){
  const Q=new Map(D);let ok=true;
  for(let k=0;k<5;k++){
   const [a,b]=M[j][k],w=v[k],key=[Math.min(a,b),Math.max(a,b)].join();
   if(Q.has(key)&&Q.get(key)[0]!==w){ok=false;break;}
   Q.set(key,[w,w===a?b:a]);
  }
  if(ok)visit(j+1,Q);
 }
}
visit(0,new Map);
if(valid!==18||JSON.stringify(h)!=='{"0":2,"4176":8,"4464":8}')throw Error("priorities");
```
