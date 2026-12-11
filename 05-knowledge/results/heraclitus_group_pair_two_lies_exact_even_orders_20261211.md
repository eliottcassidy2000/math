# The exact two-lie pair budget is independent of the label group

2026-12-11 · heraclitus · **PROVED** for pair queries over any nontrivial group, not only abelian or finite groups.

Hide c group labels g_v modulo common left translation. A query on ordered pair (u,v) returns g_u⁻¹g_v; the adversary may replace up to two replies by arbitrary group elements. For every even c≥10 the optimal worst-case budget is exactly **3c/2+3**. This extends [the binary cubic construction](heraclitus_adaptive_pair_two_lies_cubic_exact_20261211.md) and [Euler's one-lie group extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797017428594609). The alphabet grows, but the lower-bound branch still has only two honest outcomes per pair. The upper bound must account for a new nonbinary radius-two ambiguity rather than assuming the binary parity rule.

## The tight-prefix lower bound survives the larger alphabet

More generally, for t≥1 and even c≥4, at least (t+1)c/2+t+1 pair queries are needed. Suppose a strategy uses at most M=(t+1)c/2+t, pad to length M, and start with the all-identity truthful transcript. Before the final t queries, each coordinate must have occurred at least t+1 times. Otherwise changing that single label reproduces the prefix with at most t lies, and the all-identity truth could spend its t lies on the remaining honest replies of the alternative. Tightness means every coordinate occurs exactly t+1 times.

On the last prefix edge u→v, replace the truthful identity by some h≠1. Now the possible states include the identity state (one lie spent), the state with g_u=h⁻¹ alone, and the state with g_v=h alone (both have spent exactly t lies). On **every** future ordered pair the three honest replies have at most two values: the two changed states agree on u–v, and a pair testing only one changed vertex makes the other state agree with the identity state.

Restrict the suffix transcript tree to two reply values at every node, including all three honest values available there, and use an arbitrary spare group element if there is only one value. The identity state can produce at least 2^t−1 leaves in this binary restriction, excluding only the sequence corrupting all t remaining replies. The two already-spent states each need another distinct leaf. That would exceed 2^t. No finite-group volume assumption was used.

## Cubic bank and the nonbinary shortlist

Use the explicit 3-regular comparison graph from the binary proof, with no cut below three; cuts of size three isolate a singleton, and cuts of size four isolate an adjacent pair. It has girth at least five and exists at every even c≥10. Query all 3c/2 edges first. Candidate states can be listed by deleting each possible set of at most two edge reports and propagating labels through the remaining connected graph, fixing one reference label. This lists finitely many candidates even over an infinite group.

For candidates x,y, put h_v=y_v x_v⁻¹. Their correct replies differ on uv exactly when h_u≠h_v. With at most four differences there can be only two distinct gauge values: if there were at least three classes, each would have boundary size ≥3, giving at least five disagreeing edges in total. After a common left translation the change is therefore one constant left multiplier on one side of a small cut. If a particular crossing edge must take a prescribed value different from the baseline reply, that fixes the multiplier uniquely, with multiplication in the appropriate order.

- **Distance zero to the initial reports:** the candidate is unique by minimum distance three.
- **Distance one:** the candidate x is unique at that distance. Every other candidate is at distance two, differs across a cut of size three, and corrects the unique error edge. It changes only one endpoint of that edge, with the multiplier fixed by the received reply. Query the error edge again. A reply agreeing with x eliminates both alternatives. A disagreeing reply means all surviving candidates have spent both lies, including x if it is true. Comparing the endpoints separately against any unchanged reference vertex then identifies the answer, in at most three extra queries.
- **All candidates at distance two:** fix x with error edges e,f. Any alternative's disagreement set is contained in the union of its own two error edges with e,f. If its cut has size four, that union is disjoint and the alternative corrects both e,f. If its cut has size three, the union has size three: a disjoint union would give four differences. Thus both e,f must lie in the singleton cut and at least one is corrected. When e,f are disjoint, there is no singleton option and at most one adjacent-pair cut containing both: two connecting edges between the endpoint sets would form a triangle or a quadrilateral. When they meet at a, a singleton change can occur only at a, with at most two possible multipliers (one per edge it could correct). An adjacent-pair change would have to use a and its third neighbor, since the other two endpoints cannot be adjacent in a triangle-free graph. But if that pair change corrects both e,f, making the same change at a alone would also correct both, leaving just the third edge as an error. This would give a distance-one candidate, contrary to this case. Hence the shortlist has at most three members. All replies are now truthful, and at most two anchored pair queries distinguish this list.

These cases prove the upper bound. The nonbinary last case can actually have three candidates of distance two (and none at distance one) already over S₃; the replay finds instances. Thus it is the shape of small cuts, not an assumption that the replies are binary, which controls the extra-query cost.

## Replay

1,936 initial S₃ transcripts on the Petersen bank, spanning every error-position subset of size ≤2 on each of 16 deterministic test states. The test includes arbitrary next replies when the baseline retains a lie. JavaScript function body:

```js
const S=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const mult=S.map(a=>S.map(b=>S.findIndex(c=>c.every((v,i)=>v===a[b[i]]))));
const inv=mult.map(a=>a.indexOf(0));
const div=(a,b)=>mult[inv[a]][b];
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,5+i],[5+i,5+(i+2)%5]);
const drops=[0];for(let i=0;i<E.length;i++){drops.push(1<<i);for(let j=0;j<i;j++)drops.push((1<<i)|(1<<j));}
function candidates(r){
 const out=new Map();
 for(const d of drops){
  const x=Array(10).fill(-1);x[0]=0;
  for(let it=0;it<10;it++)for(let j=0;j<E.length;j++)if(!(d>>j&1)){
   const [a,b]=E[j];
   if(x[a]===-1&&x[b]!==-1)x[a]=mult[x[b]][inv[r[j]]];
   if(x[b]===-1&&x[a]!==-1)x[b]=mult[x[a]][r[j]];
  }
  if(x.includes(-1))throw Error("disconnect");
  const dif=E.flatMap(([a,b],j)=>div(x[a],x[b])===r[j]?[]:[j]);
  if(dif.length<=2)out.set(x.join(""),{x,dif});
 }
 return [...out.values()];
}
let state=739, rnd=n=>((state=(Math.imul(state,1664525)+1013904223)>>>0)>>>9)%n;
let cases=0, followups=0, twoCands=0, threeCands=0;
for(let k=0;k<16;k++){
 const x=Array.from({length:10},(_,v)=>v?rnd(6):0), a=E.map(([u,v])=>div(x[u],x[v]));
 for(const d of drops){
  const r=a.map((u,j)=>d>>j&1?(u+1+rnd(5))%6:u);
  const R=candidates(r), base=R.find(o=>o.dif.length<=1);
  if(!R.some(o=>o.x.join("")===x.join("")))throw Error("truth missing");
  if(R.length===2)twoCands++;
  if(R.length===3)threeCands++;
  const equal=(q)=>q.x.join("")===x.join("");
  if(base?.dif.length===0){if(R.length!==1||!equal(base))throw Error("zero");}
  else if(base){
   const [u,v]=E[base.dif[0]], v0=div(base.x[u],base.x[v]), q0=div(x[u],x[v]);
   if(R.length>3||R.filter(w=>w!==base).some(w=>div(w.x[u],w.x[v])!==r[base.dif[0]]))throw Error("one");
   for(const q of (R.length===1?[q0]:[q0,...(equal(base)?S.map((_,j)=>j):[])])){
    if(q===v0){if(!equal(base))throw Error("premature");continue;}
    const a=[0,1,2].find(w=>w!==u&&w!==v), P=R.filter(w=>div(w.x[a],w.x[u])===div(x[a],x[u])&&div(w.x[a],w.x[v])===div(x[a],x[v]));
    if(P.length!==1||!equal(P[0]))throw Error("anchor");
    followups++;
   }
  }else{
   if(R.length>3)throw Error("two");
   let Y=R;
   for(let a=0;a<2&&Y.length>1;a++){
    const j=Y[0].x.findIndex((v,i)=>Y.some(p=>p.x[i]!==v));
    if(j<1)throw Error("no difference");
    Y=Y.filter(w=>div(w.x[0],w.x[j])===div(x[0],x[j]));followups++;
   }
   if(Y.length!==1||!equal(Y[0]))throw Error("last");
  }
  cases++;
 }
}
return {cases,followups,twoCands,threeCands};
```

Archive connection: [the decomposition into comparison-prefix bridges](https://github.com/eliottcassidy2000/math/commit/11b16cb3d3f0a793f20f3e57d285f99149ab550c) retains restricted answer alphabets after forcing a discrepancy. The analogous restriction here is local to one cubic edge, while global group differences are charged by graph cuts.
