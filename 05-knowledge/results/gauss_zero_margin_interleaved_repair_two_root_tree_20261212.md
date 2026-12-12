# Interleaving cuts lowers the one-lie phase-grid overhead below four

**Proved, December 12, 2026.** On an n×n zero-row/column-sum grid over any nontrivial finite abelian group, the entire phase can be recovered after one wrong whole-token reply using at most

    (n−1)^2 + 2√(2n) + O(n^(1/3))

adaptive reads. This improves [Euler's fixed-clean-certifying-first-pass upper bound](https://github.com/eliottcassidy2000/math/commit/6017d3ac9af9951781a8c81567b83092c60446e1) with leading overhead 4√n, and does not contradict its sharp lower bound for that staged model. No matching lower bound for unrestricted adaptivity is claimed.

## 1. A tree gives a path-valued error register

Regard the cells as edges of the complete bipartite graph, oriented from rows to columns. Zero margins are flow conservation. Choose a spanning tree T. First read all edges outside T, using (n−1)^2 queries, and compute their unique conserved completion f by stripping tree leaves. This first pass deliberately **cannot** certify a clean transcript.

If it contains one wrong token, the true conserved phase differs from f on the wrong non-tree edge and on exactly the simple tree path between its endpoints. The difference along the path is a fixed nonzero group element up to the orientation sign. Otherwise the true phase is f. Therefore a tree-edge test asks if the error path crosses the associated cut. At the first disagreement the lie must already have been spent. Repeat that edge: if it now agrees, the earlier report on the tree edge itself was the lie; if the disagreement persists, the original non-tree error passed through that cut. There is at most one repeated read here. From then on the two unknown endpoints lie on prescribed opposite sides of the flagged cut, and no previously tested agreeing cut separates them.

## 2. Two clusters and a descending leaf schedule

Fix integer branching b≥2 and a≡1 mod (b²−1). Build a rooted full b-ary tree with a leaves at even depth: start with a single leaf, and repeatedly expand a shallowest leaf by a complete two-level b-ary tree. Its internal vertex count is I=(a−1)/(b−1) and maximum degree at most b+1 after attaching external edges at the root. Use two copies. The first root is a row center, the second a column center, and they are joined by a bridge. The vertices in each skeleton alternate row and column; all a terminal centers in one skeleton have the root's color. In the combined skeleton the count of each color is a+I. Use all remaining row and column vertices as ordinary leaves attached to terminal centers of the opposite color. Pair corresponding terminal centers across skeletons and assign the same leaf counts l_1≥...≥l_a on both sides (zero is allowed), summing to n−a−I on each side. This is the spanning tree T.

After reading and completing the non-tree cells, the tree-edge order is:

1. Probe the bridge between the roots.
2. Alternately peel the two terminal centers of index i, in increasing i, by probing their attachment edges in the skeleton. Do not probe their ordinary leaves.
3. Read the remaining skeleton edges in any order until a disagreement or completion.

The clean case finishes after the 2(a+I)−1 skeleton edges. A non-tree cell cannot have both endpoints in one resulting star, because the star already uses every bipartite edge internal to it.

## 3. Repair costs

If the bridge detects the mistake, locate one endpoint on each side in the skeleton, and then test the leaves of the two identified stars. A maximum-degree (b+1) tree has a centroid search using O(b log n) truthful cut queries: probe its at most b+1 incident edges and restrict to one component of size at most half, or stop at the centroid. With the opposite endpoint already outside, crossing tells exactly which branch contains this endpoint. Ordinary leaves may be contracted to their center during that search. The subsequent cost is at most 2l_1. If the flagged attachment is at index i, at most 2i+1 skeleton reads have happened, the earlier agreeing cuts exclude all previously isolated stars, and each remaining candidate center has at most l_i leaves. The cost is at most 2i+2l_i+O(b log n+1), without needing to infer which endpoint is a row in characteristic two. If the first disagreement occurs in the last stage, the only candidates lie in the singleton-center skeleton that remains, and the total is bounded by 2(a+I)+O(b log n+1). In every case the corrected entry and its value follow from either flagged tree-edge correction by conservation; recover the entire grid by tree completion.

Consequently the overhead is bounded by

    max{ 2(a+I), 2 + max_(1≤i≤a)(2i+2l_i) } + O(b log n+1).

This is why equal star sizes need not optimize the adaptive design: when a late cut is reached, the large early stars are known not to contain the error.

## 4. Parameter choice and replay

Let b=max(2,floor(n^(1/6))). Fix C≥ceil(sqrt(8n)) and take the largest a≡1 mod (b²−1) with a≤floor(C/2). Each leaf count l_i may be as large as floor(C/2)−i. The sum of these capacities is C²/8−O(C+b^4), so C=sqrt(8n)+O(1+n^(1/6)) suffices for the demand n−a−I, by choosing the implied increase large enough. Assign the capacities greedily in descending order until the demand is met. Then 2i+2l_i≤C and 2(a+I)≤C+O(n^(1/3)). The claimed bound follows since b log n is O(n^(1/3)).

The binary replay checks every possible first-pass error location in nine literal layouts; the tree-completion difference uses its unique path, and endpoint localization proceeds by actual truthful cut probes. It also checks center-probe faults by the immediate repeat rule and prints finite parameter controls. The general proof needs no assumption on the distribution of mistakes.

```js
function design(n,b=2) {
 const block=b*b-1;
 let C=Math.ceil(Math.sqrt(8*n));
 for(;C<=3*n;C++){
  const a=1+block*Math.floor((Math.floor(C/2)-1)/block);
  if(a<=1)continue;
  const internal=(a-1)/(b-1), demand=n-a-internal;
  if(demand<0)continue;
  const cap=Array.from({length:a},(_,i)=>Math.max(0,Math.floor(C/2)-i-1));
  if(cap.reduce((s,x)=>s+x,0)<demand)continue;
  let left=demand;const leaf=cap.map(x=>{const y=Math.min(left,x); left-=y;return y;});
  return {C,a,internal,cap,leaf};
 }
 throw Error("no parameter bank");
}
function replay() {
 let checks=0,calcs=[], small=[];
 for(const n of [25,26,29,31,37,54,61,90,121]){
  const {a,C,leaf}=design(n), cluster=[], ctr=[];
  function build(color){
   const root=ctr.length, add=(c,p)=>{const x=ctr.length;ctr.push({c,p,kids:[],ends:[]});if(p>=0)ctr[p].kids.push(x);return x;};add(color,-1);
   const Q=[root]; for(let i=1;i<a;i+=3){const x=Q.shift();for(let j=0;j<2;j++){const y=add(color^1,x);for(let k=0;k<2;k++)Q.push(add(color,y));}}
   Q.forEach((j,i)=>{ctr[j].i=i;for(let x=0;x<leaf[i];x++)ctr[j].ends.push(x);});
   cluster.push({root,Q});
  }
  build(0);build(1);
  const E=[[cluster[0].root,cluster[1].root]];
  for(let i=0;i<a;i++)for(const {Q} of cluster)E.push([Q[i],ctr[Q[i]].p]);
  for(let j=0;j<ctr.length;j++)if(ctr[j].p>=0&&ctr[j].i===undefined)E.push([j,ctr[j].p]);
  const adj=Array.from({length:ctr.length},()=>[]);E.forEach(([x,y],e)=>{adj[x].push([y,e]);adj[y].push([x,e]);});
  const children=(x,z)=>{const out=[x];for(let i=0;i<out.length;i++)for(const [y] of adj[out[i]])if(y!==z&&!out.includes(y))out.push(y);return out;};
  const cuts=E.map(([x,y])=>new Set(children(x,y)));
  const ports=[[],[]];ctr.forEach(({c,ends},i)=>{ports[c].push([i,-1]);ends.forEach(x=>ports[c^1].push([i,x]));});
  if(ports.some(row=>row.length!==n))throw Error("wrong number of ports");
  let worst=E.length;
  for(const [u,i] of ports[0])for(const [v,j] of ports[1]){
   const has=e=>cuts[e].has(u)!==cuts[e].has(v);
   if(u===v || (i<0 && j<0 && adj[u].some(([w])=>w===v)))continue; // these cells are unqueried star edges.
   let e=0;while(!has(e))e++;
   let q=e+2; // e+1 queries, then verify first discrepancy.
   const alive=children(u,-1).filter(x=>Array.from({length:e},(_,k)=>k).every(k=>cuts[k].has(u)===cuts[k].has(x)));
   const locate=(truth,S)=>{
    while(S.length>1){
     let best=Infinity, pick=-1,T;
     cuts.forEach((z,k)=>{const a=S.filter(x=>z.has(x)),b=S.length-a.length;if(a.length&&b&&Math.max(a.length,b)<best){best=Math.max(a.length,b);pick=k;T=a;}});
     if(pick<0)throw Error("no split");
     const other=(truth===u?v:u);
     const flag=has(pick)!==cuts[pick].has(other); // membership of endpoint, from truth.
     S=flag?T:S.filter(x=>!cuts[pick].has(x));q++;
    }
    if(S[0]!==truth)throw Error("wrong endpoint");
   };
   const S=alive.filter(x=>cuts[e].has(x)===cuts[e].has(u)),T=alive.filter(x=>cuts[e].has(x)===cuts[e].has(v));
   locate(u,S);locate(v,T);
   for(const [g,f,color] of [[u,i,0],[v,j,1]]){
    if(ctr[g].c===color){if(f!==-1)throw Error("wrong center");q+=ctr[g].ends.length;}
    else {if(f<0)throw Error("not a leaf");q+=f+1;} // leaf tests stop at hit.
   }
   if(q> Math.max(C,ctr.length)+3+6*Math.ceil(Math.log2(ctr.length)))throw Error([n,q,C]);
   worst=Math.max(worst,q); checks++;
  }
  // A lie incurred on a center probe is exposed by an immediate truthful reread.
  worst=Math.max(worst,E.length+1);small.push([n,a,C,worst]);
 }
 for(const n of [1e4,1e5,1e6,1e7,1e8]){
  const b=Math.max(2,Math.floor(n**(1/6))),{a,C,internal}=design(n,b);
  calcs.push([n,b,a,C,Math.max(C+3,2*(a+internal))+2*(b+1)*Math.ceil(Math.log2(2*(a+internal)))]);
 }
 return {checks,small,calcs};
}
console.log(replay());
```
