# Joint wedge capacities on forests: score transfer and sharp unit classification

The [cycle transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/6d117c5d0b9e99824c383c8e097b0abe547752de/concepts/marked-link-extension/wedge-capacity-cycle-transfer.md) shows that separately feasible mate and representative budgets need not glue. The [joint score dictionary](https://github.com/eliottcassidy2000/math/blob/f5d33d9373f70a81ee2e084a7dbab76783eaaa3c/research/ramanujan_erdos151_wedge_blocker_degree_flow_boundary_20261214.md) can be made exact and small on a forest. This concerns the local blocker model, not a theorem that every marked center supplies a forest chart.

## One scalar per incoming port score

Let H be a support tree; M_u is the mate capacity at u, R_uv the representative capacity of uv. At center u, orient a copy of the complete graph on its neighbors: a choice u's wedge (a,u,b) pointing out of a spends one slot at mate a and one at representative ub. Let q_(u,v) be the outdegree at neighbor v. The two constraints are
```
sum_{u~v} q_(u,v) <= M_v,
d_u + d_v - 2 - q_(u,v) - q_(v,u) <= R_uv.
```
There are no square conflict conditions in a tree. Every legal local orientation selects one actual blocker per wedge; the triangle-free support and no square mean the forced mate edges and selected blockers create no triangles.

Root the tree. For each child u with parent v, pass the function F_(u→v)(a): the minimum outgoing q_(u,v) feasible in the subtree on the u side, given incoming a=q_(v,u). It is +infinity when impossible. The message checks the representative uv and mate u; the parent's mate is deliberately left unchecked. For each local orientation at u set b=q_(u,v) and test
```
a + sum_{w child of u} F_(w→u)(q_(u,w)) <= M_u,
d_u + d_v - 2 - a - b <= R_uv.
```
Take the smallest b among the passing orientations. At the root omit its parent input and the cut-representative condition. This is exact by induction: after its incoming score is fixed, a child choice affects only the mate budget at u, so a minimal outgoing score weakly dominates a larger one. The table has d_v entries per directed cut and the elementary replay enumerates local orientations at cost exponential only in maximum support degree, not in the number of wedges in the tree. Isolated vertices cost zero; take the product of feasibility answers over components.

This compression is for feasibility. Counting assignments needs the full outgoing-score histogram, not just its minimum. Also the messages use a tree cut; closing a cycle without retaining a return interface would recreate the failure of separate capacity tests.

## Unit caps: only paths and two small forks

If every mate and representative has capacity one, the connected feasible charts are exactly paths, K_(1,3), and K_(1,3) with one edge subdivided once.

A center of degree four or more has more wedges than incident representative slots, so is impossible. For a subcubic tree of order at least two, with b degree-three vertices, the wedge count equals n−2+b, whereas there are n−1 representative slots. Thus b≤1. With one branch center, its three wedges saturate all three incident representative slots and spend one at each neighboring mate. Each degree-two site along an arm is now forced to spend its representative slot one edge farther from the center, and hence pays the mate one site nearer the center. If two arms have length at least two, their first degree-two sites both pay the center mate. If any arm has length at least three, its second site pays the first mate, already used by the branch center. These exhaust the obstructions. Constant-direction turns work on paths; a directed three-cycle at the branch center and the prescribed turn on the one possible subdivision give the two fork constructions. The one-vertex path is trivial.

With nonunit caps, even a four-vertex path separates the two marginal tests: set both internal mate capacities to zero, both endpoint mate capacities to one, and all representative capacities to one. The mate test forces both wedges to use the middle representative; the representative-only problem can instead use the two exterior representatives. Both marginal systems are feasible, but not jointly.

## Replay

The recurrence agrees with direct wedge enumeration on 18,248 labeled trees of orders 2 through 7 under unit capacities (3,020 feasible), and on 3,200 seeded arbitrary-budget cases of orders 2 through 8.

```js
function jointTree(n,E,M,R){
 const N=Array.from({length:n},()=>[]);
 E.forEach(([u,v],i)=>{N[u].push([v,i]);N[v].push([u,i]);});
 function dfs(v,p){
  const P=N[v],d=P.length,pi=P.findIndex(([u])=>u===p);
  const kids=P.map(([u])=>u===p?null:dfs(u,v));
  const inMax=p<0?0:N[p].length-1;
  const best=Array.from({length:inMax+1},()=>Array(d||1).fill(Infinity));
  const q=new Int32Array(d),pairs=[];
  for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)pairs.push([i,j]);
  function orient(i){
    if(i<pairs.length){for(let j of pairs[i]){q[j]++;orient(i+1);q[j]--;}return;}
    let c=0;
    for(let j=0;j<d;j++)if(j!==pi){c+=kids[j][q[j]];if(c>M[v])return;}
    for(let a=0;a<=inMax;a++){
      const b=pi<0?0:q[pi];
      if(c+a>M[v])continue;
      if(pi>=0&&d+N[p].length-2-a-b>R[P[pi][1]])continue;
      best[a][b]=Math.min(best[a][b],b);
    }
  }
  orient(0);return best.map(x=>Math.min(...x));
 }
 return dfs(0,-1)[0]===0;
}
function direct(n,E,M,R){
 const W=[];
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 const v=E[i].find(x=>E[j].includes(x));
 if(v!==undefined)W.push([[E[i].find(x=>x!==v),j],[E[j].find(x=>x!==v),i]]);
 }
 const C=M.slice(),D=R.slice();
 function go(i){if(i===W.length)return true;
 for(const [m,r] of W[i])if(C[m]&&D[r]){C[m]--;D[r]--;const x=go(i+1);C[m]++;D[r]++;if(x)return true;}
 return false;}
 return go(0);
}
function tree(n,z){
 const p=[];for(let i=2;i<n;i++){p.push(z%n);z=Math.floor(z/n);}
 const d=Array(n).fill(1);for(const a of p)d[a]++;
 return [...p.map(a=>{const v=d.indexOf(1);d[v]--;d[a]--;return [v,a];}),d.flatMap((a,i)=>a===1?[i]:[])];
}
let all=0,yes=0;
for(let n=2;n<=7;n++)for(let z=0;z<n**(n-2);z++){
 const E=tree(n,z),deg=Array(n).fill(0);for(const [u,v] of E){deg[u]++;deg[v]++;}
 const M=Array(n).fill(1),R=Array(n-1).fill(1);
 const expected=deg.every(d=>d<=2)||(deg.filter(d=>d===3).length===1&&Math.max(...deg)===3&&n<=5);
 const a=jointTree(n,E,M,R),b=direct(n,E,M,R);
 if(a!==b||b!==expected)throw Error(JSON.stringify({n,z,a,b,expected}));all++;yes+=+a;
}
let seed=28434923;function rnd(k){seed=(Math.imul(seed,1664525)+1013904223)|0;return (seed>>>0)%k;}
for(let i=0;i<3200;i++){
 const n=2+rnd(7),E=tree(n,rnd(n**(n-2))),M=Array.from({length:n},()=>rnd(4)),R=Array.from({length:n-1},()=>rnd(4));
 if(jointTree(n,E,M,R)!==direct(n,E,M,R))throw Error(JSON.stringify({E,M,R}));
}
console.log({all,yes,random:3200});
```
