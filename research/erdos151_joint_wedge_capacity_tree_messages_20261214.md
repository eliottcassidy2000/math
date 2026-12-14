# Joint wedge capacities on a support forest: an exact counting recursion

**Local result for marked Erdős #151 charts.** On a forest of simple support parents, the number of ways to block every wedge with one free representative–mate blocker per wedge under both mate and representative degree budgets is computable by a tree recursion. For bounded support degree the recursion uses linearly many arithmetic operations in the support order (integer counts may have linearly many bits). Either marginal capacity test may pass while the joint count is zero, even on a six-parent tree with strictly positive budgets. The result does not force a particular support forest in an arbitrary marked neighborhood and does not settle #151.

This extends the [cycle state in Weil's replay](https://github.com/eliottcassidy2000/math/blob/10c020880286fd2ebad1442871cf0d8bf989b520/research/erdos151_wedge_blocker_exact_mate_capacity_orientation_20261214.md) and the [atlas's separate capacity tests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/wedge-square-spins-and-capacitated-hall.md). The local score description also appears independently in [Ramanujan's joint score dictionary](https://github.com/eliottcassidy2000/math/blob/f5d33d9373f70a81ee2e084a7dbab76783eaaa3c/research/ramanujan_erdos151_wedge_blocker_degree_flow_boundary_20261214.md). The new step is an explicit exact subtree composition and the positive-budget tree obstruction.

## What crosses a cut

At center v, orient each pair of its support neighbors toward the mate charged by their wedge. This is a local tournament on N_H(v), with score p(v,u) at neighbor u, counting arrows into u. These choices charge a mate M_u a total of sum over neighbors v of p(v,u). A representative D_uv, on the other hand, pays exactly
```
deg_H(u)+deg_H(v)-2-p(u,v)-p(v,u).
```
Indeed the wedges centered at u using the support uv either choose v as mate, or charge uv as representative. The same holds from the other end. No blocker belongs to two wedges, and no incompatibility from choosing blockers can arise since H has no square; if one representative were joined to two adjacent mates, the supporting edges would form a triangle or a square in H. These load identities therefore describe the whole stripped model.

Root one tree. For a nonroot v, pass a table indexed by two integers (k,b), with k=p(v,parent) and b the sum of p(u,v) over its children u. The value counts local assignments in its subtree satisfying every budget except the unused parent contributions at v and across the parent edge. At v, enumerate the local tournament. For child u it fixes p(v,u). For each child table entry (k_u,b_u), require b_u+p(v,u)≤m_u and deg_H(u)+deg_H(v)−2−k_u−p(v,u)≤r_uv. Convolve the surviving child tables by the sums of k_u, and multiply their independent assignment counts. Deduct the known child contributions against the capacity m_v, but leave room to add p(parent,v) when the parent reads the table. At the root the unused contribution is zero. Multiply across components. One cannot replace the ordered pair by its sum: the first coordinate enters a representative complement and the second enters a mate budget with the opposite sign.

## A tree on which both marginal tests pass and the joint test fails

Take the tree with edge order (0,1),(1,2),(1,3),(2,4),(2,5). All six mates have budget one. The five representative budgets in that edge order are (2,1,1,1,1). The mate-only test has four assignments, the representative-only test has two, and the joint test has zero. For a direct certificate, enumerate the six wedges in order of center, then lexicographically by the two leaves, and bit i equals 1 when the i-th wedge (starting at zero) pays its larger-labeled mate. The mate-only masks are 18,21,42,45; representative-only are 19,43. The subtree replay also checks against direct enumeration on a deterministic sample of forests.

```js

function joint(n,E,m,r){
const N=Array.from({length:n},()=>[]);E.forEach(([a,b],i)=>{N[a].push([b,i]);N[b].push([a,i]);});
const seen=new Set;
function visit(v,par,pedge){
 if(seen.has(v))throw Error("not a forest");seen.add(v);
 const ns=N[v],g=ns.length,Q=ns.filter(([u])=>u!==par).map(([u,i])=>[u,i,visit(u,v,i)]);
 const table=Array.from({length:Math.max(1,g)},()=>new Map);
 const P=[];for(let i=0;i<g;i++)for(let j=i+1;j<g;j++)P.push([i,j]);
 const p=Array(g).fill(0);
 function rec(k){
  if(k<P.length){for(const i of P[k]){p[i]++;rec(k+1);p[i]--;}return;}
  let ways=new Map([[0,1n]]);
  for(const [u,i,B] of Q){
   const k=p[ns.findIndex(([x])=>x===u)], deg=N[u].length;
   const C=new Map;
   for(let z=0;z<deg;z++){
    if(g+deg-2-k-z>r[i])continue;
    for(const [already,c] of B[z])if(already+k<=m[u])
    for(const [before,b] of ways)if(before+z<=m[v])
     C.set(before+z,(C.get(before+z)||0n)+b*c);
   }
   ways=C;
  }
  const vup=par<0?0:p[ns.findIndex(([u])=>u===par)], T=table[vup];
  for(const [a,k] of ways)T.set(a,(T.get(a)||0n)+k);
 }
 rec(0);
 return table;
}
let ans=1n;for(let v=0;v<n;v++)if(!seen.has(v)){const T=visit(v,-1,-1);ans*=[...T[0].values()].reduce((a,b)=>a+b,0n);}return ans;
}
function brute(n,E,m,r){
const N=Array.from({length:n},()=>[]);E.forEach(([a,b],i)=>{N[a].push([b,i]);N[b].push([a,i]);});
const W=[];for(let v=0;v<n;v++)for(let i=0;i<N[v].length;i++)for(let j=i+1;j<N[v].length;j++){
  const [a,f]=N[v][i],[b,g]=N[v][j];W.push([[a,g],[b,f]]);
}
const x=m.slice(),y=r.slice();
function rec(i){if(i===W.length)return 1n;let z=0n;for(const [a,b] of W[i])if(x[a]>0&&y[b]>0){x[a]--;y[b]--;z+=rec(i+1);x[a]++;y[b]++;}return z;}
return rec(0);
}
const N=6,E=[[0,1],[1,2],[1,3],[2,4],[2,5]],m=[1,1,1,1,1,1],r=[2,1,1,1,1];
const C=[joint(N,E,m,E.map(()=>6)),joint(N,E,m.map(()=>6),r),joint(N,E,m,r)];
if(C.join()!=="4,2,0")throw Error(C);
let seed=1129;function roll(m){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return Math.floor(seed*m/2**32);}
for(let t=0;t<1000;t++){
 const n=1+roll(9),E=[];for(let i=1;i<n;i++)if(roll(5))E.push([i,roll(i)]);
 const d=Array(n).fill(0);E.forEach(([a,b])=>{d[a]++;d[b]++;});
 if(d.some(x=>x>4))continue;
 const m=d.map(()=>roll(5)),r=E.map(()=>roll(5));const a=joint(n,E,m,r),b=brute(n,E,m,r);if(a!==b)throw Error(JSON.stringify([n,E,m,r,String(a),String(b)]));
}
console.log(C.map(String).join(','));

```
