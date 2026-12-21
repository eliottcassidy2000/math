# The fully active wheel: complete mixed-fault read frontier

For the four literal rows in the [fully active thirteen-site wheel](https://github.com/eliottcassidy2000/math/blob/d23b1864f653c551e4706c137832a98c01019d62/research/nemenyi-gilbreath-fully-active-wheel-noisy-row-budgets.md), use every named cell at depths 3 through H as a potential report, with no rereads. Let e be the number of silent wrong reports allowed and s the number of announced erasures allowed; count both as attempts. Set D=2e+s+1.

- **Feasibility:** for H≤12 recovery is possible iff D≤H−2. There are no later reports; D>10 is impossible.
- **Adaptive:** whenever feasible the exact optimum is **3e+s+2**, independent of the cutoff H. This covers every mixed budget, not just the prior one-lie/one-erasure case.
- **Fixed before the apex (H≤11):** exact cost is **3D−2 min(u,floor(D/2))**, where u=0 through H=5, u=1 at H=6, and u=2 for 7≤H≤11.
- **Fixed at H=12:** exact cost is **max(2D,3D−5)**.

For example four wrong reports plus one erasure first become feasible at the apex and need **15 adaptive or 25 fixed** reads. With only depth 11, four wrong reports alone take 14 adaptive or 23 fixed. These are finite, literal report results for the four modular carrier words. They make no claim that all four have actual prime witnesses or that their leading walls behave this way. They extend [Euclid's independent zero-erasure ladder](https://github.com/eliottcassidy2000/math/blob/ea60b2e62ca34fe740199b4cf9319688afb9c91f/research/euclid-gilbreath-fully-active-wheel-noisy-pascal-reads.md), using the [marked observation-layer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md).

## Fixed proof: two pairs and two diagonals

Number the source words 0,1,2,3 in the order of the source. The six masks in the replay are four singleton cuts and two balanced cuts. Only AB|CD (mask 3, pairs {0,1} and {2,3}) exists before the apex. At H=12 there is exactly one copy of the other balanced cut (mask 6, whose two singletons 1 and 2 are on the same side). Within either original pair, one singleton type has capacity u and the other has capacity H−2−u before the apex. The total capacities follow by literal XOR evolution, not by an independence assumption. The minimum distance of the entire bank is H−2, witnessed by either within-pair flip. The pairwise separating counts certify this at every H; the column counts in the replay check the other four pairs as well. Full-bank distance exactly governs feasibility with adaptive queries because a shared corrupted transcript for a closest pair can be answered on demand.

Let x,y be the numbers of singletons used in the two pairs and z the number of AB|CD copies used. Before the apex x,y≥D. A cross pair of lowest-used singletons gives z≥D−2u; moreover total cost cannot be 2D when D is odd, since then z=0, x=y=D and the least-used singletons have total at most D−1. These bounds combine to the stated formula. They are attained by using D singletons in each pair, as close to balanced as the smaller capacity u allows, and then adding the requisite z.

At the apex choose the crossed report as well. Then each pair needs D−1 singleton reports. For D≤5 split these as equally as possible; if D−1 is odd, choose the two opposite allocations so the sums on the two cross pairs not distinguished by the crossed report are both D−1. One ordinary balanced report then gives cost 2D. A cost below 2D would force both singleton totals D−1 and no ordinary balanced report, which cannot separate those two cross pairs: their sums total just 2D−2. For D≥6 use two copies of the smaller singleton in each pair and D−3 of the larger; the minimum cross-pair contribution is 4 (the two smaller singletons lie on the same side of the crossed report). Add D−4 ordinary balanced reports, giving 3D−5. The two smaller singletons, with capacity two each, always force at least D−4 ordinary balanced reports irrespective of whether the crossed report is used; hence this higher bound is sharp.

## Adaptive proof by exact finite decision recursion

Use a state of four remaining lie allowances (−1 means excluded), per-mask cell capacities, remaining queries and remaining erasures. Both binary successor states and, if permitted, the announced-erasure state must win for a proposed query. This is a necessary and sufficient recursion by induction. Query masks coinciding up to complement on the live targets can share one abstract inventory: once a target is excluded it cannot return, so the inventory is safe in either direction. The replay's lower-bound prunes are the transcript sphere count after removing announced erasures, and a two-live-target cut: to separate residual allowances ℓ_i,ℓ_j with b erasures, the remaining available separating cells must number at least ℓ_i+ℓ_j+b+1. No sample or random search supplies the lower bounds.

The replay certifies every depth and every feasible fault budget (30 combinations before applying the depth constraint). Fixed costs are additionally computed by direct mask enumeration as a check on the closed form.

```js

const W=["0011010101","0011010100","0010101100","1010101100"];
const R=W.map(w=>{let x=[[...w].map(Number)];while(x.at(-1).length>1)x.push(x.at(-1).slice(1).map((v,i)=>v^x.at(-1)[i]));return x});
const M=[1,2,3,4,6,7], edges=[];
for(let i=0;i<4;i++)for(let j=0;j<i;j++) edges.push([j,i,M.map(m=>(m>>i^m>>j)&1)]);
const cap=D=>M.map(m=>R[0].reduce((s,w,d)=>s+(d+3>D?0:w.filter((_,i)=>{let v=R.reduce((t,r,j)=>t+(r[d][i]<<j),0);return Math.min(v,15^v)===m}).length),0));
function fixed(C,d){let A=[],best=Infinity;function g(i,s){if(s>=best)return;if(i===M.length){if(edges.every(([a,b,m])=>m.reduce((n,v,j)=>n+v*A[j],0)>=d))best=s;return;}for(let t=0;t<=C[i];t++){A[i]=t;g(i+1,s+t)}}g(0,0);return best;}
const comb=(n,k)=>k<0||k>n?0:k===0?1:comb(n-1,k-1)*n/k;
function solve(C,e,s){
 const d=2*e+s+1, f=fixed(C,d);if(!isFinite(f))return null;
 let calls=0;const bad=new Set;
 function dfs(V,ct,q,b){
  let ids=V.map((x,i)=>x<0?-1:i).filter(i=>i>=0);if(ids.length<=1)return true;
  if(q<=b)return false;
  if(q-b>=31)throw Error("bitlen");
  if(ids.reduce((t,i)=>t+Array.from({length:V[i]+1},(_,j)=>comb(q-b,j)).reduce((u,v)=>u+v,0),0)>2**(q-b))return false;
  let L=ids.reduce((t,i)=>t|1<<i,0),A=Array(8).fill(0);
  for(let k=0;k<M.length;k++)if(ct[k]){
   let m=M[k]&L,p=Math.min(m,L^m);if(p)A[p]+=ct[k];
  }
  let key=[V,A,q,b].join("|");if(bad.has(key))return false;
  if(++calls>2e6)throw Error("limit");
  for(let i=0;i<ids.length;i++)for(let j=0;j<i;j++){
    let u=ids[i],v=ids[j],m=(1<<u)|(1<<v);
    if(A.reduce((z,c,k)=>z+(k&m&&(k&m)!==m?c:0),0)<=V[u]+V[v]+b)return false;
  }
  const S=M.map((m,k)=>[m,k,ct[k]]).filter(([m,k,c])=>c&&m&L&&((m&L)!==L));
  const seen=new Set;
  for(let [m,k] of S){let a=m&L,g=Math.min(a,L^a);if(seen.has(g))continue;seen.add(g);
   const X=ct.slice();X[k]--;
   const Y=[0,1].map(z=>V.map((v,j)=>v<0?-1:v-+((m>>j&1)!==z)));
   if(dfs(Y[0],X,q-1,b)&&dfs(Y[1],X,q-1,b)&&(!b||dfs(V,X,q-1,b-1)))return true;
  }
  bad.add(key);return false;
 }
 for(let q=0;q<=f;q++)if(dfs([e,e,e,e],C,q,s))return {a:q,f,calls};throw Error("no policy");
}

let checked=0;for(let e=0;e<=4;e++)for(let s=0;2*e+s<10;s++){
 const d=2*e+s+1;
 for(let H=3;H<=12;H++){
  const C=cap(H), z=solve(C,e,s);
  const u=H<=5?0:H===6?1:2;
  const f=H===12?Math.max(2*d,3*d-5):3*d-2*Math.min(u,Math.floor(d/2));
  if(H<d+2?z!==null:!z||z.a!==3*e+s+2||z.f!==f)throw Error([H,e,s,JSON.stringify(z)]);
  checked++;
 }
}
console.log(checked);
```
