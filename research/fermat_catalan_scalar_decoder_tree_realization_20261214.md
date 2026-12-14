# A depth-two tree realizes any scalar Catalan decoder palette containing 1

**Status.** Exact for marked shore incidence and subadditive test losses. This realizes the sharp scalar decoder using an actual simple bipartite tree. It does not assert that the tested loss is the physical Catalan table, or settle [Erdős #600](https://www.erdosproblems.com/600).

Read the [signed-cycle chart](https://github.com/eliottcassidy2000/math/commit/3948f8509eb8dd028d587e343643394f56f3bac3), [Hadamard's parity extension](https://github.com/eliottcassidy2000/math/commit/b15b3a9b350783d57f96908f079d18bee3db3704), and [Littlewood's logarithmic support bound and abstract sharpness](https://github.com/eliottcassidy2000/math/commit/27506dcf6700844a27f2546d7b1b1e872c9dd8ff). The question here is whether the incidence constraints themselves forbid the extremal palette. They do not, even with no cycles.

## Realization

Let M≥2 and S⊆Z/M contain 1. For each s∈S other than 1 take its nonpositive representative h_s in [1−M,0]. Attach one child to a common root for each s, and attach 1−h_s leaves to that child. Add 1−Σh_s further leaves directly at the root. This is a connected simple tree of depth ≤2. Give each root–child edge the integer coefficient h_s and each leaf edge coefficient 1. The sum of incident coefficients is 1 at **every** vertex. In particular both shores have equal size, by summing this identity over either shore.

For labels b_uv=r_u+r_v in Z/M the total mass is exactly Σ r_v=Σ h_e b_e (where h_e includes the leaf weights). Conversely every edge-label vector lifts by choosing a root residue and recursing; its total is the displayed one. If two edges have equal coefficients mod M, replace their two labels by the sum on one of them, at no extra cost for a common nonnegative subadditive table L with L(0)=0. Thus each scalar step palette S with 1 occurs as the exact optimization of one actual tree, for all targets and every such L, preserving both minimum cost and smallest optimal support. No unspecified padding types enter.

## Sharp family and every target

For r≥3 set M=2^r−1 and S={2^i : 0≤i<r}. Put L(b) equal to the least nonnegative residue of b. Each edge is equivalent to L(b) tokens of its denomination. Two tokens of denomination 2^i may be replaced by one at i+1, using indices modulo r since 2^r≡1. Each carry lowers cost, so it terminates. At a nonzero target W with 1≤W≤M−1 the resulting binary pattern has ordinary integer value W: the only alternate endpoints in [0,M] describe the zero residue. Therefore the minimum cost and the minimum support both equal popcount(W). In fact every optimal assignment uses exactly one token on each of those distinct binary denominations and no others. In particular W=M−1 requires r−1 non-tight edges, exactly floor(log₂ M). This also gives the entire loss profile in this family, by one cyclic-carry rule.

The same support profile holds after rescaling the labels by a unit u and the costs by a positive constant whenever L(bu) dominates c times the least nonnegative representative of b and L(u)=c. One-token choices give the upper bound, and the cyclic carry argument on token counts gives the lower bound and the exact support. For a physical loss with fractional part a·s/M and ai≡1 mod M for a unit i, it would suffice to verify L(i)=1/M: nonnegativity gives the lower bound and subadditivity gives equality in all its multiples. This is a **test**, not a verification for the physical chart. The actual loss may never attain the smallest fractional quantum.

This is a restricted marked model and a transfer from a cyclic digit register to a geometric incidence object, not absolute-shtuka descent. The next physical bottleneck is local: evaluate the first nonzero rounding quantum on an actual family of flexible Catalan charts.

## Subadditive component version

[Hardy's mass-only quotient](https://github.com/eliottcassidy2000/math/commit/409f69da864a478dde11e23ead6ab681dca971c6) has index d and gives at most d−1 active components for arbitrary nonnegative tables. With subadditivity this becomes floor(log₂ d), independent of cycle rank. In each component the minimum cost for a mass class in the global cyclic quotient of order d is a subadditive function: add two realizing vertex assignments and apply subadditivity edge by edge. Apply the subset-collision doubling argument directly to these component menus. Equivalently double all vertex labels of the cheaper component subcollection and zero the dearer one, then restore the missing mass by a zero-edge assignment. For M=2^r−1, use separate balanced trees with palettes {1,2^i} for 1≤i<r; the same least-residue table and target M−1 force one token in each distinct nonunit denomination, hence r−1 active components. This sharp family uses one common subadditive table.
 
## Exact replay (Node.js)

Checks 1,022 palettes at moduli 2–10, all 16,365 targets across 11 Mersenne moduli, and the exact marked vertex lift for each extremal target. A BFS on the realized coefficients checks the optimum independently of the cyclic carry proof.

```js
const mod=(x,m)=>(x%m+m)%m;
const pop=x=>x?1+pop(x&(x-1)):0;
function tree(S,m){
 const parents=[-1];
 let x=1;
 for(const s of S)if(s!==1){
  const h=s===0?0:s-m,c=parents.length;
  parents.push(0);
  for(let j=0;j<1-h;j++)parents.push(c);
  x-=h;
 }
 for(let j=0;j<x;j++)parents.push(0);
 const a=Array(parents.length).fill(1);
 for(let i=parents.length-1;i>0;i--)a[parents[i]]-=a[i];
 if(a[0]!==0)throw Error("imbalance");
 const actual=new Set(a.slice(1).map(v=>mod(v,m)));
 if(S.length!==actual.size||S.some(s=>!actual.has(s)))throw Error("palette");
 return {parents,a};
}
let states=0,vertices=0,tests=0;
for(let r=3;r<=13;r++){
 const m=2**r-1,S=Array.from({length:r},(_,i)=>2**i);
 const {parents,a}=tree(S,m);vertices+=parents.length;
 const d=Array(m).fill(-1),Q=[0];d[0]=0;
 for(const u of Q)for(const s of S){
  const v=(u+s)%m;if(d[v]<0){d[v]=d[u]+1;Q.push(v);}
 }
 for(let t=0;t<m;t++){
  if(d[t]!==pop(t))throw Error("distance");states++;
 }
 const w=m-1,b=Array(parents.length).fill(0);
 for(const s of S.slice(1)) b[a.findIndex((x,i)=>i>0&&mod(x,m)===s)]=1;
 const R=b.map(()=>0);
 for(let i=1;i<R.length;i++)R[i]=mod(b[i]-R[parents[i]],m);
 if(mod(R.reduce((u,v)=>u+v,0),m)!==w||b.reduce((u,v)=>u+v,0)!==r-1)throw Error("lift");
}
for(let m=2;m<=10;m++)for(let bits=0;bits<2**(m-1);bits++){
 const S=[1,...Array.from({length:m},(_,i)=>i).filter((i)=>i!==1&&((bits>>(i===0?0:i-1))&1))];
 tree(S,m);tests++;
}
console.log({states,vertices,palettes:tests});
```
