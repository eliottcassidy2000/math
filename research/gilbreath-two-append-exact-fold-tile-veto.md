# Exact fold tiles strengthen the Gilbreath two-append veto

This extends the [capacitated zero-run veto](https://github.com/eliottcassidy2000/math/blob/ce156015df9b294bf48946aa5cc61f43405e3f9c/research/gilbreath-zero-run-capacitated-parity-matching.md) by keeping the exact fold equation over short tiles. It costs linear time in the edge length for each fixed tile width. It does not scan the candidate first gaps or bound the genuine next prime gap.

Let a be the old right edge and write z_0=x, z_(i+1)=|z_i−a_i|. To keep the new ceiling hole-free it is sufficient, for every i, that a_i≤1+Σ_(j≥i+2) z_j, because z_i−z_(i+1)≤a_i. The certificate lower-bounds the sum over all x, so it also works for any locally passing first gap. The locally passing condition protects the last new edge entry, which has no associated old driver.

**Rooted synthetic witness.** Starting with 2,3, append the ten odd half-gaps `(1,1,2,1,4,9,8,1,4,8)`. The right edge becomes `(8,4,1,3,1,1,1,1,1,0)`, which is hole-free and has ceiling 22. The grouped matching budget from depth 2 is **6**, one short of what driver 8 needs. Exact tiles of at most **four orbit values** raise it to **7** and protect every gate. Tiles of at most three do not suffice on this witness. All first half-gaps 0,…,22 pass, and every second half-gap within its resulting ceiling passes. This is a synthetic rooted example; its appended entries are not required to be prime.

## Tile calculation

For a fixed tile of k orbit positions and a starting parity p, the state at each position is an affine function σx+b of the unknown first value x, with σ∈{−1,1}, on each branch interval. Folding against a driver a splits that interval at σ(a−b), with the signs on the two pieces determined by σ. The sum on the interval is affine. Its minimum over inputs of parity p is at one of the two admissible ends. It is enough to consider x up to 2 plus the sum of the tile drivers: beyond their sum all folds take the decreasing branch, and the total grows with x. In particular this uses the true fold equation, not the different hypothesis that adjacent new values always have absolute difference a.

Fix the parity of z_0 and propagate all parities by XOR of the driver parity. For each i, compute the largest sum of tile minima over partitions of z_i,…,z_L into consecutive tiles with at most K positions. The backward recurrence tries the K possible first lengths and adds the already computed remainder. Minimize the resulting bounds over the two initial parities. Disjoint tiles prevent double-counting. The cost is O(L K 2^K) arithmetic operations with no dependence on the old ceiling. Use the maximum with the grouped bound if needed; dominance of tiles over the grouped bound by themselves is not asserted.

## Replay

Append to the zero-run note's helpers `lower, hf, step, exact`:
```js
function tileBound(a,K=7){
 const L=a.length, best=new Array(L+1).fill(Infinity),tiles=new Map();
 function atom(seq,p){
  const k=p+":"+seq.join(","), past=tiles.get(k); if(past!==undefined)return past;
  let win=Infinity;
  function dfs(i,L,U,s,b,S,B){
   if(L>U)return;
   if(i===seq.length){const lo=L+((L^p)&1), hi=U-((U^p)&1);if(lo<=hi)win=Math.min(win,S*(S>=0?lo:hi)+B);return;}
   const a=seq[i],cut=s*(a-b);
   dfs(i+1,s===1?Math.max(L,cut):L,s===-1?Math.min(U,cut):U,s,b-a,S+s,B+b-a);
   dfs(i+1,s===-1?Math.max(L,cut):L,s===1?Math.min(U,cut):U,-s,a-b,S-s,B+a-b);
  }
  dfs(0,0,2+seq.reduce((a,b)=>a+b,0),1,0,1,0);tiles.set(k,win);return win;
 }
 for(let p0=0;p0<2;p0++){
  const p=[p0];for(const x of a)p.push(p.at(-1)^(x&1));let out=new Array(L+2).fill(0);
  for(let i=L;i>=0;i--){for(let k=1;k<=K&&i+k<=L+1;k++)out[i]=Math.max(out[i],atom(a.slice(i,i+k-1),p[i])+out[i+k]);best[i]=Math.min(best[i],out[i]);}
 }
 return best;
}

const gaps=[1,1,2,1,4,9,8,1,4,8];
let a=[];
for(const x of gaps){
 a=step(a,x); if(a.at(-1)>1)throw Error("root");
}
const pass=(a,v)=>a.every((x,i)=>x<=1+(v[i+2]??0));
if(a.join()!=="8,4,1,3,1,1,1,1,1,0"||!hf(a))throw Error("edge");
if(lower(a)[2]!==6||tileBound(a,3)[2]!==6||
   tileBound(a,4)[2]!==7||!pass(a,tileBound(a,4)))throw Error("tile");
for(let x=0;x<=22;x++){
 const z=step(a,x);
 if(z.at(-1)>1||!hf(z))throw Error("renewal");
}
for(let n=0;n<=5;n++)for(let j=0;j<4**n;j++){
 const b=Array.from({length:n},(_,i)=>(j>>(2*i))&3);
 const v=tileBound(b,4),w=tileBound(b,n+1);
 for(let i=0;i<=n;i++)
   if(v[i]>w[i]||w[i]!==exact(b,i))throw Error("suffix");
}
```
The exhaustive replay covers 1,365 small driver words. It tests exact full-width agreement and the four-position lower bound against every suffix. It does not extend the 1,784-append actual-prime certificate.
