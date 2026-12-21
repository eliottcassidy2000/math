# Three fixed witnesses can leave a guarded additive crown

The [four-pin obstruction](https://github.com/eliottcassidy2000/math/blob/9f593b1f09cc536d139cc2b1209e3dccf5b1e72d/research/fermat-gilbreath-original-crown-four-pin-obstruction.md) and the [nine individual prime witnesses](https://github.com/eliottcassidy2000/math/blob/4f52cf997e891d3d6e7ded6097557e40fb7eab72/research/gilbreath-original-nine-crown-all-actual-fixed-phase-complete.md) do not decide whether any three named anchors extend. The following result uses those exact witnesses and keeps phase 271 modulo 2310.

## Exact local classification

All 84 three-edge pin sets are forests in the row/column graph, hence have three potential components. Fix one gauge and let the other two vary by integer multiples of 2310. With (A_i) the base roots, root (i) is (A_i+2310(t_a-t_b)) where (a,b) are its two endpoint components. Positivity is the system (t_b-t_a\le (A_i-271)/2310). All bounds are integral, so negative-cycle detection is exact for integer feasibility, not a relaxation.

Eleven pin sets fail positivity. For 40 more, the first empty local prime fiber is 13 (31 sets), 17 (4), 19 (3), 31 (1), or 37 (1). The remaining **33** pass **every** individual prime test and separate integer positivity. Indeed every unpinned cell in these 33 has nonzero gauge coefficient, so each of its eleven required sites rules out at most one line of size p modulo p. Six unpinned cells cannot cover the p-by-p phase image when p>66. The finite replay checks below that threshold; divisibility by old wheel primes is already handled. The original pins are prime, with the usual exemption when a retained prime equals the test prime. Only **five** of the 33 have bounded joint positivity region: masks 98, 140, 161, 266, 273. The other 28 are unbounded; unbounded does not imply that every CRT class enters the region.

## Three unconditional guarded shapes and a conditional prime lift

Pin every root on the middle column (mask 146), final column (292), or bottom row (448). These are exactly the three full-shore pin sets surviving the local classification. Each of the other two parallel shores now has its own independent translation u and three fixed base roots inherited from the pinned shore. Across that shore there are 33 places required to be prime, and 15 skipped positions not already covered by the wheel. The translation must satisfy u=0 mod 2310.

The following are the **sharp largest added guard primes** for each pair of translated shores, in their natural index order:

| Fixed pins | First translated shore | Second translated shore |
| --- | ---: | ---: |
| Middle column | 53 | 47 |
| Final column | 59 | 53 |
| Bottom row | 53 | 53 |

An added guard at p is a residue u mod p that misses all 33 retained places and covers the corresponding subset of 15 skipped places. Union-DP over one residue per prime proves the ceiling sharp and provides actual guard residues. Since p>33 cannot obstruct admissibility even before arithmetic progression selection, and the computation chooses safe residues at the smaller primes, CRT fixes a single admissible 33-form progression separately on each shore. Their residues may differ at the same prime because the two gauges are independent. This makes all intended omitted points composite for large positive u. Under Dickson's conjecture, each translated shore has infinitely many positions on its own progression; choosing these independently gives actual additive nine-crowns with any one of the three pin sets fixed. There is no unconditional prime completion here.

The distinction is useful: the underlying additive tensor splits into two one-parameter searches **when an entire shore is pinned**, whereas Fermat's four-pin result requires one remaining parameter to satisfy opposing height bounds. The other 30 locally surviving masks do not inherit this guarded splitting.

## Exact replay

Variables (d[a][b]) are upper bounds on (t_b-t_a). Guard masks use the order of three translated cells, then increasing skipped offset.

```js
const census=(()=>{const X=[127405557782851n,308138266721941n,3116248935301n,48770735955751n,224845326361n,342251757811n,1192487514181n,5091332003248531n,2420506051n];
const T=["3263453436","3263615436","3263633436","3245453436","3245615436","3245633436","3623453436","3623615436","3623633436"];
const W=T.map(w=>{let x=0;return [0,...Array.from(w,d=>x+=2*+d)]});
const mod=(a,p)=>(a%p+p)%p, id=Array.from({length:9},(_,i)=>i);
const primes=Array.from({length:500},(_,i)=>i+13).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
const killed={}, surviving=[];
for(let mask=0;mask<512;mask++){
 const I=id.filter(i=>mask>>i&1);
 if(I.length!==3)continue;
 const v=Array(6).fill(null),g=Array(6).fill(-1);
 let c=-1;
 for(let j=0;j<6;j++)if(v[j]===null){
  v[j]=j<3?271n:0n;g[j]=++c;
  for(let z=0;z<6;z++)for(const i of I){
   let a=i/3|0,b=3+i%3;
   if(g[a]===c&&v[b]===null){v[b]=X[i]-v[a];g[b]=c;}
   if(g[b]===c&&v[a]===null){v[a]=X[i]-v[b];g[a]=c;}
  }
 }
 const A=id.map(i=>v[i/3|0]+v[3+i%3]), B=id.map(i=>[g[i/3|0],g[3+i%3]]);
 const d=Array.from({length:3},(_,a)=>Array.from({length:3},(_,b)=>a===b?0n:null));
 for(const i of id){const [a,b]=B[i];if(mod(A[i],2310n)!==271n)throw Error();const z=(A[i]-271n)/2310n;if(d[a][b]===null||d[a][b]>z)d[a][b]=z;}
 for(let k=0;k<3;k++)for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(d[i][k]!==null&&d[k][j]!==null){const t=d[i][k]+d[k][j];if(d[i][j]===null||d[i][j]>t)d[i][j]=t;}
 if(d.some((r,i)=>r[i]<0)){killed.negative=(killed.negative??0)+1;continue;}
 const local=[];
 let bad=false;
 for(const p of primes){
  const f=W.map((w,i)=>{const a=Number(mod(A[i],BigInt(p)));const allowed=Array(p).fill(1);for(let t=0;t<p;t++)if(w.some(o=>(a+2310*t+o)%p===0))allowed[t]=0;return allowed;});
  let n=0;
  for(let x=0;x<p;x++)for(let y=0;y<p;y++){const r=[0,x,y];if(id.every(i=>f[i][mod(r[B[i][0]]-r[B[i][1]],p)]))n++;}
  if(!n){killed[p]=(killed[p]??0)+1;bad=true;break;}
  if(p<=37)local.push([p,n]);
  if(p>100)break;
 }
 if(!bad)surviving.push({mask,local,constants:id.filter(i=>!I.includes(i)&&B[i][0]===B[i][1]).map(i=>[i,A[i].toString()]),d:d.map(r=>r.map(t=>t?.toString()??null))});
}
return {killed,surviving};})();
const {killed,surviving}=census;
if(JSON.stringify(killed)!=='{"13":31,"17":4,"19":3,"31":1,"37":1,"negative":11}' ||
 surviving.length!==33 || surviving.some(s=>s.constants.length) ||
 surviving.filter(s=>s.d.flat().every(x=>x!==null)).map(s=>s.mask).join()!=="98,140,161,266,273")throw Error("pin census");

// Success rows: [pin mask, translated shore index, sharp ceiling, [prime,residue,mask]...].
const expected=[[146,0,53,[[13,9,8720],[23,0,16386],[29,5,2056],[31,12,64],[37,1,1024],[41,31,129],[43,24,32],[47,2,256],[53,48,4100]]],[146,2,47,[[13,8,33],[19,0,1028],[23,0,16386],[29,5,2056],[31,2,8193],[37,15,256],[41,8,80],[43,3,4608],[47,8,128]]],[292,0,59,[[13,0,16898],[17,12,768],[19,16,8],[23,17,4100],[31,10,1536],[37,0,64],[41,0,1],[47,0,2048],[53,38,8224],[59,17,144]]],[292,1,53,[[13,0,16898],[17,0,4096],[19,0,128],[23,4,16400],[31,5,8194],[37,13,257],[41,17,68],[43,35,40],[47,0,2048],[53,17,1024]]],[448,0,53,[[13,0,16432],[17,0,4224],[23,0,516],[29,20,1042],[31,26,64],[37,15,8192],[41,9,1],[43,8,2048],[47,14,8],[53,42,256]]],[448,1,53,[[13,0,16432],[17,0,4224],[23,0,516],[31,8,1152],[37,26,72],[41,1,8192],[43,36,16642],[47,44,1],[53,5,2048]]]];
const X=[127405557782851n,308138266721941n,3116248935301n,48770735955751n,224845326361n,342251757811n,1192487514181n,5091332003248531n,2420506051n];
const T=["3263453436","3263615436","3263633436","3245453436","3245615436","3245633436","3623453436","3623615436","3623633436"];
const W=T.map(w=>{let x=0;return [0,...Array.from(w,d=>x+=2*+d)]});
const P=[13,17,19,23,29,31,37,41,43,47,53,59];
for(const [m,h,ceiling,cert] of expected){
 const row=m===448, base=m===146?1:2;
 const i=(a,b)=>row?3*a+b:3*b+a;
 const A=[0,1,2].map(j=>X[i(base,j)]);
 const R=[0,1,2].flatMap(j=>W[i(h,j)].map(w=>A[j]+BigInt(w)));
 const H=[0,1,2].flatMap(j=>Array.from({length:40},(_,k)=>2*k)
  .filter(w=>[3,5,7,11].every(p=>(w+271)%p)&&!W[i(h,j)].includes(w)).map(w=>A[j]+BigInt(w)));
 if(new Set(R).size!==33||H.length!==15)throw Error("strip");
 const actions=p=>{
  const q=BigInt(p), out=new Map();
  for(let r=0;r<p;r++)if(R.every(a=>(a+BigInt(r))%q!==0n))
   out.set(r,H.reduce((b,a,k)=>b|((a+BigInt(r))%q===0n?1<<k:0),0));
  if(!out.size)throw Error("local");
  return out;
 };
 let S=new Set([0]),end;
 for(const p of P){
  const B=[...new Set(actions(p).values())], N=new Set();
  for(const x of S)for(const b of B)N.add(x|b);
  S=N;if(S.has(32767)){end=p;break;}
 }
 if(end!==ceiling||cert.reduce((b,[p,r,v])=>{
  if(actions(p).get(r)!==v)throw Error("guard");return b|v;
 },0)!==32767)throw Error("ceiling");
}
```

## Complete guard-count / ceiling tradeoff

[The independent seven-guard lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/9b424f4ada4713b93e93b3910ef4d2d71ddf8944/concepts/marked-path-jet-comparison/gilbreath-three-pin-shores-seven-guards.md) closes the infinite-prime end of the frontier. The complete intermediate thresholds are below: a budget is an *upper bound* on the number of distinct chosen primes. Each ceiling concerns one translated shore independently, not the number of primes shared between both shores.

| Pin mask | Translated shore (one-based) | At most 7 | At most 8 | At most 9 | At most 10 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 146 | 1 | 137 | 97 | 53 | 53 |
| 146 | 3 | 109 | 67 | 47 | 47 |
| 292 | 1 | 4111 | 103 | 79 | 59 |
| 292 | 2 | 193 | 97 | 73 | 53 |
| 448 | 1 | 179 | 59 | 53 | 53 |
| 448 | 2 | 163 | 107 | 53 | 53 |

In particular, the expensive 4111 guard is not intrinsic to that strip: allowing one more prime drops the ceiling to 103. In place of the Boolean union-DP, keep the minimum cost for each of the 32768 masks, charge one for a nonzero action, and update from the *previous* prime layer only:

```js
let D=new Uint8Array(32768);D.fill(255);D[0]=0;
for(const p of primesFrom13To4111){
  // Same actions(p) as the replay above, built from the required and skipped sites.
  const E=D.slice();
  for(const a of new Set(actions(p).values()))if(a)
    for(let b=0;b<D.length;b++)if(D[b]+1<E[a|b])E[a|b]=D[b]+1;
  if(E[32767]<D[32767])console.log(p,E[32767]);
  D=E;
  if(D[32767]===7)break;
}
```
