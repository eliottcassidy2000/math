# Exact Rule 30 near-extremal counts with nonzero slack remainder

The [excursion decomposition](https://github.com/eliottcassidy2000/math/blob/1f7034a3f168b50e7ab84359af5488509958263e/research/rule30-near-extremal-gap-count-exact-polynomial-degree.md) determines degree at every budget and leading coefficients at exact multiples of minimum excursion cost. To include budget remainders, cap every run on the four critical edges at three steps. On the state (subset, remaining slack, current critical run length), this gives a finite acyclic skeleton graph: a cost-free cycle would have to be the distinguished four-lap and is forbidden by the cap. Each original path has a unique skeleton formed by removing full critical laps. This yields the rigorous finite interpolation bound below.

Here are three new exact count tables from the first-mark state. For each line c=0,1,2,3, write m=m₀+c+4j with j≥0. Then N_B(m)=A_c+jD_c.

| Cost type and budget B | Longest skeleton H | m₀ | A | D |
|---|---:|---:|---|---|
| gap share, 3 | 59 | 60 | 2244,2367,2510,2575 | 220,229,242,241 |
| elapsed share, 8 | 60 | 64 | 1475,1578,1653,1490 | 127,136,143,122 |
| elapsed share, 13 | 63 | 64 | 5115,4977,5256,5503 | 447,416,436,455 |

These budgets allow at most one full excursion, so a given skeleton contributes either a constant (one critical segment) or a linear count (two segments) on its length class. All listed m₀ are strictly beyond the longest capped skeleton.

## Exact interpolation method

For general B let r=floor(B/d₀) with the corresponding minimum excursion cost, and compute H, the longest capped path reachable from the origin. For m>H, on each residue class the count is a polynomial of degree at most r: every eligible skeleton has entered its stable range, or does not use the critical cycle and is too short. The first r+1 counts after H in each residue class determine the whole tail. Even the largest possible finite onset can therefore be bounded using only a finite acyclic graph.

For the displayed tables, the following compact replay uses the [published graph constructor](https://github.com/eliottcassidy2000/math/blob/94b1e121e31c64be30898672a1bf4557d8753cce/research/rule30-width21-sharp-gap-three-frequency-and-time-share.md), then its integer potential initialized to zero at every vertex. The certificate concerns the free-boundary strip only.

~~~js
const E=fullGapGraph(21);
for(const [W,B,bound,base,A0,S0] of [
 [[-1,-1,3,-1],3,59,60,[2244,2367,2510,2575],[220,229,242,241]],
 [[-2,-3,9,-5],8,60,64,[1475,1578,1653,1490],[127,136,143,122]],
 [[-2,-3,9,-5],13,63,64,[5115,4977,5256,5503],[447,416,436,455]]
]){
 const n=E.length,P=new Int32Array(n);
 for(let k=0;k<n;k++){
  let changed=false;E.forEach((R,i)=>R.forEach((j,g)=>{if(j>=0&&P[j]<P[i]+W[g]){
   P[j]=P[i]+W[g];changed=true;}}));
  if(!changed)break;if(k===n-1)throw Error("positive cycle");
 }
 const C=new Map([[2813,2],[1548,3],[2109,0],[2620,0]]);
 const M=new Map(),live=new Set();
 function dep(a,b,k){
  const key=(a*(B+1)+b)*4+k;
  if(M.has(key))return M.get(key);if(live.has(key))throw Error("skeleton cycle");
  live.add(key);let h=0;
  E[a].forEach((j,g)=>{if(j<0)return;const s=P[j]-P[a]-W[g];if(s>b)return;
   const x=C.get(a)===g?k+1:0;if(x<4)h=Math.max(h,1+dep(j,b-s,x));});
  live.delete(key);M.set(key,h);return h;
 }
 if(dep(0,B,0)!==bound)throw Error("length bound");
 let Q=new Map([[0,1n]]), by=[];
 for(let m=0;m<base+12;m++){
  by.push([...Q.values()].reduce((a,b)=>a+b,0n));const R=new Map();
  for(const [key,c] of Q){
   const v=Math.floor(key/(B+1)), b=key%(B+1);
   E[v].forEach((u,g)=>{if(u<0)return;const a=b+P[u]-P[v]-W[g];if(a>B)return;
    const z=u*(B+1)+a;R.set(z,(R.get(z)??0n)+c);});
  }
  Q=R;
 }
 for(let c=0;c<4;c++)for(let j=0;j<3;j++)
  if(by[base+c+4*j]!==BigInt(A0[c]+j*S0[c]))throw Error("count");
}
~~~
