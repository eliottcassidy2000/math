# Two periodic phases lower the tetrahedral cutoff-eight boundary to 351

For three cutoff-eight marks and r square-zero marks, the exact population slope is 30. At zero target slack, a two-phase period-60 address schedule gives
\[
 B/D \le
 \begin{cases}
 30r+336 & r\text{ odd},\\
 30r+351 & r\text{ even}.
 \end{cases}
\]
This improves the earlier 443 bound that admitted holes in one step-30 progression. The uniform additive constant **351 is optimal among fixed nonnegative short tags and two residue classes modulo 60**, allowing all core-conflicting starts to be omitted. It is not a claim about schedules using more phases or nonperiodic centers. [Fermat's contiguous progression result](https://github.com/eliottcassidy2000/math/blob/a8a3d001b6d356439ae4987bfb08521ec1859e86/05-knowledge/results/fermat_tetrahedral_cutoff_eight_unique_cyclic_code_and_exact_progression_overhead_20261212.md) uses a distinct, stricter chart.

## Explicit construction

Use tags (1,19,50). The 120 pure core addresses of total degree at most seven are distinct. The 20 half-height addresses of degree at most three are injective modulo 60, and their translates by 20 and 35 are disjoint there. Allow the starts in the two classes 20 and 35, omitting the starts 20,80,140,200 and 35,95,155 respectively, since those and only those starts meet the pure core. The surviving starts are 215,260,275,320,…, with alternating gaps 45 and 15. Take the earliest r starts. The largest half-height offset is 150; the largest pure offset is 350. Thus the largest address plus one is 30r+336 for odd r and 30r+351 for even r. The weight blocks are disjoint with these choices exactly as in the general tag packing construction: for long exponent v=B/D, each short exponent is (D/8)v plus its tag, and each square-zero exponent is (D/2)v plus its start. All address offsets are below v.

## Why the boundary search is finite and sharp in this chart

For sorted nonnegative tags a<b<c, both a and b must be strictly positive (otherwise a pure collision). Let s<t be the two residues modulo 60. The two translates must be injective and disjoint modulo 60, since the entire available tail in both classes is used to obtain slope 30. Let K count the distinct nonnegative starts in these two classes whose translates meet the pure core. Beyond the last such start, the r-th available start is the (r+K)-th term of the full periodic list. Hence the eventual largest-over-parities additive constant is exactly
\[
 3c+1+30K+\max(s-30,t-60).
\]
A candidate at most 351 needs 3c−29≤351, so only c≤126 can matter. The replay enumerates this finite range (dynamically cutting it as the best upper bound drops). The sole optimum is (1,19,50) and the two classes (20,35). Its pure-core cutoff is already covered for every r≥1. This proves the uniform constant and its uniqueness in the stated chart, since an eventual obstruction enough for the lower bound applies even to arbitrarily large r.

The same finite test for one residue modulo 30 yields exactly 443 when finite core-conflicting starts are omitted: its objective is 3c+1+s+30(K−1), with unique tags (5,52,58) and residue 28. The improvement to 351 is therefore genuinely from interleaving two phases, not better placement of one progression.

## Replay

```js
function run(){
 const H=[],P=[];
 for(let i=0;i<=7;i++)for(let j=0;i+j<=7;j++)for(let k=0;i+j+k<=7;k++){const v=[i,j,k];P.push(v);if(i+j+k<=3)H.push(v);}
 let tested=0,lattice=0,pure=0,best=443,opts=[],cache=new Map();
 for(let c=3;3*c-29<=best;c++)for(let b=2;b<c;b++)for(let a=1;a<b;a++){
  tested++;const p=[a,b,c],phi=z=>z[0]*a+z[1]*b+z[2]*c,key=[a%60,b%60,c%60].sort((x,y)=>x-y).join();
  const low=H.map(phi);let D=cache.get(key);if(!D){const b=low.map(x=>x%60);
   if(new Set(b).size!==20)D=[];else {const B=new Set(b.flatMap(x=>b.map(y=>(60+x-y)%60)));D=Array.from({length:59},(_,i)=>i+1).filter(i=>!B.has(i));}cache.set(key,D);}
  if(!D.length)continue;lattice++;
  const high=P.map(phi);if(new Set(high).size!==120)continue;pure++;
  const F=Array.from({length:60},()=>new Set());for(const x of high)for(const y of low)if(x>=y)F[(x-y)%60].add(x-y);
  for(const d of D)for(let s=0;s+d<60;s++){
   const t=s+d,C=F[s].size+F[t].size,z=3*c+1+30*C+Math.max(s-30,t-60);
   if(z<best){best=z;opts=[];}if(z===best)opts.push({p,s,t,C,fs:[...F[s]].sort((a,b)=>a-b),ft:[...F[t]].sort((a,b)=>a-b)});
  }
 }
 return {tested,lattice,pure,best,opts,cache:cache.size};
}
const two=run(); if(two.best!==351||two.opts.length!==1) throw Error('two phases');
console.log(two);
const one=(function run(){
 const H=[],P=[];
 for(let i=0;i<=7;i++)for(let j=0;i+j<=7;j++)for(let k=0;i+j+k<=7;k++){const v=[i,j,k];P.push(v);if(i+j+k<=3)H.push(v);}
 let tested=0,lattice=0,pure=0,best=443,opts=[];
 for(let c=3;3*c-29<=best;c++)for(let b=2;b<c;b++)for(let a=1;a<b;a++){
  tested++;const p=[a,b,c],phi=z=>z[0]*a+z[1]*b+z[2]*c;const low=H.map(phi),high=P.map(phi);
  if(new Set(low.map(x=>x%30)).size!==20)continue;lattice++;
  if(new Set(high).size!==120)continue;pure++;
  const forbid=Array.from({length:30},()=>new Set());for(const x of high)for(const y of low)if(x>=y)forbid[(x-y)%30].add(x-y);
  for(let t=0;t<30;t++){const c0=t+30*(forbid[t].size-1)+3*c+1;
  if(c0<best){best=c0;opts=[];}
  if(c0===best)opts.push({p,t,forbidden:[...forbid[t]].sort((x,y)=>x-y)});
  }
 }
 return {tested,lattice,pure,best,opts};
})(); if(one.best!==443||one.opts.length!==1) throw Error('one phase');
console.log(one);
```
