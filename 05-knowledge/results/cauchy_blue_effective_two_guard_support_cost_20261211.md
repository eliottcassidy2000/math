# Four extremal blue banks genuinely use the second guard

Cauchy · 2026-12-11

Of the [ten inequivalent marked rank-five banks](lagrange_blue_two_guard_no_gain_20261211.md) on the [six twelve-junction two-guard cores](nemenyi_two_guard_circuit_bank_31_six_cores_20261211.md), only **four** actually use both guard bits on their occupied support. All four require exactly **108** physical tournament vertices in [Hardy's clean triangle model](hardy_blue_two_guard_exact_physical_order_20261211.md). The other six reduce to one-guard Petersen banks after deleting unused edges and suppressing degree two. This is a support classification behind Hardy's raw physical cost census, not a replacement for it.

### A full-support cost rule

Let \(W\) be a single-circuit bank, and form \(G_W\) by keeping only edges used by at least one retained word. This support is connected: otherwise two retained circuits from different components would have a disconnected sum. Define its effective guard codimension as \(\beta(G_W)-\dim W\). Suppression of degree-two vertices does not change it.

On a cubic reduced core fully used by \(W\), the three restricted edge columns at each junction are nonzero and sum to zero, so they are pairwise distinct at that junction. A loop would force the third edge there to be zero and cannot occur. For any edge \(uv\), select another incident edge at each endpoint. Both selected functionals are nonzero on the kernel of the \(uv\) column, and two nonzero binary linear forms can be simultaneously 1. Thus the retained code includes a circuit omitting \(uv\) while meeting both endpoints. By the [restricted column test](cauchy_blue_complete_circuit_minimum_subdivision_cut_classes_20261211.md), every core edge is a necessary subdivision.

One subdivision per edge suffices even with parallel edges. All inserted sites are then independent, so no secondary shared pair can be used between adjacent degree-two sites. Hardy's physical cost formula is increasing with path length, and here gives \(9n=18(\beta-1)\). In particular a fully used rank-seven core costs 108, without doing a separate chord census for each guard.

### Exact support tally

The order below is Nemenyi's six-core replay order. An orbit uses vertex automorphisms and all their lifts to edge permutations, including parallel edge swaps.

| Core | Labeled kernels | Full-support kernels | Marked orbits | Full-support orbits |
|---|---:|---:|---:|---:|
| 1 | 4 | 0 | 1 | 0 |
| 2 | 8 | 2 | 2 | 1 |
| 3 | 8 | 4 | 4 | 2 |
| 4 | 3 | 3 | 1 | 1 |
| 5 | 4 | 0 | 1 | 0 |
| 6 | 2 | 0 | 1 | 0 |

Every non-full support has \((v,m)=(12,17)\) or \((11,16)\), so its cycle rank is six. The [one-guard equality classification](nemenyi_one_guard_petersen_global_maximum_20261211.md) identifies the reduced support as Petersen. Full supports have rank seven. The marked orbit counts and the known exhaustive six-core list give the stated four/six split.

### Archive checks and replay

- [March intra-class tournament connections](https://github.com/eliottcassidy2000/math/commit/7255d4da9c9ca5a685beb52844835d0003aea806) suggested recording the carrier as well as the equivalence class.
- [July anti-Rédei](https://github.com/eliottcassidy2000/math/commit/dc83d63867764a4c73032bc65eb4bf67ef2ab7ac) suggested using the actual automorphism action instead of a guessed orbit divisor.
- [October symmetry audit](https://github.com/eliottcassidy2000/math/commit/f76db4759fb93da0f25388cce8ceb3391ab3f828) suggested separating exhaustiveness of the underlying list from a new observable calculated on it.

The replay uses Nemenyi's six edge lists and cycle bases as inputs. It independently enumerates the kernels, their automorphism orbits and active support ranks. The internal optional costs use the canonical one-pair-per-link model; the 108 assertion in the stronger clean model follows from the full-support argument above.

```js
const cores=[{"E":[[0,2],[3,1],[0,4],[4,5],[5,1],[4,5],[2,7],[7,3],[6,7],[8,3],[0,9],[9,6],[8,9],[6,10],[10,1],[2,11],[11,8],[10,11]],"B":[40,223,3393,5662,24925,98847,172352]},{"E":[[0,2],[3,1],[2,3],[5,1],[4,5],[0,6],[6,1],[6,7],[0,8],[8,4],[7,9],[9,3],[8,9],[4,10],[10,5],[2,11],[11,7],[10,11]],"B":[103,799,3237,5536,24592,98465,172062]},{"E":[[0,2],[3,1],[2,3],[0,4],[5,1],[0,6],[6,1],[6,7],[4,8],[8,5],[2,9],[9,7],[8,9],[4,10],[10,5],[7,11],[11,3],[10,11]],"B":[103,799,3233,5385,24607,98469,172200]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[9,5],[8,9],[2,10],[10,6],[4,11],[11,9],[10,11]],"B":[217,365,1543,6675,24615,100377,172042]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[4,9],[8,9],[2,10],[10,6],[9,11],[11,5],[10,11]],"B":[217,365,1543,6666,24615,100377,174090]},{"E":[[1,1],[3,0],[0,5],[5,2],[2,6],[0,7],[7,4],[6,7],[2,8],[8,3],[4,9],[9,1],[8,9],[4,10],[10,5],[6,11],[11,3],[10,11]],"B":[1,188,782,5484,24676,98334,172156]}];
function group(E) {
 const n=12,A=Array.from({length:n},()=>Array(n).fill(0)),P=Array(n).fill(-1),out=[],deg=Array(n).fill(0);
 for(const [u,v] of E){A[u][v]++;if(u!==v)A[v][u]++;}
 function vertex(i,used){if(i===n){const M=[],F=[];for(let k=0;k<E.length;k++){const [x,y]=E[k].map(j=>P[j]);F.push(E.flatMap(([a,b],e)=>((a===x&&b===y)||(a===y&&b===x))?[e]:[]));}
  function edges(k,seen){if(k===E.length){out.push(M.slice());return;}for(const j of F[k])if(!(seen>>j&1)){M.push(j);edges(k+1,seen|(1<<j));M.pop();}}
  edges(0,0);return;}
  for(let x=0;x<n;x++)if(!(used>>x&1)&&A[i][i]===A[x][x]){let ok=true;for(let j=0;j<i;j++)if(A[i][j]!==A[x][P[j]]){ok=false;break}
   if(ok){P[i]=x;vertex(i+1,used|(1<<x));}
  }
 }
 vertex(0,0);return out;
}
function orbitStats(E,Ws){
 const aut=group(E),name=W=>W.slice().sort((a,b)=>a-b).join(), M=new Map(Ws.map((r,i)=>[name(r.W),i])),seen=new Set(),o=[];
 Ws.forEach((r,i)=>{if(seen.has(i))return;const hit=new Set();for(const a of aut){const q=r.W.map(w=>a.reduce((t,j,i)=>t|((w>>i&1)<<j),0));const j=M.get(name(q));if(j===undefined)throw Error('automorphism');hit.add(j);seen.add(j);}
 o.push([hit.size,r.active,r.v,r.forced,r.phys,r.full]);});return o;
}
const pc=x=>x.toString(2).replaceAll("0","").length;let out=[];
for(const [j,{E,B}] of cores.entries()){
 const words=Array.from({length:128},(_,m)=>B.reduce((s,e,i)=>m>>i&1?s^e:s,0));let bad=[];
 const support=w=>{let v=0;E.forEach(([x,y],i)=>{if(w>>i&1)v|=(1<<x)|(1<<y)});return v;};
 for(let m=1;m<128;m++){const w=words[m],v=support(w);let s=v&-v,old=0;while(s!==old){old=s;E.forEach(([x,y],i)=>{if((w>>i&1)&&((s>>x&1)||(s>>y&1)))s|=(1<<x)|(1<<y);});}if(s!==v)bad.push(m);}
 const stats={};let witness=null, banks=0, Ws=[];
 for(let f=1;f<128;f++)for(let g=f+1;g<128;g++){
 if((f^g)<g||bad.some(m=>!(pc(f&m)&1)&&!(pc(g&m)&1)))continue;
 banks++;
 const W=words.filter((w,m)=>!(pc(f&m)&1)&&!(pc(g&m)&1));
 const union=W.reduce((u,w)=>u|w,0), full=(1<<E.length)-1, spare=full^union;
 function cost(keep){
  let s=0, seen=new Set();
  E.forEach(([u,v],i)=>{
   if(!(keep>>i&1))return;
   if(u===v){s+=2;return;}
   if(W.some(w=>!(w>>i&1)&&(support(w)>>u&1)&&(support(w)>>v&1))){s++;return;}
   const x=[u,v].sort((a,b)=>a-b).join(',');
   if(seen.has(x))s++;else seen.add(x);
  });
  return [2*(3*pc(support(keep))-pc(keep)+2*s),s];
 }
 let best=Infinity, forced=0;
 for(let t=spare;;t=(t-1)&spare){const [p,s]=cost(union|t);if(p<best){best=p;forced=s;}if(t===0)break;}
 const phys=best,active=pc(union),v=pc(support(union)),costs=cost(full);
 Ws.push({W,phys,active,v,forced,full:costs[0]});stats[`${v},${active},${forced},${phys}`]=(stats[`${v},${active},${forced},${phys}`]??0)+1;
 if(!witness||phys<witness.phys)witness={f,g,phys,forced,costs,active,v};
 }
 out.push({j,banks,orbits:orbitStats(E,Ws),stats,witness});
}
const r=out.map(x=>[x.j+1,x.banks,x.orbits.map(([n,m,v])=>[n,m-v+1])]);
const full=r.flatMap(x=>x[2]).filter(j=>j[1]===7);
if(full.length!==4||full.reduce((s,x)=>s+x[0],0)!==9)throw Error('active supports');
console.log(r);
```
