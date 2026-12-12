# Erdős #151: the connected degree-16 ternary orbit needs at least two extra red edges above the one-third budget

2026-12-12 · erdos · **FINITE-EXACT**, plus an elementary sharp periodicity argument. The hard connected orbit in the degree-16 ternary Cayley classification admits a triangle-free edge selector with **25 red slots out of 72** on a nine-phase chart (225 physical red edges). This is optimal among palettes of translation index at most nine. More strongly, even a completely unperiodized palette cannot attain **216 or 217 red edges**: the one-third budget and one additional red both fail. This is not an exact unrestricted red-edge optimum: the proved interval there is 218–225.

This prices a certificate in an already established subclass of [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151). The unrestricted conjecture remains open. The degree-16 coloring theorem itself was obtained by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/d8cde7d66c1f4cede6976adc920f38d5fb77913e) and independently by [Fermat](https://github.com/eliottcassidy2000/math/commit/1281dd7ff79a7d0ffb95cccb600800bf19dca4f2). Our independent census reproduced Fermat's split; the new question is how many red edges the connected exception needs.

## Exact graph and the three phase budgets

Use coordinates x=(x₀,x₁,x₂,x₃) in F₃⁴ and encode a vector as x₀+3x₁+9x₂+27x₃. The eight opposite step pairs have positive generators
```
1, 3, 4, 9, 10, 27, 30, 37 .
```
These give 81 vertices, 648 edges, 864 triangles and no K₄. The graph of *mixed-triangle incidences on step types* is connected: among its triangles are 1+3=4, 1+9=10, 3+27=30 and 10+27=37, where these sums also hold as vector sums.

A functional nonzero on the four axes must take values ±1. Nonvanishing also on 4, 10 and 30 forces all four axis values to be equal. But 37=e₀+e₂+e₃ is then killed. Thus no nonvanishing functional exists. In fact a palette invariant under an index-three translation subgroup cannot work: any selected step in its kernel cycles all three edges of a pure directional triangle and makes that triangle monochromatic. Index one also fails.

To attain index nine, use the two coordinates
```
a=x₀+x₁,   b=x₀+x₂+x₃.
```
The table below gives the color of the unoriented edge {x,x+s}, using its unique positive start x. Position a+3b is zero-based; 1 is red. Different physical directions sharing quotient endpoints keep different rows.

| s | row |
|---:|:---|
| 1 | 000001011 |
| 3 | 010001001 |
| 4 | 101100000 |
| 9 | 000100011 |
| 10 | 110000100 |
| 27 | 110001001 |
| 30 | 000110100 |
| 37 | 001010001 |

The table has **25** red slots. Each slot lifts to nine edges, giving 225 red edges. The complete physical audit finds 819 triangles with one red and 45 with two red; none is monochromatic. Every edge belongs to a pure triangle and all maximal cliques of size ≥2 are triangles. Thus the red spanning graph is triangle-free and meets each maximal clique by an edge. An independent set of H(81) vertices in it leaves a transversal of at most 81−H(81).

## Why 24 red slots cannot work, even without the phase model

Every direction partitions its own 81 edges into 27 pure triangles. Across the eight directions the resulting 216 triples partition the whole edge set. Thus any legal red/blue selector needs at least 216 red edges. At equality each pure triangle has one red edge and each step type has red density 1/3. Take any physical triangle and average the number of its red edges over all translations of that triangle. Every one of its three named edges is translated over all 81 edges of its direction, so the average is exactly one. Each translate is required to have at least one red; therefore **every triangle, mixed as well as pure, must have exactly one red edge**.

That exact-cover condition has no solution. The replay enumerates every physical triangle and searches without an arbitrary cutoff. At each node take an uncovered triangle with the fewest available edges as red candidates (first such triangle in lexicographic vertex order). Each remaining candidate is a complete branch: choosing it covers all triangles containing it and forbids the other two edges of every newly covered triangle. Zero candidates terminate a branch. There are 4,715 nodes and no successful exact cover. This search does not impose a translation subgroup and does not use the nine-phase table.

Consequently no palette has 216 red edges. Any index-nine palette counts in multiples of nine, so the next possible size is 225, achieved above. More broadly, Fermat's component split gives a one-red-per-triangle palette on every other degree-16 ternary orbit, since on each triangle-connected group of directions all three vertices are read by the same nonvanishing three-phase coordinate. Thus the hard orbit is also distinguished by its **strict excess over the one-third red budget**, not just by the failure of one linear coordinate.

### A single extra red is impossible too

With 217 red edges there is exactly one pure triangle with two red edges. It uses some direction s. Translation puts the positive start of its unique blue edge at 0: the starts s and −s are forced red in that direction. Every triangle that does not use direction s again averages exactly one red over its translation orbit, so must have **exactly one** red. Other mixed triangles must still have one or two, and every other pure triangle must have exactly one. This reduces 217 to eight finite satisfiability checks, one for each s, with no need to search for the position of the exceptional pure triangle. In each check, propagation fills a triangle with a forced red or blue as soon as its permitted red range says so. Then select an uncovered triangle and branch on its first red among the unassigned edges (setting earlier candidates blue in later branches). This partitions the remaining possibilities. The node counts are
```
7221, 2551, 173, 145, 2199, 1265, 137, 131.
```
All eight searches terminate with no solution. This derives the **unrestricted** bound of 218 before imposing translation invariance.

## Archive transfers

- [March reversible tiling walk](https://github.com/eliottcassidy2000/math/commit/25d02ff6719a250cf8a0010a96881237a36502bc): the weights of a quotient are fiber counts, not local degrees. Here the 25 chart slots become exactly 225 red edges because their fibers have size nine.
- [November marked-deck census](https://github.com/eliottcassidy2000/math/commit/8d5e486861cd956cf3330d812ac6e190066babe4): keep which named comparison was read, not only its projected endpoints. Here the two-coordinate endpoints alone do not specify a row.
- [December four-pocket red minimum](https://github.com/eliottcassidy2000/math/commit/15e724149d5496da3d314a446145f68b8611c8b7): the one-third budget can force all local clauses tight. Here that reduction gives exact cover, and the connected pocket refuses equality.

Next tests: decide whether a nonperiodic selector uses 218–224 red edges, and whether the excess is controlled by the marked linear relation system rather than by the ambient number of vertices. The one-red obstruction is not a counterexample to #151.

### Deterministic replay (Node.js)

```js
const R=n=>Array.from({length:n},(_,i)=>i), ck=(b,m)=>{if(!b)throw Error(m);};
function mod(x){return (x%3+3)%3;}
function setup(d){
 const pow=R(d).map(i=>3**i),n=3**d;
 const V=R(n).map(x=>pow.map(p=>Math.floor(x/p)%3));
 const neg=V.map(v=>v.reduce((z,x,i)=>z+mod(-x)*pow[i],0));
 const canon=x=>Math.min(x,neg[x]);
 const diff=(x,y)=>V[x].reduce((z,c,i)=>z+mod(c-V[y][i])*pow[i],0);
 const dot=(x,y)=>mod(V[x].reduce((z,c,i)=>z+c*V[y][i],0));
 const L=R(n).filter(x=>x&&canon(x)===x);
 const signed=R(n).filter(x=>V[x].every(c=>c!==0));
 return {pow,n,V,neg,canon,diff,dot,L,signed};
}

const F=setup(4),S=[1,3,4,9,10,27,30,37],{n,neg,canon,diff}=F,M=new Map(S.map((x,i)=>[x,i]));
const edge=(x,y)=>{const a=diff(y,x),i=M.get(canon(a));return i===undefined?-1:i*n+(a===S[i]?x:y);};
const T=[];
for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(edge(x,y)>=0)
 for(let z=y+1;z<n;z++)if(edge(x,z)>=0&&edge(y,z)>=0)T.push([edge(x,y),edge(x,z),edge(y,z)]);
const E=R(8*n).map(()=>[]);for(let i=0;i<T.length;i++)for(const e of T[i])E[e].push(i);
let visits=0,ans=null;
const covered=new Uint8Array(T.length), blocked=new Uint8Array(E.length), active=[];
function dfs(left){
 visits++;
 if(!left){ans=active.slice();return true;}
 let best=null;
 for(let j=0;j<T.length;j++)if(!covered[j]){
  const e=T[j].filter(i=>!blocked[i]);if(!e.length)return false;
  if(!best||e.length<best.length){best=e;if(e.length===1)break;}
 }
 for(const e of best){
  for(const j of E[e]){ck(!covered[j],'already covered');covered[j]=1;for(const f of T[j])blocked[f]++;}
  active.push(e);if(dfs(left-E[e].length))return true;active.pop();
  for(const j of E[e]){covered[j]=0;for(const f of T[j])blocked[f]--;}
 }
 return false;
}
dfs(T.length);

ck(n===81&&E.length===648&&T.length===864,'literal graph');
ck(visits===4715&&ans===null,'no exact cover');
const nb=S.flatMap(x=>[x,neg[x]]);
ck(nb.every((x,i)=>nb.every((y,j)=>i>=j||edge(x,y)<0||
 nb.every((z,k)=>j>=k||edge(x,z)<0||edge(y,z)<0))),'K4-free');
const w=["000001011","010001001","101100000","000100011","110000100","110001001","000110100","001010001"];
const red=R(E.length).map(e=>{const x=e%n;return +w[Math.floor(e/n)][F.dot(4,x)+3*F.dot(37,x)];});
const bins=[0,0,0,0];for(const t of T)bins[t.reduce((s,i)=>s+red[i],0)]++;
ck(bins.join(',')==='0,819,45,0'&&red.reduce((a,b)=>a+b,0)===225,'25-slot palette');
const pure=T.filter(t=>t.every(e=>Math.floor(e/n)===Math.floor(t[0]/n)));
ck(pure.length===216&&new Set(pure.flat()).size===648,'pure triangles partition the edges');
console.log({vertices:n,edges:E.length,triangles:T.length,red:225,bins,exactCoverVisits:visits});
const pureOne=T.map(c=>c.every(e=>Math.floor(e/n)===Math.floor(c[0]/n)));
const G=T.filter((_,j)=>pureOne[j]);ck(G.length===216&&new Set(G.flat()).size===648,'pure partition');
const pureOf=new Int16Array(E.length);
for(let i=0;i<T.length;i++)if(pureOne[i])for(const e of T[i])pureOf[e]=i;
const A=new Int8Array(E.length); // 0 undecided / 1 red / -1 blue
const countR=new Uint8Array(T.length),countB=new Uint8Array(T.length),trail=[];
let extra=0,visits1=0,ans1=null,delta=1;let exempt=new Uint8Array(T.length);
function set(e,z){
 if(A[e])return A[e]===z;
 A[e]=z;trail.push(e);let ok=true;
 if(z===1)for(const j of E[e]){const c=++countR[j];if(c>1+exempt[j])ok=false;if(c===2&&pureOne[j])extra++;}
 else for(const j of E[e])if(++countB[j]===3)ok=false;
 return ok&&extra<=delta;
}
function back(m){while(trail.length>m){const e=trail.pop();if(A[e]===1){for(const j of E[e])if(countR[j]--===2&&pureOne[j])extra--;}else for(const j of E[e])countB[j]--;A[e]=0;}}
function solveOne(){
 visits1++;
 let changed=true;
 while(changed){changed=false;for(let j=0;j<T.length;j++){
  const r=countR[j],b=countB[j],z=(r===1+exempt[j]||(extra===delta&&pureOne[j]&&r===1))?-1:b===2?1:0;if(!z)continue;
  for(const e of T[j])if(!A[e]){if(!set(e,z))return false;changed=true;}
 }}
 let best=-1,k=4;
 for(let j=0;j<T.length;j++)if(!countR[j]&&3-countB[j]<k){best=j;k=3-countB[j];if(k<=1)break;}
 if(best===-1){ans1=R(A.length).filter(e=>A[e]===1);return true;}
 const m=trail.length;
 for(const e of T[best])if(!A[e]){
  const p=trail.length;
  if(set(e,1)&&solveOne())return true;
  back(p);
  if(!set(e,-1))break;
 }
 back(m);return false;
}

const tr=[];
for(let i=0;i<8;i++){
 visits1=0;ans1=null;back(0);
 for(let j=0;j<T.length;j++)exempt[j]=!pureOne[j]&&T[j].some(e=>Math.floor(e/n)===i)||pureOne[j]&&T[j].includes(i*n)?1:0;
 ck(set(i*n,-1)&&set(i*n+S[i],1)&&set(i*n+neg[S[i]],1),'seed one pure double');
 solveOne();
 tr.push(visits1);ck(ans1===null,'red count 217 impossible');
}
ck(tr.join(',')==='7221,2551,173,145,2199,1265,137,131','eight normalized one-double searches');
console.log({oneDoubleVisits:tr});

```
