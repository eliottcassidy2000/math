# Global packing density of the 16-site quartic unit is exactly 1/21

The literal quartic unit with support ±{35,36,54,59,65,72,76,79} admits **12 disjoint translates per period 252**. This is denser than the [7-per-159 short-period optimum](https://github.com/eliottcassidy2000/math/blob/42d8d4dd90d353e6ef1fdc9b2339e75654b88e2b/research/gilbreath-quartic-unit-packing-period-159-optimal-through-245.md), which remains optimal on its stated range. The global upper bound is **1/21**, for arbitrary packings, even aperiodic. In fact any finite sequence of N centers of span L satisfies **21(N−1)≤L+78**.

## Witness and finite-state upper bound

Take center residues
```
 0, 12, 51, 78, 105, 132, 171, 183, 198, 210, 225, 237  (mod 252).
```
Their 192 occupied residues are distinct, so adjacent periods do not collide.

To price every possible spacing, let B be the nonzero positive differences of support sites, with maximum 158. The smallest legal positive center gap is two. At a current center, keep the distances to earlier centers through age 156 (and age zero for the current one). Older centers cannot constrain the next gap. Each simultaneous allowable set of those ages is a state: its pairwise differences avoid B. There are **373,311** states. For a putative next gap g, require g+a outside B for each stored age a; shift the ages by g, discard those beyond 156, and add the new age zero. Gaps beyond 159 have the same reset destination as 159 and lower reward, so no extra transition need be checked.

Give the edge reward 21−g. The exact replay finds integer potentials f in [0,78] satisfying f(next)−f(current)≥21−g for every legal edge. It verifies the inequalities independently after queue propagation; an edge with negative f(current)+21−g automatically passes. Summing along any sequence telescopes and proves the stated finite bound. Thus no long period, or nonperiodic choice, can beat 1/21 in limiting density.

## Where equality can recur

The graph of tight inequalities has 382,053 edges. Repeatedly discard states with no remaining incoming or outgoing tight edge. The remaining graph has 62 states and 64 edges. Its cyclic strongly connected components are exactly **five directed 12-cycles**. In particular every maximum-density periodic packing is one of those cycles (possibly repeated), and its minimal period is 252. Transient edges between cycles cannot form an extra periodic pattern. Zero-density deviations are not ruled out for aperiodic packings.

This is a packing capacity result for the named quartic support. It does not require the occupied/vacant signs at those sites to match a particular rounded board.

## Exact JavaScript replay

```js
const support=[35,36,54,59,65,72,76,79].flatMap(x=>[x,-x]);
const centers=[0,12,51,78,105,132,171,183,198,210,225,237];
if(new Set(centers.flatMap(c=>support.map(s=>(c+s+252)%252))).size!==192)throw Error("packing");
const bad=[...new Set(support.flatMap(x=>support.map(y=>x-y)).filter(x=>x>0))];
const H=Math.max(...bad),keep=H-2,mask=(1n<<BigInt(keep+1))-1n,B=bad.reduce((v,d)=>v|(1n<<BigInt(d)),0n);
const small=Array.from({length:keep},(_,i)=>i+1).filter(j=>!(B>>BigInt(j)&1n));
const U=[],I=new Map(),S=new Set(bad);
function rec(a,x){I.set(x,U.length);U.push(x);for(let j=0;j<a.length;j++){const k=a[j];rec(a.slice(j+1).filter(v=>!S.has(v-k)),x|(1n<<BigInt(k)));}}
rec(small,1n);
const N=U.length,d=new Int32Array(N),Q=new Int32Array(N+1),inq=new Uint8Array(N).fill(1);
if(N!==373311||!S.has(1)||S.has(2))throw Error("state count");
for(let j=0;j<N;j++)Q[j]=j;
let head=0,tail=N,steps=0,max=0;
const gaps=Array.from({length:H+1},(_,i)=>i+1).filter(i=>!S.has(i)).map(x=>[x,BigInt(x),B>>BigInt(x)]);
while(head!==tail){
 const i=Q[head];head=(head+1)%(N+1);inq[i]=0;
 if(++steps>1000000)throw Error("queue bound");
 for(const [g,s,ban] of gaps){const to=d[i]+21-g;if(to<=0)break;if(U[i]&ban)continue;
  const j=I.get(((U[i]<<s)&mask)|1n);if(j===undefined)throw Error("state transition");
  if(d[j]>=to)continue;d[j]=to;max=Math.max(max,to);
  if(!inq[j]){inq[j]=1;Q[tail]=j;tail=(tail+1)%(N+1);}
 }
}
if(steps!==597209||max!==78)throw Error("potential");
// Recheck all nontrivial inequalities and retain just the tight edges.
const F=new Int32Array(N+1),TO=[],G=[],RG=Array.from({length:N},()=>[]);
for(let i=0;i<N;i++){
 F[i]=TO.length;
 for(const [g,s,ban] of gaps){if(d[i]+21-g<0)break;if(U[i]&ban)continue;
  const j=I.get(((U[i]<<s)&mask)|1n);
  if(j===undefined||d[j]<d[i]+21-g)throw Error("inequality");
  if(d[j]===d[i]+21-g){TO.push(j);G.push(g);RG[j].push(i);}
 }
}
F[N]=TO.length;
if(TO.length!==382053)throw Error("tight edge count");
const peel=[],alive=new Uint8Array(N).fill(1),ind=RG.map(z=>z.length),oud=Array.from({length:N},(_,i)=>F[i+1]-F[i]);
for(let i=0;i<N;i++)if(!ind[i]||!oud[i]){peel.push(i);alive[i]=0;}
for(let k=0;k<peel.length;k++){
 const i=peel[k];
 for(let u=F[i];u<F[i+1];u++){const j=TO[u];if(--ind[j]===0&&alive[j]){peel.push(j);alive[j]=0;}}
 for(const j of RG[i])if(--oud[j]===0&&alive[j]){peel.push(j);alive[j]=0;}
}
const vs=Array.from(alive.keys()).filter(i=>alive[i]),stack=[],vis=new Set();
if(vs.length!==62)throw Error("core size");
function dfs(i){if(vis.has(i))return;vis.add(i);for(let u=F[i];u<F[i+1];u++)if(alive[TO[u]])dfs(TO[u]);stack.push(i);}
for(const i of vs)dfs(i);
vis.clear();const components=[];
function rev(i,C){if(vis.has(i))return;vis.add(i);C.push(i);for(const j of RG[i])if(alive[j])rev(j,C);}
while(stack.length){const i=stack.pop();if(vis.has(i))continue;const C=[];rev(i,C);components.push(C);}
const hs=components.map(C=>{
 const S=new Set(C);let count=0,sum=0;
 for(const i of C)for(let j=F[i];j<F[i+1];j++)if(S.has(TO[j])){count++;sum+=G[j];}
 return `${C.length}/${count}/${sum}`;
}).sort();
if(String(hs)!=="1/0/0,1/0/0,12/12/252,12/12/252,12/12/252,12/12/252,12/12/252")throw Error("critical graph");
```
