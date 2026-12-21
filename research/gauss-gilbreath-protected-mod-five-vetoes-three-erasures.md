# Protected mod-5 checks: sharp budgets for two and three losses

Extends [Hardy's unanchored mod-15 certificate](hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md), [Weil's sharp one-erasure result](weil-gilbreath-seven-panels-sharp-mod-five-erasure-without-residues.md), and [Lagrange's two-loss census](lagrange-gilbreath-seven-panels-mod15-sharp-veto-loss.md). The seven panels have their original width-four half-gap bands and parity; no residue values supplied, including at starts. All mod-3 nondivisibility checks are trusted. Every indexed site has a mod-5 nondivisibility check, but up to e unprotected checks may be lost. Which sites should be protected so all seven apices are still determined?

**Exact answer:** two losses require protecting three sites, with two optimum banks; three losses require protecting seven sites, with 24 optimum banks. These are counts of *protected* sites, not the size of a sparse bank of the only checked sites. Both starts and endpoints are eligible for erasure or protection.

For a bad tape and initial CRT phase, its mandatory loss set is exactly its visited zeros mod 5, since the tape already avoids all zeros mod 3. A protected bank must hit each such set of size at most e. Supersets may be discarded. Across the seven panels the replay finds 47 distinct sets of size at most three, reducing to the following 15 (first five are pairs):
```
8863, 8933
1551289, 1551619
1551371, 1551619
1551887, 1551943
1551887, 1551919
8807, 8839, 8887
8803, 8839, 8887
1551289, 1551593, 1551623
1551371, 1551593, 1551623
1551793, 1551883, 1551943
1551793, 1551883, 1551919
1551793, 1551911, 1551961
1551793, 1551911, 1551967
1551647, 1551871, 1551959
1551383, 1551499, 1551619
```
The counts of bad phase-tape pairs with exactly two and three violations, separately by panel, are:
```
8933 | 9 | 28
8951 | 0 | 0
1446829 | 0 | 0
1446889 | 0 | 0
1446901 | 0 | 0
1552079 | 890 | 5829
1552121 | 734 | 4737
```

For two losses, protect 1551619 and 1551887, the centers of the two disjoint two-edge stars, and either of 8863 and 8933. The three regions are independent, and each star's center is its only optimal one-vertex cover.

For three losses, protect 1551619, 1551887, 1551793, and one site from each of the disjoint menus
```
{8863,8933}, {8839,8887}, {1551593,1551623}, {1551647,1551871,1551959}.
```
To see necessity, the early pair needs one and the two early triples need another. The isolated triple {1551647,1551871,1551959} needs one. In the remaining two regions, the first two-edge star plus the two triples using 1551593 and 1551623 require two choices (take disjoint edges); the second two-edge star plus the four triples involving 1551793 require two more (again take disjoint edges). At equality, spending both reads at the leaves of either star leaves a triple uncovered. Thus each center is forced, and the remaining constraints force exactly the listed menus and 1551793. The count is 2·2·2·3=24.

## Reproduction

The least initial CRT data here are just all pairs of allowed mod-3 residues and all five mod-5 residues. The branch prunes only violated trusted mod-3 tests or more than three mod-5 losses. The incremental fold at a new right edge is unchanged on its left ancestor, so it needs just one diagonal update. Compare the apex to 1: parity of every output is fixed by the bands' shared parities and the actual apex is 0 or 1, so no different cold apex is possible.
```js

const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);

function collect(){
const out=[];
for(const [d,p] of specs){
 let i=P.indexOf(p),S=P.slice(i-d-22,i+1), B=S.slice(1).map((x,j)=>{let y=(x-S[j])/2,b=1+4*Math.floor((y-1)/4);return b+(b%2!==y%2?1:0)});
 const rows=Array.from({length:S.length},()=>new Int32Array(S.length));let best=3,num=0,example=[],path=[],edges=new Map();
 function dfs(l,r,s,k){
 if(l===B.length){if(rows[l][l-1]<2)return;const key=path.filter(Boolean).join(',');edges.set(key,(edges.get(key)??0)+1);return;}
 for(let a=B[l];a<=B[l]+2;a+=2){const u=(r+2*a)%3,v=(s+2*a)%5;let n=k+(v===0);if(!u||n>best)continue;path[l+1]=v?0:S[l+1];let w=rows[l+1],h=rows[l];w[0]=a;for(let j=1;j<=l;j++)w[j]=Math.abs(w[j-1]-h[j-1]);dfs(l+1,u,v,n);}
 }
 for(let r of [1,2])for(let s=0;s<5;s++){path[0]=s?0:S[0];dfs(0,r,s,+(s===0));}
 out.push([p,[...edges]]);}
return out;}
const source=collect();
const E=[...new Set(source.flatMap(([,a])=>a.map(([s])=>s)))].map(x=>x.split(",").map(Number)).sort((a,b)=>a.length-b.length);
const F=E.filter((en,i)=>!E.slice(0,i).some(e=>e.every(v=>en.includes(v))));
function covers(h,k,sol,ans){
 if(!h.length){ans.add(sol.slice().sort((a,b)=>a-b).join());return;}
 if(!k)return;
 for(const v of h[0])covers(h.filter(e=>!e.includes(v)),k-1,[...sol,v],ans);
}
for(const [e,k,n] of [[2,3,2],[3,7,24]]){
 const H=F.filter(a=>a.length<=e),less=new Set(),ok=new Set();
 covers(H,k-1,[],less);covers(H,k,[],ok);
 if(less.size||ok.size!==n)throw Error("cover optimum");
}
console.log(source,F);
```

The [wave-probe erasures](gauss-wave-all-banks-one-bit-and-many-whole-erasures.md) likewise need the location rather than just the count of a missing measurement. The [Selfridge rectangle banks](gauss-selfridge-alias-pool-rectangles-sharp-fault-budget.md) turn bad aliases into support constraints under a different observer. The [tournament-count curvature wheel](gauss-a000568-gilbreath-curvature-wheel-decoder.md) asks for residue *values*, which these certificates do not. No inference about non-fixture panels or consecutive-prime realization is made.
