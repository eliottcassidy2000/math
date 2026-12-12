# Erdős #151: four sites suffice for clone stability, and the first eight minimal boundary obstructions

[Kaczynski's equality/NAE boundary theorem](https://github.com/eliottcassidy2000/math/blob/9fd88a88829312d347fb24612c049ebfed515e79/05-knowledge/results/kaczynski_erdos151_clone_stable_boundary_equality_nae_20261212.md) characterizes all-scale independent-clone stability of the universal triangle-free-exterior edge-selector method. [Hadamard](https://github.com/eliottcassidy2000/math/blob/cd7ac4f8458d05bb8742076db31d4f3236215c9f/05-knowledge/results/hadamard_erdos151_clone_stability_forces_monochrome_type_20261212.md) gives a finite construction bound. This improves the local generator size and enumerates the first induced boundaries. It does not decide unrestricted #151.

## Four sites, exactly

The equality closure only needs the three induced patches on four vertices: P4, 2K2, and P3 plus an isolated vertex. Identify all edge bits within each such patch. Then use the same triangle NAE read as before.

Proof. On a triangle-free type U not complete bipartite, select an edge ab and a vertex x isolated from both a,b; their existence follows from the complement having an induced P3. We only need connect the bit of this edge e=ab to that of any other edge f. If e and f meet, their three vertices plus x induce P3+isolate or P4 (x is not the other endpoint, since x misses a and b). If they do not meet, the four endpoints induce 2K2, P4, or C4: triangle-freeness permits at most two cross edges, and two must be a matching. The first two cases already give the equality. In the C4 case, label f=cd with c nonadjacent to x (otherwise xcd would be a triangle), and relabel ab so that ac is a cross edge. The patch on a,b,c,x gives ab=ac via P3+isolate. The patch on a,c,d,x gives ac=cd, via P3+isolate or P4 according as xd is absent or present. Thus all old equalities follow. Conversely these three patches are individually legal triangle-free non-complete-bipartite types, so introduce no extra equalities.

This radius cannot be reduced to three within this local-generator scheme: at most one edge occurs in any qualifying three-site patch. A triangle disjoint from an edge passes the resulting no-equalities NAE test but fails the exact test. The C4 detour is essential: a four-site patch with two disjoint edges can be too symmetric to equate them, but the fifth vertex repairs the comparison in *two* four-site steps.

## Induced-minimal failures through seven vertices

Clone stability is hereditary under induced boundaries by restricting the equalities and the triangle assignments. Exact enumeration gives 3, 4, 1 inclusion-minimal isomorphism types at orders 5, 6, 7 respectively (none earlier). These are edge lists on the indicated full vertex range, so an unlisted label is an isolated vertex.

| Boundary order | Edges | Description |
|---:|---|---|
| 5 | `01 02 04 12 13` | bull (two private leaves at different triangle vertices) |
| 5 | `04 12 13 23` | disjoint triangle and edge |
| 5 | `01 04 12 13 23` | triangle with a length-two tail |
| 6 | `01 03 04 12 14 23` |  |
| 6 | `02 04 05 12 13 15 23 24 34` |  |
| 6 | `01 02 04 05 12 13 15 23 24 34` |  |
| 6 | `03 04 05 12 14 15 23 25 34` |  |
| 7 | `03 04 05 06 12 14 15 16 23 25 26 34 36 45` |  |

The first six-site case is a house with a separate isolated vertex. All failed tests through seven vertices have an equality class containing all three edges of some triangle; none first fails in the residual NAE satisfiability problem. This is a finite observation, not a claim at larger order. In particular the three five-site obstructions do **not** exhaust the forbidden induced list, even through exactly one more scale.

Replay uses lexicographic edge-bit masks, excludes K4, and prefilters any graph containing one of the three failing five-site shapes. After that filter the complete labeled counts (candidates, failures) at 5, 6, 7 are (828,0), (14476,1140), (301147,36060). This prefilter does not affect induced-minimality at larger sizes: if a single-vertex deletion contained a five-site pattern, so would the original candidate. Each deletion is tested. The five-site preliminary is exhaustive as well: the prefilter discards exactly the relabelings of the three explicit patterns, all of which directly collapse a triangle under the displayed rule. For the bull, the two leaves and their incident triangle vertices give a P4 and equate the two pendant edges with the joining triangle edge; each pendant edge also equates to its incident triangle edge toward the third triangle vertex via P3+isolate, with the other pendant vertex serving as the isolate. For a triangle with a tail, use P4 through its tail and either neighboring triangle vertex, and 2K2 between the final tail edge and the opposite triangle edge. For the disjoint triangle and edge, use three 2K2 patches.

```js

function e(n){let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);return E}
const F=new Set();
function pf(p){if(p.length!==5){for(let x=0;x<5;x++)if(!p.includes(x))pf(p.concat(x));return;}
const E=e(5);for(const t of [59,184,185]){const q=E.reduce((s,[a,b],i)=>s|((t>>i&1)<<E.findIndex(([x,y])=>x===Math.min(p[a],p[b])&&y===Math.max(p[a],p[b]))),0);F.add(q);}}
pf([]);
function setup(n){const E=e(n),maps=[[],[],[],[],[],[]];for(let S=0;S<1<<n;S++){let vs=Array.from({length:n},(_,i)=>i).filter(i=>S>>i&1),k=vs.length;if(k<3||k>5)continue;let ar=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)ar.push(E.findIndex(([a,b])=>a===vs[i]&&b===vs[j]));const mask=ar.reduce((s,z)=>s|1<<z,0);maps[k].push({ar,mask,S,vs});}return {E,maps}}
function test(n){const {E,maps:T}=setup(n),EQ=[...Array(16)].map((_,i)=>[]);const Q=e(4);
const allowMask=[];for(let x=0;x<64;x++){const es=Q.filter((_,i)=>x>>i&1),k=es.length,d=Array.from({length:4},(_,j)=>es.filter(e=>e.includes(j)).length);if((k===2)||(k===3&&d.every(z=>z>0)&&Math.max(...d)===2))allowMask[x]=true;}
let valid=0,nonbip=0,bad=[],failQ=0,K4=0;const L=E.length,z=1<<L;
function forbad(m,q){let c=0;for(let j=0;j<q.ar.length;j++)c|=(m>>q.ar[j]&1)<<j;return c;}
for(let m=0;m<z;m++){if(T[4].some(q=>(m&q.mask)===q.mask)){K4++;continue;}
 if(T[5].some(q=>F.has(forbad(m,q)))){failQ++;continue;}valid++;
 const tri=T[3].filter(q=>(m&q.mask)===q.mask);if(!tri.length)continue;nonbip++;const P=E.map((x,i)=>i);function root(i){while(P[i]!==i)i=P[i];return i;}
 for(const q of T[4])if(allowMask[forbad(m,q)]){const es=q.ar.filter(i=>m>>i&1);for(const i of es.slice(1))P[root(i)]=root(es[0]);}
 const req=tri.map(t=>t.ar.reduce((s,i)=>s|1<<root(i),0));const all=req.reduce((x,y)=>x|y,0);
 let pass=false;for(let s=all;;s=(s-1)&all){if(req.every(h=>(h&s)!==0&&(h&s)!==h)){pass=true;break;}if(!s)break;}
 if(!pass){bad.push({m,E:E.filter((_,i)=>m>>i&1),collapse:req.some(x=>!(x&(x-1)))});}
}
return {valid,nonbip,bad,failQ,K4};}


const ans=[5,6,7].map(test);
const expected=[[828,0],[14476,1140],[301147,36060]];
for(let j=0;j<3;j++)
 if(ans[j].valid!==expected[j][0]||ans[j].bad.length!==expected[j][1]||
    ans[j].bad.some(x=>!x.collapse)) throw Error("boundary totals mismatch");
const shapes=[...new Set(F)];
function drop(n,m,v){
 const E=e(n),D=e(n-1);
 return D.reduce((w,[a,b],i)=>{
 a+=+(a>=v); b+=+(b>=v);
 return w|((m>>E.findIndex(([x,y])=>x===a&&y===b)&1)<<i);
 },0);
}
function canonical(n,m,P){
 const E=e(n), map=Array.from({length:n},()=>Array(n).fill(-1));
 E.forEach(([a,b],i)=>{map[a][b]=map[b][a]=i;});
 let v=Infinity;
 for(const p of P){let z=0;for(let j=0;j<E.length;j++)if(m>>j&1)
 z|=1<<map[p[E[j][0]]][p[E[j][1]]];v=Math.min(v,z);}
 return v;
}
for(let n=6;n<=7;n++){
 const previous=new Set(ans[n-6].bad.map(x=>x.m)), all=[];
 function perms(p){if(p.length===n){all.push(p);return;}for(let i=0;i<n;i++)if(!p.includes(i))perms(p.concat(i));}
 perms([]);
 const reps={};for(const x of ans[n-5].bad)
 if(!Array.from({length:n},(_,v)=>drop(n,x.m,v)).some(m=>previous.has(m))){
  let q=canonical(n,x.m,all);reps[q]=(reps[q]??0)+1;
 }
 console.log(n,reps);
 if(JSON.stringify(Object.keys(reps).map(Number))!==JSON.stringify(n===6?[685,6010,6011,7100]:[454524]))throw Error("minimal types mismatch");
}

```
