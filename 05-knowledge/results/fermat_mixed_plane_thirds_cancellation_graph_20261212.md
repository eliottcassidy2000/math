# The cancellation graph of the thirds has diameter two, with 41-vertex tolerance

**Exact finite calculation in the generic mixed-plane chart**, not in the separate 150-point Hafner chart or its 525-point ancestor. Take the [13,824 mass-two thirds holes](fermat_mixed_plane_mass_two_thirds_and_two_plane_repair_20261212.md) as vertices. Distinct holes y,z are adjacent when y+z has an integral nonnegative filling in the generic 5,760-plane chart. The graph is vertex-transitive and **1,875-regular**, hence has 12,960,000 edges. Of each vertex's neighbors, **1,470 are disjoint in point support** and 126 use a different signed A₂ triple. No two equal holes cancel because the dilation factor is three.

Every pair has at least 42 common neighbors, with equality for both adjacent and nonadjacent pairs. Thus the graph has diameter exactly two and retains diameter at most two after *any* 41 vertex deletions. The deletion bound for diameter two is sharp: delete the 42 common neighbors of a nonadjacent pair that attains the minimum. This is a fault-tolerant two-step compatibility graph, not a claim that any nonadjacent pair can itself be filled.

| Relation to a fixed vertex | Number of common neighbors : multiplicity |
|---|---|
| Adjacent | 42:1827, 136:12, 142:12, 148:3, 1728:21 |
| Nonadjacent and distinct | 42:10080, 134:24, 136:36, 140:24, 142:36, 143:30, 148:9, 158:3, 1728:1680, 1833:8, 1840:6, 1847:12 |

## Moving the root exactly

Work with two copies of the group of order 48 of signed coordinate permutations, each split by determinant. A plane couples two edges of the same color r, from the nine reflections and −I; an edge runs from g to rg. For each ordered long-reflection pair a,b such that ab has order three, put c=aba=bab. A hole has gate-A support {I,ba,a,c}g and gate-B support {I,ab,b,c}h for right translates g,h. The 4 signed triples and their six order choices are verified from the ten motions; removing repetitions among the independent right translates gives exactly the full set of 13,824 in the preceding theorem.

For a fixed hole y and any candidate z, each of the four shores holds four unit stubs under y+z. Enumerate the 4! matchings on each gate, deleting any absent color edge, and store their integral color profiles. A profile in the intersection is necessary; it is sufficient by pairing the chosen edges of each color, where the multiplicities agree. This does not test or assume arbitrary signed lattice membership; it tests positive integer fillings.

Conjugating motions simultaneously, then translating independently on the right in each gate, preserves the four-chart column set. These operations take the fixed vertex to any prescribed hole. Therefore one root search proves regularity and accounts for every edge; no all-pairs matching search is required. For each root neighbor, explicitly construct one such automorphism taking the root to it. Applying these automorphisms to the root neighbor set adds exactly one visit to each destination for each common neighbor. In the replay, the 288 distinct four-point supports per gate are separately indexed, so the second-neighbor counts are ordinary matrix-address counts. A nonneighbor achieving 42 has point IDs [0,8,29,45,48,70,77,86] in the replay indexing, against root [0,8,24,40,48,64,72,80].

## Positive multiplicities of a cancellation

The number of integral plane multisets filling y+z is not just the number of common color profiles: a profile may have different edge multisets in a gate, and there can be multiple same-color pairings. To count exactly, deduplicate the two gate edge multisets separately; for each compatible pair count the integer transportation multisets independently by color. This partitions the actual plane multisets by their two edge projections, so it introduces no repeats. The filling count histogram for the 1,875 partners of one hole is
\[
2:128,\ 3:46,\ 4:12,\ 8:966,\ 10:6,\ 12:84,\ 15:12,\ 18:370,\ 19:40,\
20:11,\ 21:142,\ 22:4,\ 26:42,\ 36:7,\ 38:4,\ 44:1.
\]
The unique 44-fill partner is simultaneous central reversal in both gates. Its point support is disjoint from the root. Already the four disjoint −I edges in each gate can be bijected in 4! ways. That supplies an explicit cancellation mechanism without any shared point, unlike the shared-edge cancellation in the Hafner model. The other 20 fills there use a different color profile.

These are finite, marked semigroup statistics. The result does not assert that the analogous graph on halves, on larger supports, or on exceptional reductions has these parameters.

## Replay (plain JavaScript)

```js
const P=[[0,1,2],[1,0,2],[0,2,1],[2,1,0],[1,2,0],[2,0,1]];
const perm=(p,mask)=>p.map((v,i)=>(v+1)*((mask>>i&1)?-1:1));
const G=P.flatMap(p=>Array.from({length:8},(_,s)=>perm(p,s)));
const key=g=>g.join(","), ids=new Map(G.map((g,i)=>[key(g),i]));
const mul=(g,h)=>h.map(v=>Math.sign(v)*g[Math.abs(v)-1]);
const det=g=>g.reduce((d,v,i)=>{for(let j=0;j<i;j++)if(Math.abs(g[j])>Math.abs(v))d=-d;return d*Math.sign(v);},1);
const e=G[0],a=[2,1,3],b=[1,3,2],c=[3,2,1],ab=mul(a,b),ba=mul(b,a);
const refl=G.filter(g=>det(g)===-1&&key(mul(g,g))===key(e)&&((g.reduce((z,v,i)=>z+(Math.abs(v)===i+1?Math.sign(v):0),0)===1)||key(g)==="-1,-2,-3"));
const ev=G.filter(g=>det(g)===1);const odd=G.filter(g=>det(g)===-1);
const support=[e,ba,a,c,e,ab,b,c].map((g,i)=>ids.get(key(g))+(i>=4?48:0));const y=Array.from({length:96},(_,i)=>+support.includes(i));
const A=[];for(let ri=0;ri<refl.length;ri++){const r=refl[ri];
 for(const g of ev)for(const h of ev)A.push({ri,r,g,h,idx:[ids.get(key(g)),ids.get(key(mul(r,g))),48+ids.get(key(h)),48+ids.get(key(mul(r,h)))]});
}
const face=A.filter(v=>v.idx.every(i=>y[i]));
const inv=g=>G.find(h=>key(mul(g,h))===key(e));
const invs=G.map(inv),table=G.map((u,i)=>G.map(v=>ids.get(key(mul(v,invs[i])))));
const rel=(u,v)=>table[ids.get(key(u))][ids.get(key(v))];
const allowed=new Set(refl.map(r=>ids.get(key(r))));
const pr=(x)=>{const A=x.slice(0,48),B=x.slice(48);
 function f(d){
   const l=[],r=[];for(let i=0;i<48;i++)for(let j=0;j<d[i];j++)(det(G[i])===1?l:r).push(G[i]);
   const S=new Set;
   function rec(j, _r, w){if(j===l.length){S.add(w.sort((a,b)=>a-b).join(","));return;}
     for(let k=0;k<_r.length;k++){const i=rel(l[j],_r[k]);if(allowed.has(i))rec(j+1,_r.filter((_,k2)=>k!==k2),[...w,i]);}
   }rec(0,r,[]);return S;
 }
 const s=f(A),t=f(B);return [...s].find(x=>t.has(x))??null;
};

function H(r,s,g,h){const t=mul(mul(r,s),r);return [e,mul(s,r),r,t].map(x=>ids.get(key(mul(x,g)))).concat([e,mul(r,s),s,t].map(x=>48+ids.get(key(mul(x,h))))).sort((x,y)=>x-y);}
const holes=new Map;const same=(a,b)=>key(a)===key(b);
for(const r of refl)for(const s of refl){if(same(r,s)||!same(mul(mul(r,s),r),mul(mul(s,r),s)))continue;
 const triple=[r,s,mul(mul(r,s),r)].map(x=>ids.get(key(x))).sort((a,b)=>a-b).join(",");
 for(const g of G)for(const h of G){const q=H(r,s,g,h);if(!holes.has(q.join(",")))holes.set(q.join(","),{q,triple,singles:[r,s].map(x=>ids.get(key(x))),g,h});}
}
const ref=holes.get(support.slice().sort((x,y)=>x-y).join(","));
const can=[],no=[];
for(const w of holes.values()){
 const d=y.slice();for(const i of w.q)d[i]++;
 const prof=pr(d);
 const gate=(s,l)=>s.filter(x=>x>=l&&x<l+48);
 const overlap=[0,48].map(l=>gate(w.q,l).filter(x=>y[x]).length);
 const k=[w.triple===ref.triple?1:0,...overlap, w.singles[0]===ref.singles[0]?1:0,w.singles[1]===ref.singles[1]?1:0].join(",");
 (prof===null?no:can).push({w,prof,k});
}
const hist=new Map;for(const a of can)hist.set(a.k,(hist.get(a.k)??0)+1);

const code=q=>{const l=q.filter(z=>z<48).sort((a,b)=>a-b),r=q.filter(z=>z>=48).sort((a,b)=>a-b);
 return [...l,...r.map(z=>z-48)].reduce((v,c)=>64*v+c,0);
};
const present=new Set(can.map(z=>code(z.w.q)));present.add(code(ref.q));
const cachedG=new Map, perms=[];
for(const {w} of can){
 const k=w.singles.join(",");let z=cachedG.get(k);
 if(!z){const u=G.find(t=>same(mul(mul(t,a),inv(t)),G[w.singles[0]])&&same(mul(mul(t,b),inv(t)),G[w.singles[1]]));
  if(!u)throw Error("conjugacy");z=G.map(g=>mul(mul(u,g),inv(u)));cachedG.set(k,z);}
 const f=z.map(g=>ids.get(key(mul(g,w.g)))).concat(z.map(g=>48+ids.get(key(mul(g,w.h)))));
 if(code(ref.q.map(j=>f[j]))!==code(w.q))throw Error("bad automorphism");
 perms.push(f);
}

const enc4=a=>a.slice().sort((x,y)=>x-y).reduce((v,x)=>64*v+x,0);
const sg=[new Map,new Map],lists=[[],[]];
function idAt(j,x){const k=enc4(x);if(!sg[j].has(k)){sg[j].set(k,lists[j].length);lists[j].push(x);}return sg[j].get(k);}
const V=[...holes.values()].map(({q})=>[idAt(0,q.slice(0,4)),idAt(1,q.slice(4))]);
const N=lists[1].length,id=z=>z[0]*N+z[1];
const nbr=can.map(({w:{q}})=>[idAt(0,q.slice(0,4)),idAt(1,q.slice(4))]);
const nbSet=new Set(nbr.map(id)),rootID=id([idAt(0,ref.q.slice(0,4)),idAt(1,ref.q.slice(4))]);
const cn=new Uint16Array(lists[0].length*N);
for(const p of perms){
 const [a,b]=[0,1].map(j=>lists[j].map(q=>sg[j].get(enc4(q.map(x=>p[x])))));
 for(const [i,j] of nbr)cn[a[i]*N+b[j]]++;
}
const adj=[],others=[];for(const v of V){const j=id(v);if(j===rootID)continue;(nbSet.has(j)?adj:others).push(cn[j]);}
const sum=a=>a.reduce((x,y)=>x+y,0);

const ex= [...holes.values()].find(w=>{const j=id([idAt(0,w.q.slice(0,4)),idAt(1,w.q.slice(4))]);return j!==rootID&&!nbSet.has(j)&&cn[j]===42;});
function countHist(ar){const mp=new Map;for(const i of ar)mp.set(i,(mp.get(i)??0)+1);return [...mp].sort((a,b)=>a[0]-b[0]);}function edgeMatch(d){
 const l=[],r=[];for(let j=0;j<48;j++)for(let z=0;z<d[j];z++)(det(G[j])===1?l:r).push(j);
 const out=new Map;
 function rec(j,rv,word){if(j===l.length){const w=word.slice().sort((x,y)=>x[0]-y[0]||x[1]-y[1]);const k=w.flat().join(",");
   out.set(k,w.map(([u,v])=>[rel(G[u],G[v]),48*u+v]).sort((x,y)=>x[0]-y[0]||x[1]-y[1]));return;}
  for(let t=0;t<rv.length;t++)if((t===0||rv[t]!==rv[t-1])&&allowed.has(rel(G[l[j]],G[rv[t]])))rec(j+1,rv.filter((_,k)=>k!==t),[...word,[l[j],rv[t]]]);
 }
 rec(0,r,[]);return [...out.values()];
}
function countFill(d){
 const c=edgeMatch(d.slice(0,48)),b=edgeMatch(d.slice(48));let n=0;
 for(const X of c)for(const Y of b){
  if(X.some((e,i)=>e[0]!==Y[i][0]))continue;
  let acc=1;
  for(let i=0;i<X.length;){let j=i+1;while(j<X.length&&X[i][0]===X[j][0])j++;
   const l=X.slice(i,j).map(z=>z[1]),r=Y.slice(i,j).map(z=>z[1]),m=new Set;
   function rec(s,rv,arr){if(s===l.length){m.add(arr.sort((a,b)=>a-b).join(","));return;}for(let k=0;k<rv.length;k++)if(k===0||rv[k]!==rv[k-1])rec(s+1,rv.filter((_,q)=>q!==k),[...arr,2304*l[s]+rv[k]]);}
   rec(0,r,[]);acc*=m.size;i=j;
  }n+=acc;
 }return n;
}
const fillingHist=new Map;let max=0,maxEx;
for(const w of can){const d=y.slice();for(const i of w.w.q)d[i]++;const count=countFill(d);if(!count)throw Error("missing fill");fillingHist.set(count,(fillingHist.get(count)??0)+1);
 if(count>max){max=count;maxEx=w;}}

if(holes.size!==13824||can.length!==1875||present.size!==1876)throw Error("size");
if(can.filter(x=>x.w.q.every(i=>!y[i])).length!==1470||can.filter(x=>x.w.triple!==ref.triple).length!==126)throw Error("support");
if(cn[rootID]!==1875||Math.min(...adj)!==42||Math.min(...others)!==42)throw Error("common neighbors");
if(JSON.stringify(countHist(adj))!=="[[42,1827],[136,12],[142,12],[148,3],[1728,21]]")throw Error("adj histogram");
if(JSON.stringify(countHist(others))!=="[[42,10080],[134,24],[136,36],[140,24],[142,36],[143,30],[148,9],[158,3],[1728,1680],[1833,8],[1840,6],[1847,12]]")throw Error("nonadj histogram");
if(max!==44||fillingHist.get(44)!==1||maxEx.w.g.join(",")!=="-1,-2,-3"||maxEx.w.h.join(",")!=="-1,-2,-3")throw Error("antipode");
console.log({adjacent:countHist(adj),nonadjacent:countHist(others),fills:[...fillingHist].sort((a,b)=>a[0]-b[0]),extremal:ex.q});
```
