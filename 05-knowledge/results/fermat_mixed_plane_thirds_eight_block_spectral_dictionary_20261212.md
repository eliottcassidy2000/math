# Eight orientation blocks and 32 sparse components in the thirds cancellation graph

**Exact in the generic mixed-plane chart.** The [cancellation graph on 13,824 threefold holes](fermat_mixed_plane_thirds_cancellation_graph_20261212.md) has a canonical coarse geometry. Its adjacency matrix is the sum of four disjoint complete bipartite graphs K_{1728,1728} and a 147-regular graph. The latter consists of **32 connected bipartite components of size 432**, all isomorphic, each with diameter three. The eight complete-pair shores are not those components; each sparse component meets each shore in 54 vertices.

## A tetrahedral mark recovered from the unmarked matrix

A hole has a signed A₂ triple of motions and an ordered pair (a,b) of the two duplicated colors. Mark it by the triple and the cyclic orientation of (a,b,c=aba); there are four triples and two orientations, 1,728 holes per block. The paired block reverses the orientation and keeps the triple. For a hole of type (a,b), its color alternatives in the two gates are (2a,b+c) and (2b,a+c). If a second hole reverses the orientation, its ordered pair is (b,a), (a,c), or (c,b). In every case one can choose matchings in both holes so that the *combined* color profiles coincide between the gates:
- (b,a): take both double-color choices.
- (a,c): match the total 2a+b+c on both sides.
- (c,b): match the total a+2b+c on both sides.

The two original matchings can be added even if their vertices overlap, since degree demands add. This proves the entire 1,728-neighbor block analytically. In each of the other seven blocks there are exactly 21 neighbors, verified by the canonical-root match-and-couple replay. Simultaneous conjugation and independent right translations act transitively and preserve the partition and partner involution, so this root count gives all rows.

Write M for the full adjacency matrix and P for the 8×8 permutation matrix exchanging the four paired blocks. Its quotient on block-constant vectors is 21J+1707P. The quotient eigenvalues are **1875 (multiplicity 1), 1707 (3), and −1707 (4)**. The complete blocks vanish on the orthogonal complement, where the 147-regular remainder has spectral radius at most 147. Thus the sum of the eight outlying eigenspaces is exactly the space of block-constant vectors: equality of two rows of the associated orthogonal projector is precisely membership in the same block. This recovers the blocks without any signed-coordinate labels.

There is also a direct integer reconstruction. Two points of the same block share at least 1,728 neighbors; two in different blocks share at most 189 by adding at most 21+21 cross terms and at most 147 residual neighbors. The previous exact common-neighbor census improves the latter to 158 and gives between-block examples attaining 158. Consequently if at most 392 edges incident with each vertex are toggled, the resulting graph still recovers the partition by threshold 943 on common-neighbor counts: within a block the count is at least 1728−784=944, across blocks at most 158+784=942. The partner of a block is then the block containing the most neighbors of any one of its vertices, since the original 1,728 vs 21 margins dominate those changes. This is a recovery guarantee, not an optimal adversarial threshold.

## What remains after removing the four complete pairs

Let L be the body-diagonal line fixed by the three signed coordinate swaps of a hole. Write the two support squares as right translates by g,h of the standard squares for its ordered duplicated motions. For each translate, the input body diagonal is g⁻¹L or h⁻¹L. The two lines are unambiguous: changing the right translate within the same deletion square multiplies it on the left by a member of the triple's S₃, which fixes L. Also let ρ(g) be the parity of the number of coordinate sign flips; it is a group character and vanishes on the signed swaps. The three marks
\[
(g^{-1}L,\ h^{-1}L,\ \rho(g)+\rho(h)\bmod2)
\]
therefore give 32 well-defined classes.

Every residual edge preserves this triple of marks. The replay checks it on the 147 edges at the canonical root; simultaneous conjugation and independent right translations transport the marks equivariantly, so this suffices globally. The same check gives a bipartition bit: ρ(g) plus the cyclic orientation bit of the motion triple, in the coherent numbering of colors used below. Under all conjugations that numbering reverses the orientation parity either in all four triples together or in none (24 of each in the replay), so the bit changes by a constant under each automorphism used to move the root. Each of the 32 marker classes has 432 vertices, meeting each of the eight orientation blocks in 54; the two bipartition classes have 216 each. These are component sizes, not just a list of invariants: in a 147-regular bipartite graph on shores of size 216, any two vertices on the same shore share at least 2·147−216=78 neighbors. A nonadjacent opposite-shore pair can therefore be joined in three steps. As 147<216, the diameter is exactly three. The explicit residual root distance census (1,147,215,69) agrees.

The residual spectrum therefore has ±147 with multiplicity 32 each (connected regular bipartite components). On the full cancellation graph, +147 has multiplicity 31 and −147 multiplicity 32: the quotient consumes the constant +147 from the residual and changes it to 1875 after the dense edges are restored. The other eigenvalues outside the coarse eight remain strictly inside (−147,147). This exhibits two distinct partitions recovered from one matrix: orientation blocks from the outlying spectrum or common-neighbor threshold, and diagonal-pair components after the large block contributions are removed.

## Exact replay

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
function countHist(ar){const mp=new Map;for(const i of ar)mp.set(i,(mp.get(i)??0)+1);return [...mp].sort((a,b)=>a[0]-b[0]);}
const get=w=>id([idAt(0,w.q.slice(0,4)),idAt(1,w.q.slice(4))]);
const label=w=>[w.triple, w.g.filter(x=>x<0).length%2,w.h.filter(x=>x<0).length%2].join("|");
const bp=new Map, high=[];for(const w of holes.values()){const i=get(w),k=label(w);if(!bp.has(k))bp.set(k,[0,0,0]);bp.get(k)[0]++;bp.get(k)[1]+=nbSet.has(i);
 if(cn[i]>=1728){bp.get(k)[2]++;high.push(w);}}

function mark(w){const v=w.triple.split(",").map(Number), x=w.singles[0],y=w.singles[1],z=v.find(t=>t!==x&&t!==y);
 return [w.triple, (x>y)+(x>z)+(y>z)&1].join("|");}
const blocks=new Map;for(const w of holes.values()){const k=mark(w);if(!blocks.has(k))blocks.set(k,[0,0,0]);const row=blocks.get(k);row[0]++;row[1]+=nbSet.has(get(w));row[2]+=cn[get(w)]>=1728;}

const rholes=can.filter(({w})=>!(w.triple===ref.triple&&mark(w)!==mark(ref)));
const rho=g=>g.filter(v=>v<0).length%2;
const dirs=[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]];
const dv=(u,v)=>{const w=[0,0,0];for(let i=0;i<3;i++)w[Math.abs(u[i])-1]=Math.sign(u[i])*v[i];return w;};
const sameLine=(a,b)=>a.every((x,i)=>x===b[i])||a.every((x,i)=>x===-b[i]);
function target(w){const t=w.triple.split(",").map(i=>G[+i]);return dirs.find(v=>t.every(g=>sameLine(dv(g,v),v)));}
const v0=target(ref), ls=new Map;
for(const {w} of rholes){const t=target(w),x=sameLine(dv(inv(w.g),t),v0),z=sameLine(dv(inv(w.h),t),v0);
 const k=[rho(w.g),rho(w.h),+x,+z].join(",");ls.set(k,(ls.get(k)??0)+1);}

function labelR(w){const t=target(w),u=dirs.findIndex(v=>sameLine(dv(inv(w.g),t),v)),v=dirs.findIndex(v=>sameLine(dv(inv(w.h),t),v));
 return [u,v,rho(w.g)^rho(w.h)].join(",");}
const countsR=new Map,wdb=new Map;
for(const w of holes.values()){const z=labelR(w);countsR.set(z,(countsR.get(z)??0)+1);wdb.set(code(w.q),w);}
const seenR=new Map([[code(ref.q),0]]),Q=[ref];let bip=true;
for(let j=0;j<Q.length;j++){const w=Q[j],pkey=w.singles.join(",");let z=cachedG.get(pkey);
 if(!z){const u=G.find(t=>same(mul(mul(t,a),inv(t)),G[w.singles[0]])&&same(mul(mul(t,b),inv(t)),G[w.singles[1]]));z=G.map(g=>mul(mul(u,g),inv(u)));cachedG.set(pkey,z);}
 const f=z.map(g=>ids.get(key(mul(g,w.g)))).concat(z.map(g=>48+ids.get(key(mul(g,w.h)))));
 const d=seenR.get(code(w.q));
 for(const {w:z} of rholes){const c=code(z.q.map(i=>f[i])),v=wdb.get(c);
  if(!v||labelR(v)!==labelR(ref))throw Error("invariance");
  if(!seenR.has(c)){seenR.set(c,d+1);Q.push(v);}else if(seenR.get(c)%2===d%2)bip=false;}
}
const dist=new Map;for(const d of seenR.values())dist.set(d,(dist.get(d)??0)+1);

const side=new Map;for(const w of Q){const k=mark(w)+"|"+rho(w.g);if(!side.has(k))side.set(k,[0,0]);side.get(k)[seenR.get(code(w.q))%2]++;}
const cells=new Map;for(const w of holes.values()){const k=labelR(w)+"|"+mark(w);cells.set(k,(cells.get(k)??0)+1);}
const phase=new Map;
for(const h of G){
 const a=[];for(const k of new Set([...holes.values()].map(w=>w.triple))){const p=k.split(",").map(i=>ids.get(key(mul(mul(h,G[+i]),inv(h)))));
 a.push(((p[0]>p[1])+(p[0]>p[2])+(p[1]>p[2]))&1);}
 phase.set(a.join(","),(phase.get(a.join(","))??0)+1);
}
if(blocks.size!==8||[...blocks].some(([k,r])=>r[0]!==1728||r[1]!==((k.split("|")[0]===ref.triple&&k!==mark(ref))?1728:21)||r[2]!==(k===mark(ref)?1728:0)))throw Error("quotient");
const orient=w=>+mark(w).split("|")[1],bit=w=>orient(w)^rho(w.g);
if(rholes.length!==147||rholes.some(({w})=>labelR(w)!==labelR(ref)||bit(w)===bit(ref)))throw Error("component marks");
if(phase.size!==2||phase.get("0,0,0,0")!==24||phase.get("1,1,1,1")!==24)throw Error("conjugation");
if(countsR.size!==32||[...countsR.values()].some(n=>n!==432)||[...cells.values()].some(n=>n!==54)||!bip||seenR.size!==432)throw Error("components");
if(JSON.stringify([...dist])!=="[[0,1],[1,147],[2,215],[3,69]]")throw Error("distances");
console.log({blocks:[...blocks],components:countsR.size,dist:[...dist]});
```
