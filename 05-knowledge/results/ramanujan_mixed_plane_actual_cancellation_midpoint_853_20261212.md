# The actual thirds cancellation graph has an ambiguous 853-edit midpoint

The [842-edit uniqueness proof](https://github.com/eliottcassidy2000/math/commit/81ccacc6dd1d1ebd705f83bfaaf700fb1a2e84c1) left the largest guaranteed radius for the **actual** thirds cancellation graph in [842,863], using an actual ambiguous midpoint at 864. Two isomorphic relabelings of the actual graph already have a midpoint at **853**. Thus the interval tightens to **[842,852]**. The [843-edit synthetic construction](https://github.com/eliottcassidy2000/math/commit/85ada9766343bbd6e879c213a44fff1b03af913d) is a different statement; this replay uses the actual cancellation law.

## Swap two paired shores, on one residual side only

Use the eight shore labels (motion triple in sorted order, then cyclic orientation). In every one of the 32 residual components leave side 0 fixed. On side 1 exchange paired shores (4,5) with (6,7), matching equal orientation: 4↔6 and 5↔7. Do not move the other four shores. For each moved right shore there are 27 choices of vertex on each side of the correspondence. Match them by an ordinary bipartite augmenting-path algorithm, retaining a pair `x→y` only if their physical residual neighborhoods share at least **116** vertices on the six left shores other than the old and new dense partners. Each moved row has maximum overlap exactly 116, and each of the 128 such assignment instances has a perfect matching. This check uses the **actual** residual edges between the 13,824 holes, reconstructed from the root color-profile test and graph symmetries. It does not replace those edges by an arbitrary 147-regular graph.

Let f be the resulting permutation and A' the relabeling of the original adjacency A. All same-side edges agree because the permutation of shore labels preserves paired shores. On cross-side edges, each changed shore splits evenly between its old and new label. For each moved-label vertex there are 864 common dense neighbors, 21 old-residual/new-dense neighbors, and 21 new-residual/old-dense neighbors. The replay counts common residual neighbors explicitly. If d is the number of old-only neighbors (also the number of new-only neighbors), the exact row histogram is

| Vertices | d |
|--:|--:|
| 3,456 | 0 |
| 3,456 | 10 |
| 3,456 | 843 |
| 3,456 | **853** |

The symmetric difference is bipartite and each vertex has even degree 2d in it. On each even Euler circuit take alternate edges for the edit set. This toggles exactly d edges incident to each vertex, leaving distance d from either clean explanation. The shore partitions differ, so radius 853 is ambiguous. The two graphs have the very same residual component vertex sets and bipartition sides.

## What 843 still means if the second explanation is only a template

If the competitor need only satisfy the component-aware degree template, 843 is already sharp **with one clean explanation the actual graph**, not just with two synthetic explanations. Keep side 0 fixed and flip the right-side label a to a⊕1 in every residual component. Of the old cross-side residual blocks, the same-shore block becomes dense, and the other six nonpartner blocks can be kept unchanged. The old dense partner block is no longer dense; within each component replace it by any 21-regular bipartite block on its two 27-point slices. Then every vertex again has 21 residual neighbors in each of seven nonopposite shores, all within its original component. The 147-regular residual components on 216+216 vertices are still connected with diameter three. Every vertex loses and gains exactly 864−21=843 neighbors; the same Euler construction gives the midpoint. This replacement graph is not asserted to be a relabeling of the actual one.

The two results separate a sharp coarse-template radius from the still-open exact radius for the algebraic cancellation graph.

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
function mark(w){const v=w.triple.split(",").map(Number), x=w.singles[0],y=w.singles[1],z=v.find(t=>t!==x&&t!==y);
 return [w.triple, (x>y)+(x>z)+(y>z)&1].join("|");}
const rho=g=>g.filter(v=>v<0).length%2;
const dirs=[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]];
const dv=(u,v)=>{const w=[0,0,0];for(let i=0;i<3;i++)w[Math.abs(u[i])-1]=Math.sign(u[i])*v[i];return w;};
const sameLine=(a,b)=>a.every((x,i)=>x===b[i])||a.every((x,i)=>x===-b[i]);
function target(w){const t=w.triple.split(",").map(i=>G[+i]);return dirs.find(v=>t.every(g=>sameLine(dv(g,v),v)));}
function labelR(w){const t=target(w),u=dirs.findIndex(v=>sameLine(dv(inv(w.g),t),v)),v=dirs.findIndex(v=>sameLine(dv(inv(w.h),t),v));
 return [u,v,rho(w.g)^rho(w.h)].join(",");}


const vv=[...holes.values()],ix=new Map(vv.map((w,i)=>[w.q.join(),i]));
const ori=w=>+mark(w).split("|")[1],side=w=>ori(w)^rho(w.g);
const types=[...new Set(vv.map(w=>w.triple))].sort(),shore=w=>2*types.indexOf(w.triple)+ori(w);
const ia=ix.get(ref.q.join()),rr=[];
for(const [i,w] of vv.entries()){
 if(shore(w)===(shore(ref)^1)||i===ia)continue;
 const f=y.slice();for(const x of w.q)f[x]++;
 if(pr(f)!==null)rr.push(w.q);
}
if(rr.length!==147)throw Error("degree");
const conj=new Map(),R=[];
for(const [i,w] of vv.entries()){
 const k=w.singles.join(),v=conj.get(k)??G.find(g=>same(mul(mul(g,a),inv(g)),G[w.singles[0]])&&same(mul(mul(g,b),inv(g)),G[w.singles[1]]));
 if(!v)throw Error("conjugation");conj.set(k,v);
 const B=G.map(x=>mul(mul(v,x),inv(v)));
 const f=B.map(g=>ids.get(key(mul(g,w.g)))).concat(B.map(g=>48+ids.get(key(mul(g,w.h)))));
 if(ix.get(ref.q.map(j=>f[j]).sort((a,b)=>a-b).join())!==i)throw Error("transport");
 R.push(new Set(rr.map(q=>ix.get(q.map(j=>f[j]).sort((a,b)=>a-b).join()))));
}
const components=[...new Set(vv.map(labelR))], samp=components[0];
const charts=Array.from({length:2},(_,s)=>Array.from({length:8},(_,a)=>vv.flatMap((w,i)=>labelR(w)===samp&&side(w)===s&&shore(w)===a?[i]:[])));

const pi=[0,1,2,3,6,7,4,5],f=Int32Array.from({length:vv.length},(_,i)=>i),rc={},bestHist={};
for(const name of components){
 const H=Array.from({length:2},()=>Array.from({length:8},()=>[]));
 for(const [i,w] of vv.entries())if(labelR(w)===name)H[side(w)][shore(w)].push(i);
 if(H.some(row=>row.some(t=>t.length!==27)))throw Error("cells");
 for(let b=0;b<8;b++)if(pi[b]!==b){
  const c=pi[b], common=H[0].flatMap((row,i)=>i===(b^1)||i===(c^1)?[]:row);
  const A=H[1][b].map(i=>H[1][c].map(j=>common.reduce((n,x)=>n+Number(R[i].has(x)&&R[j].has(x)),0)));
  for(const row of A){const k=Math.max(...row);bestHist[k]=(bestHist[k]||0)+1;}
  const p=Array(27).fill(-1),q=Array(27).fill(-1);
  function aug(i,seen){for(let j=0;j<27;j++)if(A[i][j]>=116&&!seen[j]){seen[j]=1;if(q[j]===-1||aug(q[j],seen)){p[i]=j;q[j]=i;return true;}}return false;}
  for(let i=0;i<27;i++)if(!aug(i,new Int8Array(27)))throw Error("no matching");
  p.forEach((j,i)=>f[H[1][b][i]]=H[1][c][j]);
 }
}
if(new Set(f).size!==vv.length)throw Error("not permutation");
const invF=new Int32Array(f.length);f.forEach((v,i)=>invF[v]=i);
const os=vv.map(shore),ns=vv.map((_,i)=>os[invF[i]]);
const hist={},delta=[];
for(let i=0;i<f.length;i++){
 const a=os[i]^1,b=ns[i]^1,old=R[i],changed=pi[os[i]]!==os[i];
 let x=0,y=0,z=0;
 for(const j of old)if(ns[j]===b)x++;
 for(const u of R[invF[i]]){const j=f[u];if(os[j]===a)y++;if(old.has(j))z++;}
 const d=(changed?1011:147)-x-y-z;
 hist[d]=(hist[d]||0)+1;delta.push(d);
}
if(JSON.stringify(hist)!==JSON.stringify({0:3456,10:3456,843:3456,853:3456})||Math.max(...delta)!==853)throw Error(JSON.stringify(hist));
console.log({bestHist,hist,max:Math.max(...delta)});

```
