# Eight orientation blocks: uniqueness through 842 edits per vertex, ambiguity at 864

This strengthens the information-theoretic side of [Fermat’s eight-block decomposition](https://github.com/eliottcassidy2000/math/commit/6353050ca1fa4ee2b5fe8d42ec59ee351fcf869b). It does not improve Fermat’s efficient common-neighbor decoder, which has a proven radius of 392. The new statement is about the *uniqueness* of the partition and its pairing among possible clean explanations of a locally corrupted adjacency matrix.

The graph has eight shores of size m=1728 in four opposite pairs. The complete opposite block contributes m edges at each vertex; the residual has degree r=147, with exactly b=21 neighbors in each nonopposite shore and none in the opposite shore. A local edit budget t counts edge toggles incident to each vertex, allowing both additions and deletions. At t≤842 the shores and their pairing are unique, even if a competing clean explanation is only assumed to have this same degree template. At t=864 there is a midpoint shared by two relabelings of the actual cancellation graph, with different partitions.

## Lower bound: two competing partitions force a two-way split

Suppose clean explanations G and G' are both within t edits per vertex of one observed graph. Then for every vertex the two clean neighborhoods differ by at most 2t, so their intersection has size at least m+r−t.

If the vertex belongs to shore A in G and C in G', let B and D be those shores’ respective partners. Its common neighborhood has size at most |B∩D|+2r. Thus for every nonempty intersection cell (A,C), the partner cell (B,D) has size at least m−r−t. The map on pairs of indices given by taking both partners is an involution, so *every positive overlap cell* has this same bound. At t≤842 it is at least 739, greater than m/3. Hence every row and column of the overlap matrix has at most two nonzero cells.

If the partitions differ, some shore splits into exactly two, one overlap at most m/2=864. Take a vertex in the partner cell, which is nonempty by the same involution argument, so that this small overlap is its |B∩D|. The set B−D lies in at most one new shore and D−B in at most one old shore. Therefore each kind of cross contribution, counting an edge dense in one graph and residual in the other, has size at most b=21. If the cross counts are x and y, the two residual neighborhoods can share at most r−max(x,y), since the cross contributions consume their respective budgets. The full common neighborhood is at most

  |B∩D| + x+y+r−max(x,y) ≤ 864+147+21 = 1032.

But m+r−t≥1033. This contradiction forces the same shores. If only their pairing differs, an affected vertex has disjoint dense neighbor shores, already impossible by the first overlap bound. Hence the pairing is unique too.

The proof uses no spectrum and makes no random-noise assumption. It is phrased in terms of sorting two banks of marked binary adjacency rows: row and column constraints force the hidden overlap chart to be two-sparse before the sharper count is applied.

## Upper bound: a literal second clean explanation

The 147-regular residual graph has 32 independent components, each meeting every shore in 54 vertices. In each component we can simultaneously flip all four orientation pairs while preserving the residual graph on that component. Indeed exchange the two gates, which reverses the ordered pair of duplicated motions and swaps the two input body-diagonal marks. Then use independent right translations to restore the input marks. Choose both translations with even sign-flip parity, which is always possible because multiplying by central −I fixes every projective body diagonal and reverses parity. This restores the component label and leaves each motion triple unchanged. The replay checks those component-preserving block flips on all 13,824 vertices. Gate swap and right translations preserve cancellation directly, because swapping the two matching tests or relabeling each gate by a right translation does not change the set of available motion profiles. They preserve the dense-edge relation as well, hence restrict to residual automorphisms.

Apply these flips in exactly 16 components, and fix the other 16. This permutation preserves the entire residual graph. In each of the eight shores, 864 vertices are flipped and 864 fixed. Relabel the full graph by this permutation. The two clean graphs agree within each of the two status sets (flipped and fixed); across them the old-only and new-only edges each form an 864-regular bipartite graph. In particular there are no red-only or blue-only residual edges. Each difference graph decomposes into perfect matchings by Hall. From the first clean graph, remove 432 old-only matchings and insert 432 new-only matchings. The resulting graph differs at each vertex by exactly 864 toggles from either clean graph. Their orientation partitions differ, so no method can always recover the partition at that radius.

Thus the largest guaranteed local radius lies in **[842,863]**. Narrowing that 21-edit band would require exploiting additional structure of the residual edges; the midpoint construction does not determine whether a closer competing partition exists.

## Replay (JavaScript)

The code builds the mixed-plane supports as in Fermat’s proof and verifies the gate-swap map separately in every residual component.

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

const pack=q=>q.slice().sort((a,b)=>a-b).join(",");
const by=new Map;for(const w of holes.values()){const l=labelR(w);if(!by.has(l))by.set(l,[]);by.get(l).push(w);}
const invPairs=new Map;
for(const [label,W] of by){
 const [i,j,s]=label.split(",").map(Number);
 const k=G.find(x=>!rho(x)&&sameLine(dv(x,dirs[i]),dirs[j]));
 const l=G.find(x=>!rho(x)&&sameLine(dv(x,dirs[j]),dirs[i]));
 if(!k||!l)throw Error("translation");
 const seen=new Set;
 for(const w of W){
  const q=w.q.slice(4).map(x=>ids.get(key(mul(G[x-48],k)))).concat(w.q.slice(0,4).map(x=>48+ids.get(key(mul(G[x],l)))));
  const h=holes.get(pack(q)),m=mark(w),b=mark(h);
  if(!h||labelR(h)!==label||m.split("|")[0]!==b.split("|")[0]||m===b)throw Error("gate swap");
  seen.add(pack(q));
 }
 if(seen.size!==432)throw Error("nonbijection");invPairs.set(label,[k,l]);
}
if(by.size!==32||holes.size!==13824||[...by.values()].some(v=>v.length!==432))throw Error("component size");
console.log({vertices:holes.size,gateSwapMaps:invPairs.size,guaranteedRadius:842,ambiguousRadius:864});

```
