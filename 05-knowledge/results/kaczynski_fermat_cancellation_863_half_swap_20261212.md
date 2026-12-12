# Actual cancellation-graph ambiguity at radius 863

The [radius-864 complete-component swap](https://github.com/eliottcassidy2000/math/commit/81ccacc6dd1d1ebd705f83bfaaf700fb1a2e84c1) can be improved **in the actual signed-motion cancellation graph**, not just in the class with the same shore degrees. Here two clean relabelings with different orientations admit a common corrupted graph at 863 incident-edge edits per vertex. This is sharp within the half-swap construction below, not among all corruptions.

Use [Fermat's decomposition](https://github.com/eliottcassidy2000/math/commit/6353050ca1fa4ee2b5fe8d42ec59ee351fcf869b): four complete opposite-shore pairs of size 1,728, plus a 147-regular residual graph. The 32 residual components are isomorphic bipartite graphs of size 432. Each component meets every shore in 54 sites, 27 on each side of its bipartition. Fix one bipartition side per component and permute the other to the opposite shores. The finite permutation below is for the reference component. Independent right translations transport it to the other 31 components, preserving the shores and their pairing, with the bipartition labels transported as well.

On the reference component every vertex has exactly **26 old-only and 26 new-only** neighbors under the permutation. Between components there are only dense edges. For each other component, a fixed point trades the moved half of its opposite shore for the moved half of its own shore; a moved point trades the fixed halves. This gives 27 old-only and 27 new-only neighbors per other component. The total is therefore **26+31·27=863** of each color. Every new shore contains half of two original shores, so the partitions differ.

The symmetric difference is 1726-regular. Each of its connected components has equally many old-only and new-only edges, by summing the two equal degrees, so each has even edge count. In each component toggle alternate edges along a closed Euler tour. At every vertex exactly half the incident difference edges are toggled. The resulting graph is at distance 863 from both clean explanations.

## Why one edit is saved, and why not two in this class

Inside one residual component there are 27 dense discrepancies on either side. Let c denote the residual overlap of a vertex with its transported row. Its 147 residual edges include exactly 21 same-shore edges, and these are covered by the opposite description's dense bank: all residual edges cross the fixed-versus-moved cut. The two such counts remove 42 from the one-sided discrepancy, giving 27+147−42−c=132−c.

A moved vertex has only fixed residual neighbors, so c is the intersection size of the old residual neighborhoods of its two opposite-shore mates. The exact spectrum among ordered mate candidates in one component and one matching bipartition side (summing over both sides) is 94 for 5,184 pairs, 100 for 5,184 pairs, and 106 for 1,296 pairs. Hence a moved vertex cannot have local one-sided discrepancy less than 26. Choosing a 106-overlap mate at every moved vertex does not alone solve the metric problem: the fixed vertices must balance their overlap too. The certificate achieves c=106 at every vertex of both sides. Thus 863 is optimal among these componentwise opposite-shore half-swaps; the general lower uniqueness bound of 842 is unchanged.

## Exact replay

The signed permutation and root residual enumeration are the ones used in Fermat's decomposition; the root row is transported by conjugation and right translations. The replay checks the displayed 216-entry permutation, both one-sided distances directly in the induced graph, and the entire candidate overlap spectrum. It does not run an optimizer.


```js
console.log((()=>{
function mark(w){const v=w.triple.split(",").map(Number), x=w.singles[0],y=w.singles[1],z=v.find(t=>t!==x&&t!==y);
 return [w.triple, (x>y)+(x>z)+(y>z)&1].join("|");}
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
const rho=g=>g.filter(v=>v<0).length%2;
const dirs=[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]];
const dv=(u,v)=>{const w=[0,0,0];for(let i=0;i<3;i++)w[Math.abs(u[i])-1]=Math.sign(u[i])*v[i];return w;};
const sameLine=(a,b)=>a.every((x,i)=>x===b[i])||a.every((x,i)=>x===-b[i]);
function target(w){const t=w.triple.split(",").map(i=>G[+i]);return dirs.find(v=>t.every(g=>sameLine(dv(g,v),v)));}
function labelR(w){const t=target(w),u=dirs.findIndex(v=>sameLine(dv(inv(w.g),t),v)),v=dirs.findIndex(v=>sameLine(dv(inv(w.h),t),v));
 return [u,v,rho(w.g)^rho(w.h)].join(",");}


const rholes=can.filter(({w})=>!(w.triple===ref.triple&&mark(w)!==mark(ref))).map(t=>t.w),db=new Map([...holes.values()].map(w=>[w.q.join(),w]));
const W=[...holes.values()].filter(w=>labelR(w)===labelR(ref)),pos=new Map(W.map((w,i)=>[w.q.join(),i]));
const B=W.map(w=>+mark(w).split("|")[1]^rho(w.g)),keyC=W.map(mark);
let cached=new Map();
function row(w){
 const k=w.singles.join(",");let z=cached.get(k);
 if(!z){const t=G.find(t=>key(mul(mul(t,a),inv(t)))===key(G[w.singles[0]])&&key(mul(mul(t,b),inv(t)))===key(G[w.singles[1]]));
  z=G.map(g=>ids.get(key(mul(mul(t,g),inv(t)))));cached.set(k,z);}
 const f=z.map(g=>ids.get(key(mul(G[g],w.g)))).concat(z.map(g=>48+ids.get(key(mul(G[g],w.h)))));
 return rholes.map(q=>pos.get(q.q.map(i=>f[i]).sort((a,b)=>a-b).join()));
}
const R=W.map(row);
if(R.some((r,i)=>r.length!==147||r.some(j=>j===undefined||B[j]===B[i])))throw Error("bad residual");
const N=R.map(r=>new Set(r));
const opp=x=>x.slice(0,-1)+(x.endsWith("0")?"1":"0");

const mate=[147,335,149,153,39,41,159,329,327,64,63,65,225,226,426,67,419,417,194,6,192,294,0,2,13,181,14,287,361,362,366,280,279,34,271,377,403,132,164,168,126,411,174,141,396,115,353,236,109,356,354,121,120,342,269,310,101,315,316,95,257,256,104,381,382,383,387,75,77,203,202,392,295,188,296,289,7,290,12,182,302,388,209,389,211,212,210,87,390,201,53,52,51,47,46,148,339,340,341,143,142,175,134,162,404,128,412,413,18,281,20,286,25,285,33,272,270,259,260,317,99,100,311,102,321,323,122,343,250,116,352,235,110,355,241,68,418,66,420,421,422,59,427,57,154,40,155,45,334,333,160,328,161,108,240,242,114,234,351,344,249,251,180,301,300,186,187,1,8,193,288,255,322,103,258,93,94,267,268,309,428,58,227,220,219,221,229,228,230,169,127,170,163,133,402,398,397,176,89,391,88,207,208,76,83,81,82,35,376,375,368,367,19,26,24,360];
let at=0;const F=B.map((b,i)=>b?i:mate[at++]);

if(new Set(F).size!==432||at!==216||F.some((j,i)=>B[i]===0?B[j]!==0||keyC[j]!==opp(keyC[i]):j!==i))throw Error("not a half-swap");
const samepair=(x,y)=>keyC[x]===opp(keyC[y]);
const D=(i,j)=>samepair(i,j)||N[i].has(j);
const h={},ch={};
for(let i=0;i<W.length;i++){
 let a=0,b=0,cr=0;
 for(let j=0;j<W.length;j++){
  let v=D(i,j),w=D(F[i],F[j]);
  if(D(j,i)!==v)throw Error("asymmetry");
  a+=v&&!w;b+=w&&!v;cr+=N[i].has(j)&&N[F[i]].has(F[j]);
 }
 if(a!==26||b!==26||cr!==106)throw Error("bad local trade");
 for(let j=0;j<W.length;j++)if(samepair(i,j)&&B[i]===B[j]){
  const c=R[i].filter(v=>N[j].has(v)).length;ch[c]=(ch[c]||0)+1;
 }
 h[[a,b,cr]]=(h[[a,b,cr]]||0)+1;
}
if(JSON.stringify(ch)!=='{"94":5184,"100":5184,"106":1296}')throw Error("overlap spectrum");
return {vertices:W.length,local:h,overlap:ch,global:26+31*27};

})());
```
