# Exact time-symmetry counts for winding-free Rule 30 rotations

December 11, 2026. For the four-tick direct wire graph, [Gauss](https://github.com/eliottcassidy2000/math/blob/679dda4cb8a062b532b4cdb0b5d5952cc1d85437/05-knowledge/results/gauss_rule30_four_tick_contractible_transfer_exact_parity_20261211.md) and the [independent anchored-bank trace replay](https://github.com/eliottcassidy2000/math/blob/2a4665c61f7930c426cb35973659b6758a82a31c/05-knowledge/results/euclid_rule30_four_tick_universal_odd_winding_obstruction_20261211.md) identify a finite transfer whose even-width traces count all labeled winding-free quadrangular rotations. Marking the time shift in that transfer gives a symmetry census.

Let the spatial width be 2n≥6 and let τ be translation by one time tick on the four-tick board. Among all labeled winding-free rotations:

* **None** are fixed by τ or τ³.
* Exactly **2·4^n + 4·2^n** are fixed by τ², and their minimal pure time period is two.
* All others have minimal pure time period four, so the time-translation orbit count is (C(2n)+2·4^n+4·2^n)/4, where C(2n) is the all-labeled count.

For example on width six, 2,072 labeled rotations split into 160 half-shift-invariant and 1,912 asymmetric (time-translation orbit count 558); on width eight, 576 of 17,912 are half-shift-invariant. The invariant proportion tends to zero exponentially, approximately (4/λ₊)^n with λ₊=(11+√65)/2.

## Proof

A rotation fixed by a time shift has each anchored face letter fixed by that shift; the anchor is spatial and is untouched by it. Conversely a closed word of fixed letters gives a fixed rotation, because the reconstruction is equivariant. In the compressed frontier state (A₂,B), shift all time labels of each constituent oriented face by one. The induced permutation of the 528 states with edges preserves every edge. Hence the counts are traces on the induced subgraphs of fixed states; there is no averaging over translations in those traces.

The τ-fixed graph has four states, two edges and no cyclic spectrum (its adjacency characteristic polynomial is x^4). The τ²-fixed graph has 60 states and 96 edges, and its adjacency nonzero characteristic factor is
       
    x^6 − 8x^4 + 20x² − 16 = (x²−4)(x²−2)^2.
       
Power traces give exactly the displayed counts. Although the transfer describes the infinite-lattice contractible face condition, the labeled rotation being counted lives on the finite wire board. These are not automorphisms of an actual cellular-automaton orbit.

For comparison, horizontal periods alone can be counted without new matrices. The number of winding-free rotations of horizontal period **exactly** 2n is Σ_(m|n) μ(n/m) C(2m), and the horizontal orbit count is (1/(2n)) Σ_(m|n) φ(n/m) C(2m). Here C(2)=80 and C(4)=312 are period-pattern counts on the transfer, not claims about simple wrapped graphs at these narrow widths. Repeating those patterns on a width ≥6 is legal; odd periods never occur. In particular the proportion with a nontrivial horizontal period is O(n λ₊^(−n/2)). The two orbit formulas act on separate translation groups; neither silently claims the simultaneous orbit count.

## Exact replay

```js
const F=(()=>{
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(v,n)=>(v%n+n)%n;
const F=[],seen=new Set();
for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let c=0;c<6;c++)for(let d=0;d<6;d++){
const s=[a,b,c,d];if(s.some((z,i)=>s[(i+1)%4]===(z+3)%6))continue;
const X=[0],Y=[0];for(const q of s){X.push(X.at(-1)+dx[q]);Y.push(Y.at(-1)+dt[q]);}
if(X[4]||Y[4]||new Set(X.slice(0,4).map((x,i)=>x+","+Y[i])).size!==4)continue;
const l=Math.min(...X);
for(let t=0;t<4;t++){
const id=(x,y,d)=>24*(x-l)+6*mod(y+t,4)+d;
const d=s.map((a,i)=>id(X[i],Y[i],a)),key=d.slice().sort((a,b)=>a-b).join();if(seen.has(key))continue;seen.add(key);
const p=s.map((a,i)=>[id(X[i+1],Y[i+1],(a+3)%6),s[(i+1)%4]]);
F.push({d,p,span:Math.max(...X)-l});
}
}
return F;
})();
const solve=(F)=>{
const C=F.slice().sort((a,b)=>b.span-a.span),U=new Uint8Array(72),S=new Int8Array(72);S.fill(-1);
const letters=[],older=new Map(),by0=new Map();
const one=0xffffff;
function rec(i,sel){
 const A=[new Int8Array(24),new Int8Array(24)], mask=[0,0];A.forEach(x=>x.fill(-1));
 const K=new Int8Array(24);K.fill(-1);let m=0,key=0;
 for(const f of sel){const z=C[f];if(z.span===2){
   key|=1<<f;
   for(const d of z.d)if(d>=48)m|=1<<(d-48);
   for(const [j,b] of z.p)if(j>=48)K[j-48]=b;
 }}
 for(let j=0;j<48;j++){if(U[j])mask[j/24|0]|=1<<(j%24);A[j/24|0][j%24]=S[j];}
 if(!older.has(key))older.set(key,{key,m,K});
 const id=letters.length;
 letters.push({key,A,mask,sel:sel.slice()});
 if(!by0.has(mask[0]))by0.set(mask[0],[]);by0.get(mask[0]).push(id);
 for(let k=i;k<C.length;k++){
  const {d,p}=C[k];if(d.some(v=>U[v]))continue;
  for(const [j,v] of p)S[j]=v;
  let ok=true;
  for(const [j,d] of p){let v=d,b=j-j%6,c=1;while(v!==j%6&&S[b+v]>=0&&c<=6){v=S[b+v];c++;}if(v===j%6&&c!==6){ok=false;break;}}
  if(ok){for(const j of d)U[j]=1;sel.push(k);rec(k+1,sel);sel.pop();for(const j of d)U[j]=0;}
  for(const [j] of p)S[j]=-1;
 }
}
rec(0,[]);
const ab=[...older.values()], aid=new Map(ab.map((u,i)=>[u.key,i])),L=letters.length;
const comb=(a,b,c)=>{for(let j=0;j<24;j+=6){let i=0,n=0;do{const k=j+i;i=a[k]>=0?a[k]:b[k]>=0?b[k]:c[k];n++;if(i<0||n>6)return false;}while(i!==0);if(n!==6)return false;}return true;};
const adj=new Map(),rev=new Map();let edges=0;
for(let i=0;i<ab.length;i++)for(let j=0;j<L;j++){
 const A=ab[i],B=letters[j];if(A.m&B.mask[1])continue;
 const ask=one^(A.m|B.mask[1]);const list=by0.get(ask);if(!list)continue;
 for(const k of list){const C=letters[k];
 if(!comb(A.K,B.A[1],C.A[0]))continue;
 const u=i*L+j,v=aid.get(B.key)*L+k;
 if(!adj.has(u))adj.set(u,[]);if(!rev.has(v))rev.set(v,[]);
 adj.get(u).push(v);rev.get(v).push(u);edges++;
 }}
const all=new Set([...adj.keys(),...rev.keys()]);
const visit=new Set(),sort=[];
for(const z of all)if(!visit.has(z)){
 const stk=[[z,0]];visit.add(z);
 while(stk.length){
  const A=stk.at(-1),x=A[0],adjx=adj.get(x)||[];
  if(A[1]===adjx.length){sort.push(x);stk.pop();continue;}
  const y=adjx[A[1]++];if(!visit.has(y)){visit.add(y);stk.push([y,0]);}
 }
}
const assigned=new Map(), comps=[];
for(let i=sort.length-1;i>=0;i--){
 const z=sort[i];if(assigned.has(z))continue;const comp=[],q=[z],id=comps.length;
 assigned.set(z,id);for(let j=0;j<q.length;j++){const x=q[j];comp.push(x);for(const y of rev.get(x)||[])if(!assigned.has(y)){assigned.set(y,id);q.push(y);}}
 comps.push(comp);
}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
const essential=[];
for(let id=0;id<comps.length;id++){
 const comp=comps[id],q=[comp[0]],dd=new Map([[comp[0],0]]);let g=0,e=0;
 for(let j=0;j<q.length;j++){const x=q[j];for(const y of adj.get(x)||[])if(assigned.get(y)===id){
   e++;const n=dd.get(x)+1;if(!dd.has(y)){dd.set(y,n);q.push(y);}g=gcd(g,n-dd.get(y));
 }}
 if(e)essential.push({size:comp.length,e,g});
}
return {C,L,letters,ab,aid,all,adj};
};
const r=solve(F);
const iD=(x,d)=>24*(x/24|0)+6*((((x%24)/6|0)+d)%4)+x%6;
const mk=a=>a.slice().sort((x,y)=>x-y).join();
const fi=new Map(r.C.map((f,i)=>[mk(f.d),i]));
const letter=new Map(r.letters.map((x,j)=>[mk(x.sel),j]));
const perm=r.C.map(f=>fi.get(mk(f.d.map(d=>iD(d,1)))));
const pi=[...r.all].map(v=>{
 const a=r.ab[v/r.L|0].key,b=r.letters[v%r.L];let c=0;
 for(let j=0;j<8;j++)if(a>>j&1)c|=1<<perm[j];
 return [v,r.aid.get(c)*r.L+letter.get(mk(b.sel.map(i=>perm[i])))];
});
const V=[...r.all], and=new Map(pi), idx=new Map(V.map((w,i)=>[w,i]));
for(const [u,v] of pi){
 if(!r.all.has(v)||and.get(and.get(and.get(v)))!==u)throw Error("equivariance");
 const out=r.adj.get(u)||[],next=r.adj.get(v)||[];
 if(out.length!==next.length||out.some(x=>!next.includes(and.get(x))))throw Error("edges");
}
const o={v:V,p:V.map(x=>idx.get(and.get(x))),adj:V.map(v=>(r.adj.get(v)||[]).map(t=>idx.get(t)))};
const mat=(m)=>{
 const F=o.v.map((_,v)=>v).filter(x=>{let z=x;for(let i=0;i<m;i++)z=o.p[z];return z===x;});
 const K=new Map(F.map((v,i)=>[v,i])), A=F.map(v=>o.adj[v].filter(u=>K.has(u)).map(u=>K.get(u)));
 const tr=[],n=F.length;
 let X=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n));
 for(let q=0;q<n;q++){
 const Y=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(X[i][j])for(let k of A[j])Y[i][k]+=X[i][j];
 X=Y;tr.push(X.reduce((s,v,i)=>s+v[i],0n));
 }
 let c=[1n];for(let k=1;k<=n;k++){let sum=0n;for(let i=1;i<=k;i++)sum+=c[k-i]*tr[i-1];c.push(-sum/BigInt(k));}
 while(c.at(-1)===0n)c.pop();
 return {n,edges:A.reduce((x,y)=>x+y.length,0),char:c.map(String)};
};
const a=mat(1),b=mat(2);
if(a.n!==4||a.edges!==2||a.char.join()!=="1"||b.n!==60||b.edges!==96||b.char.join()!=="1,0,-8,0,20,0,-16")throw Error("fixed spectra");
console.log(a,b);
```
