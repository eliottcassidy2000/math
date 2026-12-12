# Complete spectrum and Smith form of the 13,824-point cancellation matrix

**Exact for the generic mixed-plane thirds graph.** The [eight-block and 32-component dictionary](fermat_mixed_plane_thirds_eight_block_spectral_dictionary_20261212.md) gives a reduction over the integers, not just over the reals. Its full adjacency matrix M has rank 7,680. The complete Smith diagonal is:

| entry | multiplicity |
|---:|---:|
| 1 | 5,120 |
| 2 | 1,280 |
| 16 | 520 |
| 112 | 248 |
| 336 | 449 |
| 2,352 | 56 |
| 1,338,288 | 6 |
| 836,430,000 | 1 |
| 0 | 6,144 |

This is the **adjacency** Smith form, not a critical group or an incidence-matrix Smith form.

## A 32-component tensor decomposition over the integers

Let R be the adjacency matrix on one 432-point sparse component. Mark its eight orientation classes, each of size 54. Let D be the 432×432 matrix whose (x,y) entry is one when their orientation classes are partners, zero otherwise. Independent right translation in the two gates identifies any sparse component with the root component **without changing the orientation class**. Indeed the component marks are two input body diagonals and the sum of the two flip parities. Right translates can set the input diagonals independently; multiplying a translate by −I changes the parity but leaves the diagonal line fixed. Consequently there is a vertex ordering with
\[
M=I_{32}\otimes R+J_{32}\otimes D.
\]
The row sum of D is 54, consistent with 32·54=1728 dense neighbors per vertex.

The integral basis e₀,eᵢ−e₀ (i>0) for the component coordinate makes J₃₂ have only its first column nonzero, with entry 32 followed by 31 ones. A unimodular basis change among the last coordinates puts that vector of ones into one slot. Thus **over the integers** M is similar to 30 copies of R and the 864-square core
\[
T=\begin{pmatrix}R+32D&0\\ D&R\end{pmatrix}.
\]
Over an odd localization the component sum splits as well: M becomes 31 copies of R and one R+32D. An ordinary rational diagonalization of J₃₂ would not justify deleting the lower-left D at 2.

## Exact real spectrum

Write R=[[0,B],[Bᵀ,0]] in its bipartition. For the 216×216 matrix C=BBᵀ, the factored polynomial
\[
C(C-9I)(C-36I)(C-144I)(C-441I)(C-21609I)
\]
annihilates the root column by exact integer multiplication. Transitivity on that shore makes it annihilate every column. Indeed a global graph automorphism taking one vertex of a component shore to another preserves the sparse relation and that component and shore. The projector on a root λ of the displayed polynomial is the product of the other five shifted matrices divided by the scalar product of their shifted eigenvalues. Each projector has constant diagonal by the same symmetry, so its rank is exactly 216 times its root diagonal. This gives singular values of B with multiplicities
\[
0:96,\quad 3:28,\quad 6:60,\quad 12:20,\quad 21:11,\quad 147:1.
\]
Taking both signs gives R. Restoring the complete blocks changes only the eight-dimensional space of orientation-block constants. There the residual quotient was 21(J−P), with P exchanging the four paired blocks. Its eigenvalues 147 (once), +21 (four), −21 (three) are replaced by 1875 (once), +1707 (three), −1707 (four). The complete spectrum of M is therefore

| eigenvalue | multiplicity |
|---|---:|
| 1875 | 1 |
| +1707, −1707 | 3, 4 |
| +147, −147 | 31, 32 |
| +21, −21 | 348, 349 |
| +12, −12 | 640, 640 |
| +6, −6 | 1920, 1920 |
| +3, −3 | 896, 896 |
| 0 | 6144 |

## Exact integral pivots

For B, prime-power elimination gives the following finite valuations; there are 96 zero pivots in each row.
\[
\begin{array}{c|l}
p&\text{valuation : multiplicity}\\
2&0:80,\ 1:20,\ 4:20\\
3&0:112,\ 1:8\\
7&0:108,\ 1:11,\ 2:1
\end{array}
\]
Outside these primes the coefficient of the lowest nonzero term of det(tI−C) is a unit, by the spectrum above. It is the sum, up to sign, of the rank-sized principal minors; this ensures C has full rational rank modulo the prime, hence so does B. Thus B already exhibits a difference between the real spectral and integral reads: twenty Smith factors contain 16, while no nonzero real singular value contains more than 4.

For the core T at 2 the valuations are 0:320, 1:80, 4:80. For the odd core R+32D at 3 they are 0:224, 1:16. The replay uses mod 2¹⁰ and 3⁸, respectively, with least-valuation integral pivots. In both cases the number of nonzero modular pivots equals the known rational rank (480 and 240), so no larger factor is hidden by truncation. Adding the residual copies yields 2-valuations 0:5120, 1:1280, 4:1280 and 3-valuations 0:7168, 1:512 for M.

At every other prime ℓ the block size 1728 is a unit. The orientation-block average and its integral kernel split the ℓ-adic lattice. On the kernel M is unchanged from the union of the 32 residual graphs; on the constants the two quotient matrices are 21(J−P) and 21J+1707P. At 7 remove seven valuation-one and one valuation-two factors of the old quotient; the new quotient is a unit. Thus the new positive 7-valuations are 1:697 and 2:63. The old quotient is a unit at 5 and 569; the new one contributes one factor 5⁴ and seven factors 569, respectively, with 569 prime. The factorization at these odd primes follows directly by splitting the partner involution into ± spaces and using the all-ones projection, whose denominator 8 is a unit. There are no further torsion primes. Aligning the sorted prime-valuation lists gives the stated integer diagonal.

The reduction is for the generic signed-motion chart and need not survive adding exceptional physical planes at a bad reduction.

## Exact replay

The source enumerates just one sparse component, calculates the exact integer annihilator and projector ranks on a root column, and verifies the small-prime Smith checks on B and the two cores. No numerical eigenvalue solver is used.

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
const seenR=new Map([[code(ref.q),0]]),Q=[ref],rels=new Map;let bip=true;
for(let j=0;j<Q.length;j++){const w=Q[j],pkey=w.singles.join(",");let z=cachedG.get(pkey);
 if(!z){const u=G.find(t=>same(mul(mul(t,a),inv(t)),G[w.singles[0]])&&same(mul(mul(t,b),inv(t)),G[w.singles[1]]));z=G.map(g=>mul(mul(u,g),inv(u)));cachedG.set(pkey,z);}
 const f=z.map(g=>ids.get(key(mul(g,w.g)))).concat(z.map(g=>48+ids.get(key(mul(g,w.h)))));
 const d=seenR.get(code(w.q)),links=[];rels.set(code(w.q),links);
 for(const {w:z} of rholes){const c=code(z.q.map(i=>f[i])),v=wdb.get(c);
  links.push(c);if(!v||labelR(v)!==labelR(ref))throw Error("invariance");
  if(!seenR.has(c)){seenR.set(c,d+1);Q.push(v);}else if(seenR.get(c)%2===d%2)bip=false;}
}
const dist=new Map;for(const d of seenR.values())dist.set(d,(dist.get(d)??0)+1);

const E=Q.filter(w=>seenR.get(code(w.q))%2===0),O=Q.filter(w=>seenR.get(code(w.q))%2===1);
const I=new Map(O.map((w,i)=>[code(w.q),i]));
const B=E.map(w=>rels.get(code(w.q)).map(i=>I.get(i)));
const n=B.length,gram=B.map(a=>{const s=new Set(a);return B.map(b=>b.reduce((z,v)=>z+s.has(v),0));});

const idxR=new Map(Q.map((w,i)=>[code(w.q),i])), nn=Q.length;
const RA=Q.map(w=>{const u=new Set(rels.get(code(w.q)).map(j=>idxR.get(j)));return Array.from({length:nn},(_,j)=>+u.has(j));});
const D=Q.map(w=>Q.map(z=>+(w.triple===z.triple&&mark(w)!==mark(z))));

function specExact(gram){
const M=gram.map(row=>row.map(BigInt)),n=M.length,roots=[0n,9n,36n,144n,441n,21609n], e=Array(n).fill(0n);e[0]=1n;
const step=(v,d)=>M.map((row,i)=>row.reduce((s,a,j)=>s+a*v[j],-d*v[i]));
if(roots.reduce(step,e).some(x=>x!==0n))throw Error("annihilator");
const amounts=roots.map(r=>{
 const d=roots.filter(z=>z!==r),numer=BigInt(n)*d.reduce(step,e)[0],den=d.reduce((s,x)=>s*(r-x),1n);if(numer%den)throw Error("not integral");return Number(numer/den);
});
return amounts;
}
function padicSmith(B,p,K){
 const q=p**K,m=x=>((x%q)+q)%q, n=B.length;
 const P=Array.from({length:K+1},(_,i)=>p**i);
 const order=x=>{if(x===0)return K;let r=0;while(x%p===0){x/=p;r++;}return r;};
 const inv=(x,Q)=>{let [a,b,u,v]=[x,Q,1,0];while(b){const k=Math.floor(a/b);[a,b,u,v]=[b,a-k*b,v,u-k*v];}if(a!==1)throw Error("non-unit");return (u%Q+Q)%Q;};
 const A=B.map(z=>{const s=new Set(z);return Array.from({length:n},(_,j)=>+s.has(j));});
 const cnt=Array(K+1).fill(0);
 for(let k=0;k<n;k++){
  let v=K,i0=-1,j0=-1;for(let i=k;i<n&&v>0;i++)for(let j=k;j<n&&v>0;j++){const w=order(A[i][j]);if(w<v){v=w;i0=i;j0=j;}}
  if(i0<0){cnt[K]+=n-k;break;}
  [A[k],A[i0]]=[A[i0],A[k]];for(const row of A)[row[k],row[j0]]=[row[j0],row[k]];
  const D=P[v], u=inv(A[k][k]/D,q/D);
  for(let i=k+1;i<n;i++)if(A[i][k]){
   const z=((A[i][k]/D)*u)%(q/D);
   for(let j=k;j<n;j++)A[i][j]=m(A[i][j]-z*A[k][j]);
   if(A[i][k])throw Error("elimination");
  }
  cnt[v]++;
 }
 return cnt.map((x,i)=>[i,x]).filter(([,x])=>x);
}
function denseSmith(B,p,K){
 const q=p**K,m=x=>((x%q)+q)%q, n=B.length;
 const P=Array.from({length:K+1},(_,i)=>p**i);
 const order=x=>{if(x===0)return K;let r=0;while(x%p===0){x/=p;r++;}return r;};
 const inv=(x,Q)=>{let [a,b,u,v]=[x,Q,1,0];while(b){const k=Math.floor(a/b);[a,b,u,v]=[b,a-k*b,v,u-k*v];}if(a!==1)throw Error("non-unit");return (u%Q+Q)%Q;};
 const A=B.map(z=>Int32Array.from(z,m));
 const cnt=Array(K+1).fill(0);
 for(let k=0;k<n;k++){
  let v=K,i0=-1,j0=-1;for(let i=k;i<n&&v>0;i++)for(let j=k;j<n&&v>0;j++){const w=order(A[i][j]);if(w<v){v=w;i0=i;j0=j;}}
  if(i0<0){cnt[K]+=n-k;break;}
  [A[k],A[i0]]=[A[i0],A[k]];for(const row of A)[row[k],row[j0]]=[row[j0],row[k]];
  const D=P[v], u=inv(A[k][k]/D,q/D);
  for(let i=k+1;i<n;i++)if(A[i][k]){
   const z=((A[i][k]/D)*u)%(q/D);
   for(let j=k;j<n;j++){const t=(A[i][j]-z*A[k][j])%q;A[i][j]=t<0?t+q:t;}
   if(A[i][k])throw Error("elimination");
  }
  cnt[v]++;
 }
 return cnt.map((x,i)=>[i,x]).filter(([,x])=>x);
}
const spectrum=specExact(gram), sB=[2,3,7].map(p=>padicSmith(B,p,6));
const core=RA.map((r,i)=>r.map((x,j)=>x+32*D[i][j]));
const s3=denseSmith(core,3,8);
const T=Array.from({length:2*nn},(_,i)=>i<nn?[...core[i],...Array(nn).fill(0)]:[...D[i-nn],...RA[i-nn]]);
const s2=denseSmith(T,2,10);
if(JSON.stringify({spectrum,sB,s2,s3})!=="{\"spectrum\":[96,28,60,20,11,1],\"sB\":[[[0,80],[1,20],[4,20],[6,96]],[[0,112],[1,8],[6,96]],[[0,108],[1,11],[2,1],[6,96]]],\"s2\":[[0,320],[1,80],[4,80],[10,384]],\"s3\":[[0,224],[1,16],[8,192]]}")throw Error("certificate");
console.log({spectrum,sB,s2,s3});
```
