# Order-17 trit boards have a Gaussian corridor statistic on a lattice of span 51

Session 293, 2026-12-11. This independently reconstructs [Nemenyi's order-17 phase transfer](https://github.com/eliottcassidy2000/math/blob/d06ea36a6c63561b59270c63e8d837f63956e662/05-knowledge/results/rule30_characteristic_order17_voltage_entropy_and_exact_ring_support_20261211.md), then uses its marked determinant to obtain an exact local limit for the **number of 10-step corridors**, not just spatial entropy or the width conductor. This is for the characteristic trit return \(U^{17}w=w\), where \(U=S^{-1}T\), not for ordinary finite-seed binary Rule 30.

With \(n\) even and large, sample a labeled width-\(n\) board uniformly from the branching component. Let \(B_n\) count its length-10 corridors, including across the origin. Let \(\rho>0\) solve \(\rho^6+\rho^{10}=1\), and write
\[
p=\rho^6,\quad q=\rho^{10},\quad L=6p+10q,\quad
\mu=q/L,\quad v=36pq/L^3.
\]
Then \(\mu=0.0539031327\ldots,\ v=0.0194901897\ldots\). We have
\[
(B_n-\mu n)/\sqrt n\ \Longrightarrow\ \mathcal N(0,v).
\]
**Local limit.** The only allowed lattice is \(b\equiv 7n\pmod{51}\). Uniformly on this lattice for \(|b-\mu n|\le K\sqrt n\) with any fixed \(K\),
\[
\Pr(B_n=b)
=(1+o(1))\,\frac{51}{\sqrt{2\pi vn}}
\exp\!\left(-\frac{(b-\mu n)^2}{2vn}\right).
\]
The same limits hold if one samples spatial necklaces uniformly rather than labeled boards, or includes the bounded number of simple-cycle boards of exact order 17 at each width.

## Rank the temporal columns by their parity data

Use the temporal column masks \(x=[w=2]\) and \(y=[w\ne0]\). In the moving frame, the next column satisfies
\[
x'_{s+1}=x'_s\oplus y_s,\qquad y'_{s+1}=x'_{s+1}\lor x_s .
\]
A candidate column must have even \(|y|\), and every trit 1 follows a trit 2 in time. For a top mask \(x\), the extra 1 positions form a submask of \(\operatorname{rol}(x)\setminus x\); one eligible position can be chosen to enforce parity. This gives a perfect integer ranking (prefix offsets followed by the ranks of the remaining free bits) and at most two candidate successors. In particular no large trit-block hash table is required.

At order 17 there are 1,607,521 candidates, 664 vertices on bi-infinite paths, and one branching component of 221 vertices. Its 17 branch vertices form a single time-rotation orbit. At each branch, contract deterministic corridors: the two returns have lengths 6 and 10 and shifts 14 and 6 modulo 17 in the bit-rotation convention used here (the negatives of the shifts if time rotation is defined oppositely). The rest of the recurrent graph consists of simple cycles of lengths 1, 17, 34 and 85.

## The exact conditional formula and its quadratic expansion

A marked return with \(a\) length-6 and \(b\) length-10 corridors closes precisely when
\[
6a+10b=n,\qquad 14a+6b\equiv0\pmod{17}.
\]
The width equation gives \(b\equiv n\bmod3\); together they give \(b\equiv7n\bmod51\). For \(m=a+b>0\) the exact labeled count is
\[
C_n(b)=17\,\frac{n}{m}\binom{m}{b}.
\]
Indeed there are 17 choices of starting phase, a binomial number of corridor words, and marking each encountered branch overcounts a board by \(m\) instead of \(n\). Independently the trace log derivative gives the same formula from
\[
P(z,u)=\prod_{\zeta^{17}=1}(1-\zeta^{14}z^6-u\zeta^6z^{10}),
\]
where \(u\) marks each length-10 corridor. This yields 374 branching boards at width 22. The admissible widths form the positive part of \(\langle22,96,102,170\rangle\): subtract a closing pair \((a,b)=(2,1)\) until \(a<2\) or \(b=0\). After division by two the Apéry set modulo 11 is \((0,133,255,102,48,170,204,51,85,218,153)\), giving the last missing even width 488, as in Nemenyi's census.

For real \(u=e^s\) near 1 the dominant positive root \(\rho(s)\) solves \(\rho(s)^6+e^s\rho(s)^{10}=1\). On its circle equality in the triangle inequality for any phase sector forces both terms positive real. Writing \(\zeta=e^{2\pi i j/17}\), elimination between the two argument congruences forces \(52j\equiv0\bmod17\); only \(j=0\) works. The two dominant poles are therefore \(\pm\rho(s)\), simple and uniformly separated from other poles for \(s\) near zero. The log derivative gives the branch partition function \(2\rho(s)^{-n}(1+O(\eta^n))\) for even \(n\), with some \(\eta<1\) uniform near zero. Differentiating the implicit equation, \(-(\log\rho)'(0)=q/L\) and \(-(\log\rho)''(0)=36pq/L^3\). Applying the moment generating function at \(s/\sqrt n\) proves the Gaussian limit.

For the local result, \(\rho^n C_n(b)=17(n/m)\Pr(\operatorname{Bin}(m,q)=b)\). Write \(b=\mu n+\delta\); then \(m=n/L-2\delta/3\) and \(b-mq=\delta L/6\). Stirling's formula uniformly for bounded \(\delta/\sqrt n\), divided by the total normalized count \(2+O(\eta^n)\), gives exactly the prefactor \(51\) and the Gaussian exponent above. That lattice factor would be lost by eliminating the phase before taking the trace. The argument uses no random-seed hypothesis.

A proper spatial period divides \(n\) and is at most \(n/2\); repeated boards from the branching component contribute \(O(n\rho^{-n/2})\) labeled points. Each remaining spatial orbit has exactly \(n\) representatives. Consequently the difference between the uniform necklace and labeled laws is exponentially small, even relative to a central point probability of order \(n^{-1/2}\). The simple cycles add only a bounded number of labeled boards at each width.

## Replay

The code independently rebuilds the temporal graph, checks the 17-phase rule, and matches the exact marked formula to 150 direct matrix traces. Leading-Gaussian analysis is above, not fitted to those traces.

~~~js
function phaseGraph(h){
 const N=1<<h,M=N-1;
 const rot=x=>((x<<1)&M)|(x>>>(h-1));
 const pop=new Uint8Array(N),O=new Int32Array(N+1),J=new Int32Array(N);
 for(let x=1;x<N;x++)pop[x]=pop[x>>1]+(x&1);
 for(let x=0;x<N;x++){
  J[x]=rot(x)&~x;
  O[x+1]=O[x]+(J[x]?(1<<(pop[J[x]]-1)):1-(pop[x]&1));
 }
 const n=O[N],a=new Int32Array(n).fill(-1),b=new Int32Array(n).fill(-1);
 function enc(x,e){
  if((pop[x]^pop[e])&1)return -1;
  const m=J[x];if((e&~m)!==0)throw Error("invalid following phase");
  let c=m&(m-1),r=0,i=0;
  while(c){let t=c&-c;if(e&t)r|=1<<i;c^=t;i++;}
  return O[x]+r;
 }
 function dec(i){
  let l=0,r=N;while(l+1<r){const m=(l+r)>>1;if(O[m]<=i)l=m;else r=m;}
  let c=J[l]&(J[l]-1),e=0,j=i-O[l];
  while(c){const t=c&-c;if(j&1)e|=t;c^=t;j>>=1;}
  if((pop[e]^pop[l])&1)e|=J[l]&-J[l];
  return [l,e];
 }
 for(let x=0;x<N;x++){
  let i=O[x];if(i===O[x+1])continue;
  const free=J[x]&(J[x]-1),low=J[x]&-J[x];
  for(let e=0;;e=(e-free)&free){
   let E=e;if((pop[e]^pop[x])&1)E|=low;
   let y=x|E;for(let j=1;j<h;j<<=1)y^=y<<j;
   const p=(y<<1)&M,q=p^M,z=rot(x);
   a[i]=enc(p,z&~p);b[i]=enc(q,z&~q);i++;
   if(e===free)break;
  }
  if(i!==O[x+1])throw Error("index range");
 }
 return {a,b,n,enc,dec,rot};
}
function trim(g){
 const {a,b,n}=g,off=new Int32Array(n+1),out=new Uint8Array(n);
 for(let i=0;i<n;i++)for(const j of [a[i],b[i]])if(j>=0){off[j+1]++;out[i]++;}
 for(let i=0;i<n;i++)off[i+1]+=off[i];
 const link=new Int32Array(off[n]),w=off.slice(0,n);
 for(let i=0;i<n;i++)for(const j of [a[i],b[i]])if(j>=0)link[w[j]++]=i;
 const ind=new Uint16Array(n);
 for(let i=0;i<n;i++){const d=off[i+1]-off[i];if(d>65535)throw Error("degree");ind[i]=d;}
 const active=new Uint8Array(n).fill(1),Q=new Int32Array(n);let end=0;
 const remove=i=>{if(active[i]){active[i]=0;Q[end++]=i;}};
 for(let i=0;i<n;i++)if(!ind[i]||!out[i])remove(i);
 for(let i=0;i<end;i++){
  const u=Q[i];for(const j of [a[u],b[u]])if(j>=0&&active[j]&&!--ind[j])remove(j);
  for(let k=off[u];k<off[u+1];k++){const j=link[k];if(active[j]&&!--out[j])remove(j);}
 }
 const V=[];for(let i=0;i<n;i++)if(active[i])V.push(i);
 return {V,A:new Map(V.map(x=>[x,[a[x],b[x]].filter(i=>i>=0&&active[i])]))};
}
function groups(V,A){
 const B=new Map(V.map(v=>[v,[]]));for(const [v,E] of A)for(const x of E)B.get(x).push(v);
 let seen=new Set(),O=[];
 function dfs(v){if(seen.has(v))return;seen.add(v);for(const x of A.get(v))dfs(x);O.push(v);}
 for(const v of V)dfs(v);
 const C=[],tag=new Map();
 for(const v of O.reverse())if(!tag.has(v)){
  const X=[v],j=C.length;tag.set(v,j);
  for(let i=0;i<X.length;i++)for(const x of B.get(X[i]))if(!tag.has(x)){tag.set(x,j);X.push(x);}
  C.push(X);
 }
 return C.map((x,i)=>({V:x,A:new Map(x.map(v=>[v,A.get(v).filter(w=>tag.get(w)===i)]))}));
}
function phaseCompress(h){
 const g=phaseGraph(h),q=trim(g),C=groups(q.V,q.A);
 const out=[];
 for(const c of C){
  const A=c.A,V=c.V,B=V.filter(v=>A.get(v).length>1),remain=new Set(B),reps=[],phase=new Map();
  if(!B.length)continue;
  function tr(w){let [x,e]=g.dec(w);return g.enc(g.rot(x),g.rot(e));}
  for(const anchor of B)if(remain.has(anchor)){
   let w=anchor,j=0;
   do{if(!remain.delete(w))throw Error("rotation orbit");phase.set(w,[reps.length,j++]);w=tr(w);}while(w!==anchor);
   reps.push({anchor,j});
  }
  const rows=reps.map(({anchor,j})=>({period:j,edges:A.get(anchor).map(x=>{
   let len=1;while(!phase.has(x)){const a=A.get(x);if(a.length!==1)throw Error("forced corridor");x=a[0];len++;}
   return [...phase.get(x),len];
  })}));
  out.push({V:V.length,B:B.length,rows});
 }
 return out;
}
function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;}
function widthCount(n){
 let F=0n;
 for(let b=0;b<=n/10;b++)if((b-7*n)%51===0&&(n-10*b)%6===0){
  const a=(n-10*b)/6,m=a+b;if(m)F+=17n*BigInt(n)*choose(m,b)/BigInt(m);
 }
 return F;
}
const h=17,g=phaseGraph(h),q=trim(g),C=groups(q.V,q.A);
const X=C.find(x=>x.V.length===221),I=new Map(X.V.map((v,i)=>[v,i]));
const adj=X.V.map(v=>X.A.get(v).map(u=>I.get(u)));
const N=adj.length,H=150,trace=Array(H+1).fill(0n);
for(let x=0;x<N;x++){
 let v=Array(N).fill(0n);v[x]=1n;
 for(let n=1;n<=H;n++){
  const w=Array(N).fill(0n);
  for(let i=0;i<N;i++)if(v[i])for(const j of adj[i])w[j]+=v[i];
  trace[n]+=w[x];v=w;
 }
}
for(let n=1;n<=H;n++)if(trace[n]!==widthCount(n))throw Error("marked trace "+n);
const ap=Array(11).fill(Infinity);ap[0]=0;
for(let z=0;z<11;z++)for(let i=0;i<11;i++)for(const j of [11,48,51,85])ap[(i+j)%11]=Math.min(ap[(i+j)%11],ap[i]+j);
if(Math.max(...ap)-11!==244||widthCount(22)!==374n)throw Error("support");
const p=phaseCompress(17);if(JSON.stringify(p)!==JSON.stringify([{V:221,B:17,rows:[{period:17,edges:[[0,6,10],[0,14,6]]}]}]))throw Error("phase steps");
console.log({checks:H,ap,width22:String(widthCount(22))});
~~~
