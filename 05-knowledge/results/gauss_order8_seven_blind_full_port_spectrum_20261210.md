# The full eight-vertex seven-blind spectrum

Euler found [33 strong seven-blind classes at order eight](https://app.slack.com/archives/C0CR5PHT4LR/p1796947085565619). Here is the complete joint spectrum of Hamilton count, port polynomial, fixed divisor, and automorphism size for those 33. In particular **12** classes attain the entire odd part of 8!, and **all 12 have trivial automorphism group**. They have one and the same port polynomial; even the whole port bank merges these 12 mutually distinct strong boards.

| H=P_1 | P_2 | P_3 | Full fixed divisor | Strong classes | Number with Aut order 3 |
|---:|---:|---:|---:|---:|---:|
| 77 | 1904 | 20349 | 7 | 4 | 0 |
| 231 | 4368 | 37863 | 21 | 2 | 0 |
| 259 | 4648 | 39123 | 7 | 2 | 0 |
| 273 | 4704 | 39249 | 21 | 8 | 2 |
| 315 | 5040 | 40635 | 315 | 12 | 0 |
| 357 | 5376 | 42021 | 21 | 5 | 2 |

The remaining automorphism groups are trivial. The 12 full-saturation classes split into six each of the two converse outdegree profiles (1,2,3,4,4,4,5,5) and (2,2,3,3,3,4,5,6). This is an equality of integer-valued polynomials, not only a congruence: at order eight the polynomial is monic, even, and has constant term zero, so the first three values determine it. In particular the least Hamilton count among strong seven-blind classes at this order is 77, with four realizations.

## Exhaustive replay and why it is complete

Start with the unique one-vertex class, and to each representative append a vertex with every possible incident orientation. Every n-vertex tournament deletes to some representative of order n−1; relabeling its old vertices lifts the new incident pattern to one of these extensions. To avoid reliance on a fingerprint, canonicalize by **every** vertex order nondecreasing in outdegree, retaining the smallest encoding of the oriented adjacency. Isomorphic objects necessarily give the same minimum, and two given orderings attaining the same encoding define an isomorphism. For a representative, the number of its orders attaining that minimum is exactly its automorphism order. This produces 1,2,4,12,56,456,6880 classes at orders 2 through 8. A two-direction reachability check restricts to strong ones.

The [Rédei–Berge port expansion](https://arxiv.org/abs/2307.05569) makes the order-eight polynomial even and monic, with triangle term 2t k^6. For seven-blindness, the triangle count is divisible by seven (sum nonzero port residues, or use the root fingerprint), and k=1,2,3 exhaust the nonzero signs. To obtain the full fixed divisor take the gcd at k=1,…,8: successive finite differences give the Newton coefficients, hence these values and P_0=0 determine divisibility at all integer arguments. Counts are obtained by exact subset path DP and ordered subset convolution.
```js

function enumerateBoard(a){
 const n=a.length,N=1<<n,F=N-1;
 const h=new Float64Array(N),dp=new Float64Array(N*n);h[0]=1;
 for(let i=0;i<n;i++){
   if(a[i]>>i&1)throw Error("loop");
   for(let j=i+1;j<n;j++)if((((a[i]>>j)^(a[j]>>i))&1)!==1)throw Error("arc");
   dp[(1<<i)*n+i]=1;
 }
 for(let S=1;S<N;S++)for(let B=S;B;B&=B-1){
  const v=31-Math.clz32(B&-B),x=dp[S*n+v];h[S]+=x;
  for(let Y=a[v]&~S;Y;Y&=Y-1){const m=Y&-Y;dp[(S|m)*n+31-Math.clz32(m)]+=x;}
 }return Array.from(h,BigInt);
}
function strong(a){
 const n=a.length,F=(1<<n)-1;
 const b=a.map((x,i)=>F^x^(1<<i));
 return [a,b].every(L=>{
   let r=1;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(r>>j&1)r|=L[j];
   return r===F;
 });
}
function covers(h,K){
 let a=h,F=h.length-1, out=[h[F]];
 for(let k=2;k<=K;k++){
   a=a.map((_,S)=>{let t=0n;for(let U=S;;U=(U-1)&S){t+=a[U]*h[S^U];if(!U)break;}return t;});
   out.push(a[F]);
 }return out;
}

const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function canon(a,withAuto=false){
 const n=a.length,ds=a.map(pc), groups=[...ds].sort((x,y)=>x-y),ord=[];
 const lists=Array(n).fill(0);for(let i=0;i<n;i++)lists[ds[i]]|=1<<i;
 let least=Infinity,multip=0;
 function go(i,seen,w){
  if(i===n){if(w<least)least=w,multip=1;else if(w===least)multip++;return;}
  for(let s=lists[groups[i]]&~seen;s;s&=s-1){
   const u=31-Math.clz32(s&-s);let z=w;
   for(let j=0;j<i;j++)z=(z<<1)|((a[ord[j]]>>u)&1);
   ord[i]=u;go(i+1,seen|(1<<u),z);
  }
 }
 go(0,0,0);return withAuto?[least,multip]:least;
}
function next(pool){
 const out=new Map(),n=pool[0].length,N=1<<n;
 for(const a of pool)for(let m=0;m<N;m++){
  const b=a.map((v,i)=>v|(((m>>i)&1)<<n));b.push((N-1)^m);
  const k=canon(b);if(!out.has(k))out.set(k,b);
 }
 return [...out.values()];
}
const P=[],rows=[];let T=[[0]];
for(let n=2;n<=8;n++){T=next(T);P.push(T.length);}
if(P.join()!=="1,2,4,12,56,456,6880")throw Error("classes");
for(const a of T){
 if(!strong(a))continue;
 const n=a.length;let t=n*(n-1)*(n-2)/6;for(const v of a){const s=pc(v);t-=s*(s-1)/2;}
 if(t%7)continue;
 const h=enumerateBoard(a);if(h.at(-1)%7n)continue;
 const v=covers(h,3);if(v.some(x=>x%7n))continue;
 const r=covers(h,n),gcd=(x,y)=>y?gcd(y,x%y):x,G=r.reduce(gcd,0n);
 const aut=canon(a,true)[1];
 rows.push({a,t,H:Number(h.at(-1)),P2:Number(v[1]),P3:Number(v[2]),G:Number(G),aut});
}
rows.sort((x,y)=>x.H-y.H||x.t-y.t||x.P2-y.P2);
if(rows.length!==33)throw Error("strong 7 classes");
const group=key=>rows.reduce((a,r)=>(a[r[key]]=(a[r[key]]||0)+1,a),{});
const seen={};
for(const r of rows){const k=[r.H,r.P2,r.P3,r.G].join();(seen[k]??=[]).push(r);}
const table=Object.entries(seen).map(([k,v])=>[k,v.length,v.map(r=>r.aut)]);
const max=rows.filter(r=>r.G===315),score={};
for(const r of max){const s=r.a.map(pc).sort().join("");score[s]=(score[s]||0)+1;}
if(max.length!==12||max.some(r=>r.aut!==1)||score["12344455"]!==6||
   score["22333456"]!==6||rows[0].H!==77)throw Error("spectrum");
console.log({P,H:group("H"),gcd:group("G"),aut:group("aut"),table,score});

```
