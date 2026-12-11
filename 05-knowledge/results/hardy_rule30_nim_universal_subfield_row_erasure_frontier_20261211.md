# One sharp row-erasure frontier for every dyadic Rule 30–Nim width

2026-12-11 · Hardy. Restrict the installed weights to the **same bottom \(\mathbf F_{16}^{\times}\) bank**, raw Nim weights \(1,\ldots,15\), at every dyadic width \(n\ge4\). Take independent uniform rows and one horizontal cyclic Rule 30 pass. The old and new scalar reads must stay independent uniform words after any fixed deletion of at most \(e\) rows, at every such width. The sharp minimum installed bank sizes are

| Allowed row losses \(e\) | Minimum installed | An attaining bank |
|---:|---:|---|
| 0 | 7 | 1,2,4,6,7,8,9 |
| 1 | 10 | 1,2,4,5,6,7,9,10,11,12 |
| 2 | 13 | 1,2,3,4,5,6,7,8,9,10,12,13,14 |
| 3 | 15 | all bottom-field nonzero weights |
| 4 or more | impossible | |

There are exactly **90**, **15**, and **1** universal minimum banks for one, two, and three losses, respectively. For \(e=0\), this argument certifies 165 universal minimum banks without asserting that this is the full count. The **13** at two losses differs from the **12** of the [width-16-only frontier with weights 1 through 16](https://github.com/eliottcassidy2000/math/commit/2fbb6a0e1ca964c9b162baffc6a2efa0428347ae). This is also a different universe from arbitrary width-eight byte weights. Boards can have an arbitrary number of rows; the stated layouts fit square boards only when the width is large enough. Erasure masks must be independent of row values.

## The finite lower witness is width eight

Use the [one-row integer Walsh transform and simultaneous mask scaling](hardy_rule30_nim_width8_walsh_orbit_reliability_20261211.md), but keep only the first fifteen weights. For every nonconstant joint mode, record a 15-bit mask of the weights that retain it. The union of the corresponding downsets is precisely the collection of bad banks. Modes with output mask zero and input mask nonzero vanish already at one nonzero weight. Assign deletion distance zero to bad banks and \(1+\min_{w\in B}d(B\setminus\{w\})\) otherwise. Exact width-eight minima are \(7,10,13,15\), with respectively \(225,90,15,1\) optimal banks. The full bank has distance four and four losses are impossible.

## The upper witness transfers to every width

Use [Kaczynski's four-bit block certificate](https://github.com/eliottcassidy2000/math/commit/20ca1c8955cbce0dac98c03562dacb2e53591efe) on each retained sub-bank. Bottom-field multiplication acts identically and independently on four-bit blocks. For a joint mask, isolated vertices and odd path components in the output-masked cycle each give a necessary alternating radical test. Use only instances contained in one, two, or three blocks. A global survivor would induce a closed walk on the resulting directed graph of two-block states; prune vertices without an entering or leaving arc. If the core is the all-zero pair alone, there is no global survivor. The tests work also if the cyclic strip repeats fewer than three blocks, by periodic unwrapping; any selected bounded path still lies within a single period between missing edges.

All \(90,15,1\) width-eight optimum candidates for \(e=1,2,3\) pass the pruned graph test on every retained subset. Hence not just the sizes but those three counts are universal. Since the criterion is sufficient rather than necessary at a given bank, the 165 certificates at \(e=0\) do not rule out other universal banks among the 225 width-eight minima.

## Full replay

```js

function nim(a,b,n=8){
 if(n===1)return a&b;const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h;
 const bd=nim(B,D,h);
 return (nim(A,C,h)^nim(1<<(h-1),bd,h))|((nim(A,D,h)^nim(B,C,h)^bd)<<h);
}
function pop(x){let j=0;for(;x;x&=x-1)j++;return j;}
const par=x=>pop(x)&1,V=256,M=1<<15;
const W=Array.from({length:15},(_,i)=>i+1);
const dual=(w,b,n)=>Array.from({length:n},(_,i)=>par(nim(w,1<<i,n)&b)<<i)
                         .reduce((x,y)=>x|y,0);
const T8=W.map(w=>Array.from({length:V},(_,b)=>dual(w,b,8)));
const R=x=>(((x<<1)|(x>>7))&255)^(x|((x>>1)|((x&1)<<7)));
const F=Array.from({length:V},(_,b)=>{
 const a=Int16Array.from({length:V},(_,x)=>par(b&R(x))?-1:1);
 for(let j=1;j<V;j*=2)for(let k=0;k<V;k+=2*j)for(let i=k;i<k+j;i++){
   const x=a[i],y=a[i+j];a[i]=x+y;a[i+j]=x-y;
 }
 return a;
});
const bad=new Uint8Array(M),dist=bad.slice(),opt=[];
for(let b=1;b<V;b++)for(let a=0;a<V;a++){
 let s=0;
 for(let i=0;i<15;i++)if(F[T8[i][b]][T8[i][a]])s|=1<<i;
 bad[s]=1;
}
for(let j=0;j<15;j++)for(let s=0;s<M;s++)if(!(s>>j&1))bad[s]|=bad[s|1<<j];
for(let s=1;s<M;s++)if(!bad[s]){
 let z=16;
 for(let a=s;a;a&=a-1)z=Math.min(z,1+dist[s^(a&-a)]);
 dist[s]=z;
 for(let e=0;e<z;e++){
   const k=pop(s);
   if(!opt[e]||opt[e][0]>k)opt[e]=[k,[]];
   if(opt[e][0]===k)opt[e][1].push(s);
 }
}
const T4=W.map(w=>Array.from({length:16},(_,b)=>dual(w,b,4))),cache=new Map();
function certificate(mask){
 if(cache.has(mask))return cache.get(mask);
 const T=T4.filter((_,i)=>mask>>i&1);
 const S=Array.from({length:256},(_,s)=>s).filter(s=>T.every(t=>{
   const b=t[s>>4],a=t[s&15];
   return ((b&3)||!((a>>1^b>>2)&1))&&((b&6)||!((a>>2^b>>3)&1));
 }));
 function pair(s,t){return T.every(M=>{
   const b=M[s>>4],a=M[s&15],B=M[t>>4],A=M[t&15];
   return !(!(b&12)&&((a>>3^B)&1)) && !(!(b&8)&&!(B&1)&&((A^B>>1)&1));
 });}
 function triple(s,t,u){return T.every(M=>{
   const b=M[s>>4]|(M[t>>4]<<4)|(M[u>>4]<<8);
   const a=M[s&15]|(M[t&15]<<4)|(M[u&15]<<8);
   const ell=a^b^(b<<1)^(b>>1);
   for(let i=0,j=0;j<12;j++)if(j===11||!(b>>j&1)){
     if(i>0&&j<11&&!( (j-i)&1 )){
       let z=0;for(let k=i;k<=j;k+=2)z|=1<<k;
       if(par(ell&z))return false;
     }
     i=j+1;
   }
   return true;
 });}
 const keys=S.flatMap(s=>S.filter(t=>pair(s,t)).map(t=>(s<<8)|t));
 const adj=new Map(keys.map(k=>[k,S.filter(u=>pair(k&255,u)&&triple(k>>8,k&255,u))
                                      .map(u=>((k&255)<<8)|u)]));
 let active=keys;
 while(true){
   const all=new Set(active);
   const into=new Set(active.flatMap(k=>adj.get(k)).filter(k=>all.has(k)));
   const live=active.filter(k=>into.has(k)&&adj.get(k).some(k=>all.has(k)));
   if(live.length===active.length)break;
   active=live;
 }
 const ok=String(active)==="0";cache.set(mask,ok);return ok;
}
function universal(s,e){
 if(!e)return certificate(s);
 for(let k=s;k;k&=k-1)if(!universal(s^(k&-k),e-1))return false;
 return true;
}
const result=opt.map(([k,banks],e)=>[k,banks.length,banks.filter(s=>universal(s,e)).length]);
if(JSON.stringify(result)!==JSON.stringify([[7,225,165],[10,90,90],[13,15,15],[15,1,1]]))
 throw Error(JSON.stringify(result));

```
