# Two locally optimal Paley read banks glue to every optimal two-error bank

The [Paley-torus sparse physical bank census](https://github.com/eliottcassidy2000/math/commit/e0705d8b6ee8c034606aa6cffe588f5f9c103ed1) gives 140 optimal twelve-edge banks at distance 3 and 21 optimal nineteen-edge banks at distance 5. Keep their physical edge names when combining a pair of twelve-edge banks (read a shared edge only once).

**Every optimal two-error bank is the union of two optimal one-error banks in exactly 34 unordered ways.** For example, omit 03 and 04 from the combined bank. One constituent omits {02,03,04,05,12,23,24,34,35}; the other omits {01,03,04,06,14,25,26,36,56}. Each individually has distance 3. Their omission intersection is exactly {03,04}.

The complete union distribution is:

| Number of reads in the union | Distance 3 | Distance 4 | Distance 5 | Distance 6 |
|---:|---:|---:|---:|---:|
| 13 | 126 | 0 | 0 | 0 |
| 14 | 441 | 0 | 0 | 0 |
| 15 | 630 | 126 | 0 | 0 |
| 16 | 819 | 798 | 0 | 0 |
| 17 | 252 | 1932 | 0 | 0 |
| 18 | 21 | 3087 | 0 | 0 |
| 19 | 0 | 273 | 714 | 0 |
| 20 | 0 | 0 | 420 | 0 |
| 21 | 0 | 0 | 0 | 91 |

Overlap size is not sufficient: at nineteen edges, 273 pairs still have only distance 4, while 714 reach 5. A combined bank is evaluated on the essential dual cycles using the original edge labels, not by adding the distances of its constituents. By affine relabeling, the 21 optimal two-error banks are transitive, so the total 714 optimal decompositions already implies multiplicity 34. The replay verifies it directly as well.

```js
const replay=()=>{
const V=7, mod=x=>(x%7+7)%7, faces=[], ed=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)ed.push([i,j]);
const ix=(a,b)=>ed.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
for(let s=0;s<7;s++)faces.push([s,mod(s+1),mod(s+3)]);
for(let s=0;s<7;s++)faces.push([s,mod(s+3),mod(s+2)]);
const P=[[0,6,5],[0,6,3]].map(T=>ed.map(([a,b])=>T.some((v,i)=>v===a&&T[(i+1)%3]===b)?1:T.some((v,i)=>v===b&&T[(i+1)%3]===a)?-1:0));
const G=faces.map((F,i)=>F.map((a,k)=>{const b=F[(k+1)%3],j=faces.findIndex((H,l)=>l!==i&&H.includes(a)&&H.includes(b)),id=ix(a,b),z=a<b?1:-1;return [j,id,z*P[0][id],z*P[1][id]];}));
const U=new Map;const cyc={};const hist={};
for(let s=0;s<14;s++){
 const go=(v,vis,M,u,w,L,first)=>{
 for(const [x,id,a,b] of G[v]){
   if(x===s&&L>=6&&v>first){const mask=M|(1<<id),p=u+a,q=w+b;cyc[L]=(cyc[L]??0)+1;if(p||q){const gcd=(u,v)=>v?gcd(v,u%v):u;if(gcd(Math.abs(p),Math.abs(q))!==1)throw Error("primitive");U.set(mask,[p,q,L]);hist[L]=(hist[L]??0)+1;}}
   else if(x>s&&!(vis&(1<<x)))go(x,vis|(1<<x),M|(1<<id),u+a,w+b,L+1,L===1?x:first);
 }
 };go(s,1<<s,0,0,0,1,-1);
}
const pop=new Uint8Array(1<<21);for(let x=1;x<pop.length;x++)pop[x]=pop[x>>1]+(x&1);

const A=[],B=[];
for(let x=0;x<pop.length;x++){
 if(pop[x]===9&&[...U.keys()].every(c=>pop[c&~x]>=3))A.push(x);
 if(pop[x]===2&&[...U.keys()].every(c=>pop[c&~x]>=5))B.push(x);
}
const h={},decomp=new Map(B.map(x=>[x,0]));
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const x=A[i]&A[j];let d=Infinity;
 for(const c of U.keys())d=Math.min(d,pop[c&~x]);
 const k=[21-pop[x],d].join();h[k]=(h[k]??0)+1;
 if(decomp.has(x))decomp.set(x,decomp.get(x)+1);
}
if(A.length!==140||B.length!==21||[...decomp.values()].some(x=>x!==34)||
 JSON.stringify(h)!=="{\"17,3\":252,\"15,3\":630,\"16,3\":819,\"14,3\":441,\"16,4\":798,\"17,4\":1932,\"13,3\":126,\"18,4\":3087,\"19,5\":714,\"19,4\":273,\"20,5\":420,\"15,4\":126,\"21,6\":91,\"18,3\":21}")throw Error("union census");
return h;
};
replay();

```
