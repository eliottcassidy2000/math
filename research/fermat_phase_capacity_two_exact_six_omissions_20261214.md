# Exactly six nonconstant Fermat slots can be omitted at lag-14 capacity two

For fixed-length recovery using only distinct raw slots modulo **274177** and keeping the twelve retained slots, the bank can tolerate **68,359 wrong answers and one flagged erasure** with exactly **274,158 additional slots**, and no smaller such bank works. The same count holds for quotient-only recovery and for all 64 local phases. This is a separate regime from the mixed-prime endpoint and from the no-erasure optimization.

The required distance is 2·68,359+1+1=136,720. The [lag-14 parity and XOR obstruction](https://github.com/eliottcassidy2000/math/commit/67d19f8f90cb7bc2cd3367bdaacc2a618152d0bb) proves that seven **nonconstant** omissions cannot fit the capacity-two ledger. It left a five-to-six bracket. The exact lower-side witness here omits slot zero and the six nonconstant slots
```
175224, 117618, 54417, 150639, 166862, 242218
```
Each of the 64 critical lag-14 pairs loses at most two answers. Exactly 44 pairs lose two, 20 lose one, and 0 lose none. All other pairs started at distance at least 136,758, so they retain more than the target even after all seven omissions. The bank keeps all twelve marked slots. The arithmetic is 274177−12−7=274158. No statement about primality is involved.

```js
const answer=(function(){

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}

const p=274177, o=128, square=new Uint8Array(p);
for(let y=0;y<p;y++)square[y*y%p]=1;
const M=Array.from({length:64},(_,i)=>bits(p,o,i+8,square));

const omitted=[0,175224,117618,54417,150639,166862,242218], retained=B.concat([133547,135026]);
if(omitted.some(k=>retained.includes(k)))throw Error("marked");
const read=(u,k)=>M[u][k>>5]>>>(k&31)&1;
const h=[0,0,0],weights=omitted.map(k=>Array.from({length:64},(_,i)=>read(i,k)^read((i+14)&63,k)).reduce((a,b)=>a+b,0));
for(let i=0;i<64;i++){
 const a=omitted.reduce((s,k)=>s+(read(i,k)^read((i+14)&63,k)),0);
 if(a>2)throw Error("critical overload");h[a]++;
}
let min=p,non=p;
for(let i=0;i<64;i++)for(let j=0;j<i;j++){
 let d=0; for(let t=0;t<M[i].length;t++)d+=pop(M[i][t]^M[j][t]);
 if(i-j!==14&&i-j!==50)non=Math.min(non,d);
 min=Math.min(min,d-omitted.reduce((s,k)=>s+(read(i,k)^read(j,k)),0));
}
if(min!==136720||non!==136758)throw Error("distance");
return {h,weights,min,add:p-retained.length-omitted.length};
})();
if(answer.add!==274158||answer.h.join()!=="0,20,44"||answer.weights.join()!=="0,18,18,18,18,18,18")throw Error("replay");
console.log(answer);
```

## The two witnesses are the two completions of one four-slot core

[Gauss independently found another optimal six-slot witness](https://github.com/eliottcassidy2000/math/commit/f57e06d16f25e1a8ff4fe1489a9c1abf592921cf). Both contain the four omissions 175224, 117618, 54417 and 166862. Fixing that core leaves exactly **two** possible completions, (65077,77129) or (150639,242218); no mixed pair works. The core spends four times 18, leaving total capacity 56. A completion slot weighs at least 18, so each must weigh at most 38. Of the remaining unmarked raw slots with this weight limit, 16 avoid the edges already used twice. Two such slots are compatible exactly when their intersection avoids the edges already used once. The resulting graph consists of two disjoint edges and 12 isolated sites. This describes the fixed core, not all optimal omission banks.

```js
const completions=(function(){


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}

const p=274177, o=128, square=new Uint8Array(p);
for(let y=0;y<p;y++)square[y*y%p]=1;
const M=Array.from({length:64},(_,i)=>bits(p,o,i+8,square));

const core=[175224,117618,54417,166862],keep=B.concat([133547,135026]);
const u=new Uint8Array(64);
const b=(i,k)=>M[i][k>>5]>>>(k&31)&1;
const cut=k=>Array.from({length:64},(_,i)=>b(i,k)^b((i+14)&63,k));
for(const k of core)cut(k).forEach((x,i)=>u[i]+=x);
const H=[];
for(let k=1;k<p;k++)if(!core.includes(k)&&!keep.includes(k)){
 const c=cut(k);
 if(c.reduce((a,b)=>a+b,0)<=38&&c.every((x,i)=>!x||u[i]<2))H.push([k,c]);
}
const E=[];
for(let i=0;i<H.length;i++)for(let j=0;j<i;j++)
 if(H[i][1].every((x,k)=>u[k]+x+H[j][1][k]<=2))E.push([H[j][0],H[i][0]]);
if(H.length!==16||JSON.stringify(E)!=="[[65077,77129],[150639,242218]]")throw Error("completion graph");
return E;
})();
console.log(completions);
```
