# Exact two-cubic menus in characteristic 31 at the stable 64-clock

[Ramanujan ruled out a single fixed cubic](https://github.com/eliottcassidy2000/math/blob/34a5411746746e8b01a35c289de1771db78fd635/research/ramanujan-lonely-runner-characteristic31-no-single-fixed-cubic.md). Two are sufficient, for example offsets **(1,2) and (3,8)**. Exactly **3,945** unordered pairs of distinct translation classes succeed simultaneously at all primitive roots; **9,756** succeed if only one named root has to be tested. Thus two is also the precise strided optimum at every larger dyadic size by [exact transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md). This does not count arbitrary off-stride menus at those sizes.

## Complete exhaustion rather than marginal counts

At α with α²=3α+1, use two length-16 mask tables in F31². Explicitly alpha has order 64 and the quadratic discriminant 13 is not a square in F31. If m is the plus-sign support, vanishing says its sum of weights is half the total sum of weights. Thus every singleton failure is exactly a bucket match of the two halves, with no prime- or mask-sampling cutoff. Negating the word changes a singleton or a cubic by a global minus sign. Keep bit 15 zero to select one of each pair: there are 2,231,808 relevant masks at this root up to global sign. At each mask, mark every unordered pair of cubic classes that also vanish; unmarked pairs are precisely the successful ones. Direct polynomial evaluation also checks one common bad mask at the named root for every marked pair.

For an arbitrary primitive root α^u, change the index by u in the full 64-term signed sum; this maps the two triples by common multiplication by u and leaves the space of sign words unchanged. After taking the translation classes, only u mod 32 matters: adding 32 to a shift changes a sign but not its vanishing. Therefore check the 16 unit images of the same pair, not independent statistics at different roots. The census leaves 3,945 pairs. The first in lexicographic order is the one given above.

## Exact replay (Node.js)

```js
const p=31,mod=x=>(x%p+p)%p,W=[];let a=1,b=0;
for(let i=0;i<32;i++){W.push([a,b]);[a,b]=[b,mod(a+3*b)]}
if(a!==30||b)throw Error("root");
const C=[];
for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)if(a*32+b===Math.min(a*32+b,(b-a)*32+32-a,(32-b)*32+32-b+a))C.push([a,b]);
const E=[],tg=W.reduce(([a,b],[x,y])=>[mod(a+16*x),mod(b+16*y)],[0,0]);
for(let k=0;k<2;k++){
 const T=new Uint16Array(65536),x=new Uint8Array(65536),y=new Uint8Array(65536);
 for(let i=1;i<65536;i++){const u=i&-i,j=k*16+31-Math.clz32(u);x[i]=mod(x[i^u]+W[j][0]);y[i]=mod(y[i^u]+W[j][1]);}
 for(let i=0;i<65536;i++)T[i]=k?x[i]+p*y[i]:mod(tg[0]-x[i])+p*mod(tg[1]-y[i]);
 E.push(T);
}
const buckets=Array.from({length:p*p},()=>[]);for(let i=0;i<65536;i++)buckets[E[1][i]].push(i);
const n=C.length,out=new Uint32Array(n*n),hits=new Uint16Array(n),S=new Int32Array(32);
let remaining=n*(n-1)/2,words=0;
outer:for(let lo=0;lo<32768;lo++)for(const hi of buckets[E[0][lo]]){
 const m=(hi<<16)|lo;words++;
 for(let s=1;s<32;s++)S[s]=(m>>>s)|(~m<<(32-s));
 let h=0;for(let j=0;j<n;j++){const [a,b]=C[j],v=m^S[a]^S[b];if(E[0][v&65535]===E[1][v>>>16])hits[h++]=j;}
 for(let i=0;i<h;i++)for(let j=i+1;j<h;j++){const k=hits[i]*n+hits[j];if(!out[k]){out[k]=m>>>0;remaining--;}}
 if(!remaining)break outer;
}
function val(x,a,b){const s=i=>((x>>>(i&31)&1)?1:-1)*(i&32?-1:1);let u=0,v=0;for(let j=0;j<32;j++){const k=s(j)*s(j+a)*s(j+b);u+=k*W[j][0];v+=k*W[j][1];}return mod(u)||mod(v);}
let survivors=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const m=out[i*n+j];if(!m)survivors.push([C[i],C[j]]);
 else if(val(m,0,0)||val(m,...C[i])||val(m,...C[j]))throw Error([i,j,m]);
}

function canon(a,b){if(a>b)[a,b]=[b,a];return Math.min(a*32+b,(b-a)*32+32-a,(32-b)*32+32-b+a);}
const idx=new Map(C.map(([a,b],i)=>[a*32+b,i]));
const tr=Array.from({length:16},(_,s)=>C.map(([a,b])=>idx.get(canon(a*(2*s+1)%32,b*(2*s+1)%32))));
const good=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(tr.every(row=>{
 const a=row[i],b=row[j];return !out[Math.min(a,b)*n+Math.max(a,b)];
}))good.push([C[i],C[j]]);
if(words!==2231808||remaining!==9756||good.length!==3945||JSON.stringify(good[0])!=="[[1,2],[3,8]]")throw Error("counts");
console.log(words,remaining,good.length,good[0]);
```
