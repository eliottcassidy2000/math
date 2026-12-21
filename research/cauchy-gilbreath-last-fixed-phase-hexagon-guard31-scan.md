# Remaining original fixed-phase hexagon tape: guard-31 scan

Separate from the [completed fixed-phase theta](https://github.com/eliottcassidy2000/math/blob/df6b810fe25c3642d68269f9b759fc454676f8c5/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md), the remaining original hexagon word 3623615436 has retained offsets 0,6,18,22,28,40,42,52,60,66,78. In phase 271 mod 2310 the only omitted wheel offsets are 10,12,36,46,76.

I scanned the subset of roots x=271+2310j with 2,500,000,000≤j<1,000,000,000,000 in which all five omissions are guarded by primes at most 31 and all retained offsets survive the same small primes. There are exactly 11,116 qualifying classes modulo 86,822,723 on j, and 127,710,923 such indices in this interval. Sieving retained sites through 2,000 leaves 28,053 indices. None passes the base-two Fermat test at all eleven retained sites. Hence **none of these guard-31 roots** realizes the tape. This is not exhaustive over the entire root interval: omitted sites can instead be composite with larger least prime factors.

The CRT class count is independently reproduced by a 32-state union count: start with mass one at the empty five-bit guard mask, and at each p in (13,17,19,23,29,31) sum over residues avoiding retained offsets, unioning the covered holes. At successive primes the mass in the full mask is 0,0,0,13,304,11116.

```js
const search=(lo,hi)=>{
const M=2310,B=271,S=[0,6,18,22,28,40,42,52,60,66,78],H=[10,12,36,46,76],pr=[];
for(let p=2;p<=2000;p++)if(pr.every(q=>p%q!==0))pr.push(p);
const steps=[];let base=1,L=[[0,0]];
for(let p of pr){if(p<=11)continue;let inv=1;while(inv*M%p!==1)inv++;let hole=new Uint8Array(p),block=new Uint8Array(p);
for(let s of S)block[(p-(B+s)%p)*inv%p]=1;
for(let i=0;i<H.length;i++)hole[(p-(B+H[i])%p)*inv%p]|=1<<i;
if(p<=31){let next=[];for(let a=0;a<p;a++)for(let [j,h] of L){let k=j+base*a,z=k%p;if(!block[z]){let v=h|hole[z];if(p<31||v===31)next.push([k,v]);}}base*=p;L=next;}
else steps.push([p,block]);}
const R=L.map(e=>e[0]),counts=[0,0,0],hits=[];
function pp(x){const n=BigInt(x);let b=2n,a=1n,k=n-1n;for(;k;k>>=1n,b=b*b%n)if(k&1n)a=a*b%n;return a===1n;}
function prime(x){if(x%2===0)return x===2;for(let p=3;p*p<=x;p+=2)if(x%p===0)return false;return true;}
for(let off=Math.floor(lo/base)*base;off<hi;off+=base)outer:for(let a of R){let j=off+a;if(j<lo)continue;if(j>=hi)break;counts[0]++;for(let [p,b] of steps)if(b[j%p])continue outer;counts[1]++;const x=B+M*j;for(const s of S)if(!pp(x+s))continue outer;counts[2]++;if(S.every(s=>prime(x+s)))hits.push({x,j,guards:H.map(h=>pr.find(p=>p<=31&&(x+h)%p===0))});}
return {lo,hi,base,classes:R.length,counts,hits};};
const r=search(2500000000,1000000000000);
if(JSON.stringify(r)!=="{\"lo\":2500000000,\"hi\":1000000000000,\"base\":86822723,\"classes\":11116,\"counts\":[127710923,28053,0],\"hits\":[]}")throw Error("guard scan");
```
