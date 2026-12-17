# The full quartic intercept fingerprint is four independent six-state coordinates

The [eight-read certificate](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md) detects whether *some* intercept fails. Instead retain the entire 2,145-bit pass/fail vector. Among the 2^16 hidden markings this vector has exactly **6^4 = 1,296 distinct values**. It does not identify every individual mark. A **12-phase fixed bank** identifies the entire observable fingerprint, versus eight phases just to test global legality. The information lower bound for fingerprint identification is 11.

Pair the four opposed request pairs. In pair i the four bits, from low to high in the binary encoding below, are: duplicate left owner, duplicate right owner, request left offset, request right offset. The observable local state is

| State | Local masks decoded as numbers |
| ---: | --- |
| 0 | 0, 1, 2, 3, 4, 6, 8, 9 |
| 1 | 5 |
| 2 | 7 |
| 3 | 10 |
| 4 | 11 |
| 5 | 12, 13, 14, 15 |

Two full markings have identical intercept fingerprints **if and only if** their four local states agree. This does not say each individual phase test factors: phases can enforce genuine joint interactions. It says that these four coordinates together are exactly the quotient seen by all tests.

The local mask classes have cardinalities 8,1,1,1,1,4. The complete size distribution follows: the number of fingerprint fibers of size 2^j is the coefficient of x^j in (4+x²+x³)^4. In particular 256 fingerprints have one marking each, and there is one fiber of size 4,096. The all-pass fiber is 8^4=4,096 markings; its 81 maximal markings were counted in the earlier legality proof.

## Named 12-read bank and distance

Use three intercepts per pair, in this order:
```
(64,94,154), (62,92,152), (58,88,148), (56,86,146).
```
In each triple the sets of passing local states are encoded by masks 11,25,7 respectively. Their three-bit words are distinct for all six states, independent of the other three coordinates. Thus the bank reconstructs the full fingerprint, not just legality.

Across all 2,145 intercepts, the exact minimum Hamming distance between distinct fingerprints is **15**, attained by 1,260 unordered fingerprint pairs. The census below weights phases with identical shift sets by their multiplicities. Consequently even full fingerprint identification, not just legality, tolerates every mixture of e wrong and s erased reports with 2e+s<=14 if all phases are read; beyond that, full phase access cannot guarantee recovery. No optimal smaller noisy bank is asserted here.

## Exact replay

Build the 224 shifts using the original certificate's normalization, then compress the shift masks to their 36 distinct values. At each phase record which of those masks is available. A marking passes iff it is contained in at least one available mask. There are 579 distinct availability signatures on 2,145 phases. This grouping is used to run the exhaustive comparison without discarding multiplicities.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);

const M=[...new Set(shifts.map(a=>a[1]))], pos=new Map(M.map((a,i)=>[a,1n<<BigInt(i)]));
const phase=new Map();
for(let b=0;b<2145;b++){
 let m=0n;
 for(const [s,z] of shifts)if(P.every((p,i)=>V[i].has(mod(s-b,p))))m|=pos.get(z);
 if(!phase.has(m))phase.set(m,[]);phase.get(m).push(b);
}
const live=[...phase.keys()], wt=[...phase.values()].map(a=>a.length);
const wh=new Map();[...phase.values()].forEach((a,i)=>a.forEach(b=>wh.set(b,i)));
const cls=[0,0,0,0,0,1,0,2,0,0,3,4,5,5,5,5];
const F=new Map(), back=new Map(), bank=[[64,94,154],[62,92,152],[58,88,148],[56,86,146]];
for(let a=0;a<65536;a++){
 let avail=0n;M.forEach((b,i)=>{if((a&b)===a)avail|=1n<<BigInt(i);});
 let sign=0n;live.forEach((b,i)=>{if(b&avail)sign|=1n<<BigInt(i);});
 const t=Array.from({length:4},(_,i)=>cls[((a>>i)&1)|((a>>(i+4)&1)<<1)|((a>>(i+8)&1)<<2)|((a>>(i+12)&1)<<3)]);
 const key=t.join('');
 if((F.has(key)&&F.get(key)!==sign)||(back.has(sign)&&back.get(sign)!==key))throw Error('not exact');
 F.set(key,sign);back.set(sign,key);
 bank.forEach((B,i)=>B.forEach((b,j)=>{
  if(Number(sign>>BigInt(wh.get(b))&1n)!==([11,25,7][j]>>t[i]&1))throw Error('bank');
 }));
}
if(F.size!==1296||live.length!==579)throw Error('census');
const X=[...F.values()], n=Math.ceil(wt.length/8), bytes=new Uint8Array(n*X.length), W=new Uint16Array(256*n);
for(let i=0;i<X.length;i++)for(let j=0;j<n;j++)bytes[i*n+j]=Number(X[i]>>BigInt(8*j)&255n);
for(let j=0;j<n;j++)for(let a=1;a<256;a++)for(let k=0;k<8;k++)if(a>>k&1)W[j*256+a]+=wt[j*8+k]??0;
let min=2146,pairs=0;
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
 let d=0;for(let k=0;k<n&&d<=min;k++)d+=W[k*256+(bytes[i*n+k]^bytes[j*n+k])];
 if(d<min){min=d;pairs=0;}if(d===min)pairs++;
}
if(min!==15||pairs!==1260)throw Error('distance');
```

This is an exact finite observable quotient. It does not count stop locations in j, actual prime occurrences, or determine the original 16 marked bits within a fingerprint fiber.
