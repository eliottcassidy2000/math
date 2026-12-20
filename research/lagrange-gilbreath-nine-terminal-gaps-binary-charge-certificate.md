# Nine terminal gaps: a finite Gilbreath binary-charge certificate

Fix the actual consecutive odd-prime half-gaps through **80,420,113**, then append nine arbitrary positive integer half-gaps at most **8,192**. At depth **148,213** all cells in the appended cone have become binary; the old portion has already become binary. At the full apex (depth **4,692,527** in the normalized half-gap array) the value is exactly **1 XOR the nine input parities**. In particular every tuple of nine positive even half-gaps at most 8,192 gives 1. More generally precisely half the 8,192⁹ tuples give 1. The appended endpoints are synthetic; this is not a prime-gap bound or an infinite-wall result.

With eight rather than nine appended sites, the all-even tuple gives apex **0** instead. The eight-site formula retains only sites 2,4,6,8. The change is a Pascal address effect, not an arithmetic distinction between even and odd primes.

## Finite charge argument

Extend the [two-terminal parity envelope](https://github.com/eliottcassidy2000/math/blob/c5cd0587f64907d9b6da8b3ed11b4d317fa968f9/research/lagrange-gilbreath-full-apex-two-gap-sharp-parity-envelope.md) beyond two unknown magnitudes by asking only when the unknown cone is binary, not reconstructing the magnitudes before that. Absolute difference at nonnegative sites keeps their maximum at most the previous maximum. The actual fixed tape has maximum half-gap 110, so when the appended gaps are at most B≥110 the entire array is bounded by B.

Once a site's immediate left neighbor is binary forever, zeros leave its magnitude unchanged. Every left-neighbor 1 decreases the value by one until it is in {0,1}. Thus **B−1 ones** after the predecessor becomes binary suffice. In the fixed ancestry the starting left diagonal is binary forever from depth 16: the integer collar and binary row 174 were verified in the full-apex replay. Prefix inheritance applies to the ancestry ending one prime earlier. Once every unknown site clears, the whole surviving row computes by XOR and stays binary.

Parity is available even while a site is hot. For the appended site j (zero-based), its parity at time t differs from the all-even tape by XOR of the initial subset with coefficients binom(t,j−i) mod 2. For nine sites the relative term depends only on t mod 16. Precount the all-even parity in each of those sixteen lanes and use the live prefix count to locate the required B−1 ones, by binary search. This audit never constructs the synthetic integer triangles.

| B | Sufficient clearing depth for all 512 parity patterns | Depth for the all-even pattern |
|---:|---:|---:|
| 128 | 2444 | 2356 |
| 512 | 9474 | 9369 |
| 2048 | 37528 | 36769 |
| 8192 | 148213 | 147721 |

The depths are exact for the stated charge scheduling test, not asserted sharp for the nonlinear triangles. A hostile transfer is a zero left boundary with an even hot value: the parity report alone does not force cooling, since the actual charges never arrive.

## Replay

The script computes the local old diagonal and verifies its needed prefix. Binary persistence on the remaining old portion uses the [pinned full-apex verification of row 174](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md). The final apex parity is checked directly by enumerating the submasks of its Pascal address on the original tape, before the clearing test is applied.

```js
const got=(()=>{
const Z=80420113,D=174,N0=4692519,MAX=180000,C=16;
const sieve=new Uint8Array((Z>>1)+1);sieve[0]=1;
for(let p=3;p*p<=Z;p+=2)if(!sieve[p>>1])for(let q=p*p;q<=Z;q+=2*p)sieve[q>>1]=1;
const g=new Uint8Array(N0);let n=0,last=3,M=0;
for(let p=5;p<=Z;p+=2)if(!sieve[p>>1]){const x=(p-last)/2;if(x>255)throw Error("type");g[n++]=x;last=p;M=Math.max(M,x);}
if(n!==N0||last!==Z)throw Error("anchor");
const ap=[];
for(let m=1;m<=12;m++){
 const d=n+m-1;let b=0;for(let s=d;;s=(s-1)&d){if(s<n)b^=g[s]&1;if(!s)break;}
 let mask=0;for(let j=0;j<m;j++)if(((n+j)&d)===(n+j))mask|=1<<j;ap.push([m,d,b,mask]);
}
let a=g.slice(-MAX),E=[];let l=a.length;
for(let t=0;t<D;t++){E.push(a[l-1]);for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);l--;}
if(E.slice(C).some(e=>e>1)||a.subarray(0,l).some(e=>e>1))throw Error("integer collar");
const H=a.slice(0,l).reverse();
for(let k=1;k<l;k*=2)for(let j=k;j<l;j+=2*k)for(let i=j;i<Math.min(j+k,l);i++)H[i]^=H[i-k];
for(const h of H)E.push(h);


const m=9,R=16;
const bits0=Array.from({length:m},()=>new Uint8Array(MAX)),u=new Uint8Array(m);
for(let t=0;t<MAX;t++){for(let j=0;j<m;j++)bits0[j][t]=u[j];for(let j=m-1;j>=0;j--)u[j]^=j?u[j-1]:E[t]&1;}
const P=bits0.map(row=>Array.from({length:R},(_,r)=>{const n=Math.floor((MAX-1-r)/R)+1,A=new Int32Array(n+1);for(let b=0;b<n;b++)A[b+1]=A[b]+row[b*R+r];return A;}));
const F=P.map((Q,j)=>Array.from({length:1<<(j+1)},(_,mask)=>Array.from({length:R},(_,r)=>{let b=0;for(let i=0;i<=j;i++)if(((j-i)&r)===j-i)b^=mask>>i&1;return b;})));
const EP=new Int32Array(MAX+1);for(let t=0;t<MAX;t++)EP[t+1]=EP[t]+(E[t]&1);
function charge(j,mask,t){if(j<0)return EP[t];let s=0;for(let r=0;r<R;r++){let b=(t+R-1-r)>>4;s+=F[j][mask&((1<<(j+1))-1)][r]?b-P[j][r][b]:P[j][r][b];}return s;}
function axisFast(B,mask){let t=C,T=[];
  for(let j=0;j<m;j++){let goal=charge(j-1,mask,t)+B-1,lo=t,hi=MAX;if(charge(j-1,mask,hi)<goal)throw Error("range");
   while(lo<hi){let s=(lo+hi)>>1;if(charge(j-1,mask,s)<goal)lo=s+1;else hi=s;}
   T.push(t=hi);
  }return T;
}
const tests=[];
for(const B of [128,512,2048,8192]){
 let stop=Array.from({length:m},()=>({max:0,mask:0}));
 for(let s=0;s<(1<<m);s++){const Q=axisFast(B,s);for(let j=0;j<m;j++)if(Q[j]>stop[j].max)stop[j]={max:Q[j],mask:s};}
 tests.push({B,allEven:axisFast(B,0),stop});
}
return {n,M,ap,tests};
})();
if(JSON.stringify(got)!=="{\"n\":4692519,\"M\":110,\"ap\":[[1,4692519,0,1],[2,4692520,1,2],[3,4692521,1,6],[4,4692522,0,10],[5,4692523,0,30],[6,4692524,0,34],[7,4692525,0,102],[8,4692526,0,170],[9,4692527,1,511],[10,4692528,1,512],[11,4692529,1,1536],[12,4692530,1,2560]],\"tests\":[{\"B\":128,\"allEven\":[273,538,800,1046,1341,1585,1847,2072,2356],\"stop\":[{\"max\":273,\"mask\":0},{\"max\":538,\"mask\":0},{\"max\":800,\"mask\":0},{\"max\":1057,\"mask\":7},{\"max\":1362,\"mask\":15},{\"max\":1619,\"mask\":31},{\"max\":1901,\"mask\":63},{\"max\":2157,\"mask\":63},{\"max\":2444,\"mask\":255}]},{\"B\":512,\"allEven\":[1056,2134,3158,4206,5280,6284,7333,8346,9369],\"stop\":[{\"max\":1056,\"mask\":0},{\"max\":2134,\"mask\":0},{\"max\":3158,\"mask\":0},{\"max\":4207,\"mask\":6},{\"max\":5280,\"mask\":0},{\"max\":6318,\"mask\":16},{\"max\":7371,\"mask\":22},{\"max\":8409,\"mask\":86},{\"max\":9474,\"mask\":86}]},{\"B\":2048,\"allEven\":[4190,8330,12332,16328,20530,24494,28567,32746,36769],\"stop\":[{\"max\":4190,\"mask\":0},{\"max\":8330,\"mask\":0},{\"max\":12496,\"mask\":2},{\"max\":16599,\"mask\":2},{\"max\":20739,\"mask\":6},{\"max\":25012,\"mask\":22},{\"max\":29186,\"mask\":22},{\"max\":33357,\"mask\":22},{\"max\":37528,\"mask\":22}]},{\"B\":8192,\"allEven\":[16498,32871,49210,65492,81925,98279,114841,131257,147721],\"stop\":[{\"max\":16498,\"mask\":0},{\"max\":32886,\"mask\":1},{\"max\":49298,\"mask\":2},{\"max\":65724,\"mask\":5},{\"max\":82282,\"mask\":3},{\"max\":98807,\"mask\":19},{\"max\":115340,\"mask\":50},{\"max\":131800,\"mask\":50},{\"max\":148213,\"mask\":50}]}]}")throw Error(JSON.stringify(got));
```
