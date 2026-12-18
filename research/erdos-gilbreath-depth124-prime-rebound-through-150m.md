# Genuine depth-124 Gilbreath rebound through 150 million

Extend the [30-million census](https://github.com/eliottcassidy2000/abstract-structures/blob/ec31cab42a5fb779fbd83e8d4fd7574cc4a53964/abstract-concepts/gilbreath-depth118-actual-prime-cooling-rebound-census.md) and [100-million census with two recovery branches](https://github.com/eliottcassidy2000/math/blob/3aad221fb8ebd5055566ba517f848862ab9e5aa2/research/gilbreath-depth122-recovery-two-branches-100m-census.md). Use actual consecutive odd primes and classify each half-gap prefix apex at lengths 123,124,125,126 as cool if it is 0 or 1.

Among 8,444,269 complete 127-prime blocks through 150,000,000, exactly **1,084** go cool to hot at length 124. All cool again on the next append, but just **650** stay cool at 126. The largest length-124 rebound among them is now **26**, up from 21. Its block starts at 110,216,801 and ends at 110,219,423. The four apices are **(0,26,1,24)**. The last five primes are 110,219,341; 110,219,387; 110,219,393; 110,219,413; 110,219,423. All results here concern the single length-124 moving-window transition, not the distinguished prime-2 wall. [Later lengths can have multi-append hot runs](https://github.com/eliottcassidy2000/math/blob/41ee52ae17d79640cb1a6a46e675565d70b0ae46/research/gilbreath-actual-prime-cooling-first-returns-depth512.md).

## Why the fourth horizon reheats

The record block's first four entries after 122 differences are **(0,26,1,1)**. More generally let those four entries be (A,B,C,D) where A,C,D are in {0,1} and B≥4. One and two more differences give the second and third apices B−A and |C−A|. The fourth is exactly

    B − C − |D−C| − |C−A|.

Indeed the first row of those differences is (B−A,B−C,|D−C|); the second is (|C−A|,B−C−|D−C|). The right second-row entry is at least 2, so the last difference has the displayed sign. An isolated high entry in a cool background therefore guarantees immediate cooling but forces the apex back above one at the fourth horizon whenever B≥5. This is the low recovery branch with an additional cool fourth input, not a probabilistic estimate. It explains the record's rapid return to height 24 despite a height-one third apex and small final half-gaps 10 and 5.

## Replay

All sixteen cool-mask counts in binary order are

    454,63,0,563,12,3,0,155,0,0,434,650,361,51,377,8441146.

An odd-only Eratosthenes sieve provides every odd prime in range. The right edge is updated in ascending depth so the temporarily saved entry belongs to the preceding right edge. The circular buffers retain the needed nested horizons and physical prime labels. The code also checks each new record by an independently built full finite difference triangle.

```js
function run(B){
const c=new Uint8Array((B>>1)+1);for(let p=3;p*p<=B;p+=2)if(!c[p>>1])for(let q=p*p;q<=B;q+=2*p)c[q>>1]=1;
const d=new Int32Array(126), pb=new Int32Array(256), h=new Int32Array(16), counts=Array(16).fill(0), cuts=[];
let last=0,n=-1,max=-1, best=null, firstDouble=null, firstCCC=null;const series=[30_000_000,60_000_000,100_000_000,150_000_000];let ci=0;
for(let p=3;p<=B;p+=2){if(c[p>>1])continue;
if(p>series[ci]){cuts.push([series[ci++],n+1,counts.slice()]);}
n++;pb[n&255]=p;if(!last){last=p;continue;}let v=(p-last)>>1;last=p;
for(let j=0,K=Math.min(n,126);j<K;j++){const u=d[j];d[j]=v;v=Math.abs(v-u);}
const z=(n&3)*4;for(let j=0;j<4;j++)h[z+j]=d[122+j];
if(n<126)continue;const H=[h[((n-3)&3)*4],h[((n-2)&3)*4+1],h[((n-1)&3)*4+2],h[z+3]];
const k=H.reduce((s,x)=>2*s+Number(x<=1),0);counts[k]++;
if((k&12)!==8)continue;
const witness=()=>{const P=Array.from({length:127},(_,i)=>pb[(n-126+i)&255]);
const G=P.slice(1).map((x,i)=>(x-P[i])/2);const K=[123,124,125,126].map(L=>{let a=G.slice(0,L);while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];});
if(String(K)!==String(H))throw Error("bad direct replay");return {first:P[0],last:p,h:H,lastFive:P.slice(-5)};};
if(H[1]>max){max=H[1];best=witness();}
if(H[2]>1&&!firstDouble)firstDouble=witness();
if(H[2]<=1&&H[3]<=1&&!firstCCC)firstCCC=witness();
}
return {B,primeCount:n+1,counts, cuts,max,best,firstDouble,firstCCC};}
console.log(run(150_000_000));
```
