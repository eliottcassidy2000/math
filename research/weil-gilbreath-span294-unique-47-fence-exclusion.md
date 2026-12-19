# The new span-294 tape has one 47-fence phase, and no such start through 10²⁴

This tests the explicit longer witness in [Nemenyi's first new span-threshold ambiguity](https://github.com/eliottcassidy2000/math/blob/2aaeb43e4edacaaeddb01c2dc2cd5fd5a5f515f3/research/nemenyi-gilbreath-span-threshold-first-new-ambiguity-fourteen.md) against a necessary actual-adjacency condition. It has 47 marked offsets and 101 unmarked even offsets strictly between its endpoints.

A prime fence chooses one residue for the start at each guard prime, avoiding divisibility of every marked offset while covering every unmarked even offset by at least one guard. Odd offsets are covered by parity. For starts above 47 this guarantees compositeness of all the unmarked offsets, but says nothing about actual primality of the marks. The smallest possible largest guard prime is **47**. At that cap there is **exactly one odd CRT phase**:
```
start ≡ 575631178183548719 mod 614889782588491410.
```
The earlier [two original span-292 fences](https://github.com/eliottcassidy2000/math/blob/fa8dd9c9715d3476ec9ea80924b4ebfba791b6c6/research/nemenyi-gilbreath-cap-ten-frontier-shared-adjacency-fence.md) required guard maxima 53 and 59 in the marked orientation. Thus an extra erasure rival can be *easier* to fence, even while the surviving candidates after prime screening are empty.

There are 1,626,307 starts in the unique phase up to 10²⁴. After sieving the *marked* offsets through 97, just 214 starts remain. At 173 exactly one remains: 615777644175944786653349. Its offset 180 is divisible by 179. Hence **no start up to 10²⁴ with this tape and a complete 47-fence can be an actual consecutive-prime window**. This does not exclude other starts whose intervening composites need factors above 47, other longer tapes, or all larger values.

## Archive comparisons

- The [original shared adjacency fence](https://github.com/eliottcassidy2000/math/blob/fa8dd9c9715d3476ec9ea80924b4ebfba791b6c6/research/nemenyi-gilbreath-cap-ten-frontier-shared-adjacency-fence.md) separates guard assignments from mark screening; both stages are essential here.
- [Littlewood's ordered overlap cutoffs](https://github.com/eliottcassidy2000/math/blob/710e52df279667f14e4a892ba0c1e018a414f46a/research/littlewood-gilbreath-frontier-actual-anchor-separation-and-triplets.md) asks only for coexistence of marked residues. Our unique phase pays for *all* intervening holes, a stricter requirement.
- The [growing CRT model](https://github.com/eliottcassidy2000/math/blob/dbc1721dbe73bb47f1cfe6b5c77d4cc687f1f625/research/weil-gilbreath-growing-crt-geometric-gap-chain.md) samples CRT choices independently; here conditioning on the covering requirement leaves only a single exact joint phase.

## Exact replay

The fence enumeration chooses an uncovered hole, then branches on every unused prime and compatible residue covering it. Any completion has such a prime, so this loses none. Once all holes are covered, expand the free guard choices and deduplicate complete assignments. The subsequent Boolean sieve marks every arithmetic progression of CRT indices for which a marked offset is divisible by a prime. All such marks exceed the testing primes.

```js
const X=[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const holes=Array.from({length:146},(_,i)=>2*i+2).filter(z=>!X.includes(z));
const bit=i=>1n<<BigInt(i), F=bit(holes.length)-1n;
function phases(P){
 const O=P.map((p,j)=>{const live=new Set(X.map(z=>(p-z%p)%p));
  return Array.from({length:p},(_,a)=>a).filter(a=>!live.has(a))
  .map(a=>({a,j,M:holes.reduce((m,z,i)=>(a+z)%p===0?m|bit(i):m,0n)}));});
 const L=holes.map((_,i)=>O.flat().filter(x=>x.M&bit(i)));
 const seen=new Set(),out=new Set(),as=P.map(()=>-1);
 function walk(H,U){
  const key=as.join();if(seen.has(key))return;seen.add(key);
  if(!H){
   function fill(j){if(j===P.length){out.add(as.join());return;}
    if(as[j]>=0){fill(j+1);return;}
    for(const x of O[j]){as[j]=x.a;fill(j+1);}as[j]=-1;}
   fill(0);return;
  }
  let B;for(let i=0;i<holes.length;i++)if(H&bit(i)){
   const a=L[i].filter(x=>U&bit(x.j));if(!a.length)return;
   if(!B||a.length<B.length)B=a;
  }
  for(const x of B){as[x.j]=x.a;walk(H&~x.M,U^bit(x.j));as[x.j]=-1;}
 }
 walk(F,bit(P.length)-1n);return [...out];
}
const A=phases(P);
if(phases(P.slice(0,-1)).length||A.length!==1)throw Error("fence");
let root=1n,M=2n;A[0].split(",").forEach((b,j)=>{const p=BigInt(P[j]);while(root%p!==BigInt(b))root+=M;M*=p;});
if(root!==575631178183548719n||M!==614889782588491410n)throw Error("CRT");
const N=1+Number((10n**24n-root)/M),S=new Uint8Array(N);let rem=N;
const isp=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
for(let p=53;p<=179;p++)if(isp(p)){
 const P0=BigInt(p),a=Number(root%P0),m=Number(M%P0);let inv=1;
 while(inv*m%p!==1)inv++;
 for(const r of new Set(X.map(z=>(p-(a+z)%p)*inv%p)))
  for(let j=r;j<N;j+=p)if(!S[j]){S[j]=1;rem--;}
 if(p===97&&rem!==214||p===173&&rem!==1)throw Error("screen counts");
}
if(N!==1626307||rem)throw Error("screen");
```
