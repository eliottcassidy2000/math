# The shortest common-wheel trigram pair fails one fixed phase through 29 trillion

The [sharp width-ten, span-176 pair](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md) uses these half-gap words:
```
 A=(1,2,4,6,33,2,4,33,2,1)
 B=(1,2,4,33,2,4,6,33,2,1).
```
They have the same directed trigram inventory and pinned ends, but fail the local leading-one test at depths 4 and 3. Their union is wheel-admissible. I used the common starting class **3,260,687 mod 9,699,690**, choosing the least allowed residue at each prime through 19.

**Exact finite sieve:** among the first 3,000,000 starts in this one common class (last start 29,099,063,560,997), neither word even has all 11 prescribed sites prime. The small-prime sieve leaves just **36** candidate A starts and **30** candidate B starts past the tiny direct prefix. Each of those has a composite on a required site, as verified by a strong probable-prime **rejection**. This use needs no deterministic Miller–Rabin cutoff: a prime cannot be rejected by a base, and no probable prime is accepted as a witness. Thus consecutiveness is not the limiting issue for this single phase and tested range. Other wheel phases or larger starts remain open. This does not challenge Dickson's prediction or the conjecture anchored at 2.

Before sieving, every candidate is an actual integer starting address, not a randomized image of the wheel. At each prime q≤8191 outside the fixed wheel, each required offset removes one residue of the progression index. The exact replay is independent of the [actual common-wheel bigram pair](https://github.com/eliottcassidy2000/math/blob/f3c88244dc2f440d486222d1d1e93a2a0b17292c/research/gilbreath-actual-bigram-alias-common-wheel-through-thirteen.md) and tests a narrower class than the earlier search of several extremal words below 10^11.

```js
function find(g,N){
 const O=[0];for(const x of g)O.push(O.at(-1)+2*x);const set=new Set(O);
 const P=[];for(let q=23;q<=8191;q+=2){let ok=true;for(let d=3;d*d<=q;d+=2)if(q%d===0){ok=false;break;}if(ok)P.push(q);}
 const pow=(x,e,m)=>{let z=1n;for(;e;e>>=1n,x=x*x%m)if(e&1n)z=z*x%m;return z;};
 const is=x=>{if(x<2)return false;for(let q of [2,3,5,7,11,13,17])if(x%q===0)return x===q;let X=BigInt(x),d=X-1n,k=0;for(;!(d&1n);d>>=1n)k++;
  outer:for(let b of [2n,3n,5n,7n,11n,13n,17n]){if(b>=X)continue;let y=pow(b,d,X);if(y===1n||y===X-1n)continue;
   for(let h=1;h<k;h++){y=y*y%X;if(y===X-1n)continue outer;}return false;}return true;};
 const wheel=P.map(p=>{const inv=Number(pow(9699690n,BigInt(p-2),BigInt(p)));return [p,O.map(d=>((p-(3260687+d)%p)*inv)%p)];});
 let tests=0,tuples=0;
 for(const k of Array.from({length:39},(_,i)=>i)){const x=3260687+9699690*k;
  if(O.every(d=>is(x+d))&&Array.from({length:O.at(-1)/2-1},(_,i)=>2*(i+1)).every(d=>set.has(d)||!is(x+d)))return {x,tests,tuples,offsets:O};}
 for(let base=39;base<N;base+=1_000_000){const size=Math.min(1_000_000,N-base),B=new Uint8Array(size);
  for(const [p,R] of wheel){const a=base%p;for(let r of R)for(let k=(r-a+p)%p;k<size;k+=p)B[k]=1;}
  for(let i=0;i<size;i++)if(!B[i]){tests++;let x=3260687+9699690*(base+i);if(!O.every(d=>is(x+d)))continue;tuples++;
   let ok=true;for(let d=2;d<O.at(-1);d+=2)if(!set.has(d)&&is(x+d)){ok=false;break;}
   if(ok)return {x,tests,tuples,offsets:O};
  }
 }return {x:null,tests,tuples,offsets:O};
}
const A=[1,2,4,6,33,2,4,33,2,1],B=[1,2,4,33,2,4,6,33,2,1];
for(const [g,n] of [[A,36],[B,30]]){
 const t=find(g,3000000);
 if(t.x!==null||t.tests!==n||t.tuples!==0)throw Error("fixed wheel replay");
 for(const p of [2,3,5,7,11,13,17,19])
  if(t.offsets.some(d=>(3260687+d)%p===0))throw Error("wheel");
}
if(3260687+9699690*2999999!==29099063560997)throw Error("last start");
```
