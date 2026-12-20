# A non-dense one-erasure upper bound from first exits

The [all-prime-powers online verifier](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md) and [independent four-state replay](https://github.com/eliottcassidy2000/math/blob/a30af673b77ad46a180bc01f761348b9a10c4de1/research/erdos-gilbreath-all-prime-powers-four-state-online-replay.md) supply a certified enlarged language for the first 8,388,608 half-gaps. It accepts any prime or odd prime power, including different bases in one tape. The early wall is separately [verified in that language](https://github.com/eliottcassidy2000/math/blob/a0cac6568caff6ce4fddded924e47c09b08005d1/research/hadamard-gilbreath-row174-one-erasure-zero-lookahead.md). We can guard every first exit from that language under a whole-test erasure with **887,031 prime tests**, largest **49,649,381**. This is an explicit non-dense online upper bound without a supplied endpoint. It is still far from the [twenty-test lower bound](https://github.com/eliottcassidy2000/math/blob/0ecf009aed6b7f972f6a0958b1302ee637799a24/research/littlewood-row174-one-erasure-twenty-test-lower.md).

Keep the usual certified panel Q={3,5,7,11,13,61,809,5897}. Follow all reachable positions in the larger prime-power language. For each proposed child that is neither prime nor a prime power:
- If it has at least two distinct factors in Q, no single test erasure can admit it, so skip it.
- Otherwise strip all factors from Q and add the smallest prime divisor of the remaining cofactor to a shared guard panel.

The remaining cofactor is not one: an exit has at least two distinct prime factors. If an added guard is erased, Q is intact and its independent online certificate applies. If a member of Q is erased, all added guards are intact. A first departure from the all-powers language would then have either an intact Q divisor or one of the intact added guards, a contradiction. This proves zero-lookahead correctness **after the panel is fixed for this fixture**. The design phase used the full coarse fixture to choose tests; evaluating a prefix does not use its future bands.

The largest added guard comes from 148,948,143 = 3 × 49,649,381 at zero-based append index 8,388,605. In this stronger guard-every-exit construction many guards are mandatory: 887,011 distinct outside primes arise as the sole outside divisor of some exit with one Q divisor. This last count is **not** a lower bound for robust row certification: a row certificate may safely allow some exits, or exclude their parents earlier. It explains why treating departure from the proven language as failure can overcharge severely.

## Replay

Use Shannon's coarse `fixture(N)` (from the ordinary finite certificate) for lo,hi. The loop generates the panel from those bands alone. It does not read exact half-gaps or supply the endpoint. The checked maximum all-upper endpoint is 164,310,829; the sieve bound can be any larger odd limit.

```js
const N=8388608,L=184000000,{lo,hi}=fixture(N);
const Q=[3,5,7,11,13,61,809,5897],S=new Uint8Array((L>>4)+1),T=new Uint8Array(S.length),V=new Uint8Array(S.length);
const get=(A,x)=>!!(A[x>>4]>>(x>>1&7)&1),set=(A,x)=>A[x>>4]|=1<<(x>>1&7);
set(S,1);
const pf=[];
for(let p=3;p*p<L;p+=2)if(!get(S,p)){
 pf.push(p);
 for(let k=p*p;k<L;k+=2*p)set(S,k);
 for(let k=p*p;k<L;k*=p)set(T,k);
}
const bound=3+2*hi.reduce((a,b)=>a+b,0);
if(bound!==164310829||bound>=L)throw Error(bound);
const used=new Set(),forced=new Set();
let cur=[3],peak=1,max=0,att;
function step(x,i,next){
 if(!get(S,x)||get(T,x)){
  if(!next.includes(x))next.push(x);
  return;
 }
 if(get(V,x))return;
 set(V,x);
 let v=x,how=0;
 for(const q of Q)if(v%q===0){
  if(++how>=2)return;
  do{v/=q;}while(v%q===0);
 }
 if(v===1)throw Error([x,"power"]);
 let r=v;
 if(get(S,v)){
  for(const p of pf){if(p*p>v)break;if(v%p===0){r=p;break;}}
 } else if(how===1)forced.add(r);
 used.add(r);
 if(r>max){max=r;att=[i,x];}
}
for(let i=0;i<N;i++){
 const next=[];
 for(const p of cur){
  step(p+2*lo[i],i,next);
  if(hi[i]!==lo[i])step(p+2*hi[i],i,next);
 }
 cur=next;peak=Math.max(peak,cur.length);
 if(!cur.length)throw Error(i);
}
if(String([used.size+Q.length,max,forced.size,att,peak,cur])!==
 "887031,49649381,887011,8388605,148948143,2,148948157")throw Error("census");
const panel=[...Q,...used].sort((a,b)=>a-b);
```
