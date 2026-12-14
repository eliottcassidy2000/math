# The sharp depth-30 Gilbreath word has an exact six-prime guard cover

The [cap-ten cutoff](https://github.com/eliottcassidy2000/math/commit/02646fe2448a2a097c69754f0534769e617078bc) has one locally admissible depth-30 height-three word up to reversal. Its span is 216. **Once the wheel through 19 is imposed, making every intervening odd offset composite by fixed residue classes needs exactly six further primes. The smallest possible largest guard prime is 47.** No prime window realizing the word starts at or below 10^14, in either orientation. This neither proves an eventual occurrence nor rules one out.

This separates the prime-registry bookkeeping in the [older CRT wheel theorem](https://github.com/eliottcassidy2000/math/commit/a61842f59d7d96a64c4bdccc0bd661e0933ba4e9) from the consecutive-prime realization. [Banks–Freiberg–Turnage-Butterbaugh's CRT construction](https://arxiv.org/abs/1311.7003) likewise forces unselected offsets to be composite, but their unconditional existence result does not make a prescribed 32-tuple all prime.

## Minimum guard resources

Use half-offsets x, so the numbers are n+2x with n odd. The endpoint set H is the set of prefix sums of the known half-gap word, including zero. At each odd prime p a residue r in the complement of H mod p can guard all missing x≡r by imposing n≡−2r mod p; choose at most one r for that prime. For p=3,5,7,11,13,17,19 there is exactly one available residue respectively, namely 2,4,6,4,11,9,18. These forced residues cover all but eight missing half-offsets:
```
1, 10, 22, 42, 58, 85, 88, 93.
```
Only these pairs can be covered together by a guard prime p>19, with no lane covering three:
```
 p=23: {1,93} or {42,88}
 p=41: {1,42}
 p=43: {42,85}
 p=71: {22,93}
 p=83: {10,93}.
```
This is an exhaustive difference test: a prime with two hits divides their difference, at most 92. Every double lane touches 42 or 93, so disjointly paired holes can save at most two guards. Equivalently the other six holes need six distinct guards. The following cover uses exactly six:
```
(p,r): (23,1), (29,10), (31,22), (41,17), (43,42), (47,41).
```
The exact eight-bit union calculation below shows that p≤43 covers at most seven of the eight holes, while p≤47 covers all eight. Thus the same cover attains both optima. Reflection preserves the result by reflecting residues.

CRT with the seven forced primes and the six guards above gives n≡11777860184125247 mod 16618642772661930. On this progression all missing offsets are composite for n>47. The 32 selected linear forms are still admissible: at a modulus prime their fixed residues are nonzero, and at another prime the leading coefficient is a unit and the original H misses a class. Dickson would now give a realization on this particular progression. The progression is a certificate of compositeness of the holes only, not a primality claim.

## Exact finite search and replay

For starts above 107, primality of all selected offsets requires survival through the wheel at every prime through 107. The forced start residues modulo 9699690 are 796007 and 8903467, respectively. Enumerating those progressions through 10^14 gives zero wheel survivors in the displayed orientation and one for the reverse, at n=60194859189037. Its selected offset +4 is composite: n+4=239·251861335519. The short starts through 107 fail by direct trial division. This is a divisibility certificate, with no probabilistic primality test.

```js
const w=[3,4,5,4,5,4,3,2,1,2,3,4,5,1,5,1,5,4,5,1,5,1,5,4,5,4,5,4,5,1,2];
const H=[0];for(const a of w)H.push(H.at(-1)+a);
const smallPrime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(p=>n%p);
const P=Array.from({length:105},(_,i)=>i+3).filter(smallPrime);
const S=Array.from({length:109},(_,i)=>i).filter(i=>!H.includes(i)&&P.filter(p=>p<=19).every(p=>H.some(h=>h%p===i%p)));
if(String(S)!=="1,10,22,42,58,85,88,93")throw Error("core holes");
let dp=new Map([[0,0]]);const pairs=[];
for(const p of P.filter(p=>p>19)){
 let next=new Map(dp);
 for(let r=0;r<p;r++)if(!H.some(h=>h%p===r)){
  let m=0;S.forEach((s,i)=>{if(s%p===r)m|=1<<i});
  if(m&&(m&(m-1)))pairs.push([p,r,m]);
  for(const [old,k] of dp)if(m)next.set(old|m,Math.min(next.get(old|m)??99,k+1));
 }
 dp=next;
 if(p===43&&(dp.has(255)||!Array.from(dp.keys()).some(k=>S.filter((_,i)=>k&(1<<i)).length===7)))throw Error("43 capacity");
 if(p===47&&dp.get(255)!==6)throw Error("47 cover");
}
if(JSON.stringify(pairs)!=="[[23,1,129],[23,19,72],[41,1,9],[43,42,40],[71,22,132],[83,10,130]]")throw Error("pairs");
for(const flip of [0,1]){
 const O=(flip?H.map(h=>108-h).reverse():H).map(h=>2*h);
 for(let n=3;n<=107;n+=2)if(O.every(h=>smallPrime(n+h)))throw Error("short hit");
 let a=1,M=2;
 for(const p of P.filter(p=>p<=19)){while(O.some(h=>(a+h)%p===0))a+=M;M*=p;}
 if(a!==[796007,8903467][flip]||M!==9699690)throw Error("start rails");
 const R=P.filter(p=>p>19).map(p=>[p,Array.from({length:p},(_,k)=>!O.some(h=>(a+M*k+h)%p===0))]);
 const step=667, lanes=Array.from({length:step},(_,k)=>k).filter(k=>R[0][1][k%23]&&R[1][1][k%29]);
 const found=[];
 for(let K=0;K*M+a<=1e14;K+=step)for(const k of lanes){
  const t=K+k,n=a+M*t;
  if(n>1e14)break;
  if(R.slice(2).every(([p,ok])=>ok[t%p]))found.push(n);
 }
 if(String(found)!==(flip?"60194859189037":""))throw Error("wheel survivors");
 if(flip&&(!O.includes(4)||(found[0]+4)%239))throw Error("final divisor");
}
```
