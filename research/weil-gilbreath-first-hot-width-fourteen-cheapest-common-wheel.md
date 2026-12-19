# Cheapest common wheels for the marked width-fourteen Gilbreath frontier

A common wheel fixes an odd start and one divisor for each odd-valued interloper in the entire union of two prime windows. That divisor must avoid every required prime offset. We minimize the **even modulus**, not the cardinality of the guard set. Every claim about nonexistence of prime realizations below a finite ceiling refers only to its displayed class.

The [first-hot shift-two census](https://github.com/eliottcassidy2000/math/blob/e36c7ec9b94648a8f521e4e3af1c5f59ace5acdb/research/weil-gilbreath-translated-first-hot-cell-and-comparison-blindness.md) found seven word/start classes at width 14 under each ordinary gap cap 10, 12, 14, with at most two gaps above 8 in the union. Each mark is a first crossing at depth 1 of height 4. There are three distinct union words. Applying the [free versus anchored guard method](https://github.com/eliottcassidy2000/math/blob/85bcf162b815960efffde395161d2f0fa272d339/research/gilbreath-depth-nine-exact-common-guard-wheel.md) to the entire frontier gives:

| Union half-gaps | Span | Minimum free modulus | One minimizing residue |
|---|---:|---:|---:|
| 1 5 1 5 1 2 3 4 3 2 1 2 3 4 3 2 | 84 | 570570 | 287267 |
| 1 5 1 5 1 2 3 4 3 2 1 2 3 3 1 3 | 80 | 30030 | 23927 |
| 1 5 1 5 1 2 1 2 3 4 3 2 3 3 1 3 | 80 | 46410 | 6287 |

Thus the cheapest width-14 wheel is **23927 mod 30030**, with 17 required prime sites and 24 odd interlopers, all guarded by the odd primes through 13. The width-14 word with two height-3 apexes requires **287267 mod 570570**: allowing the old mark to move does not improve on the cheapest wheel extending its original start class 1982 mod 15015. For that mark the only unguarded even offset is 32; 17 cannot guard it because required offset 66 has the same residue, and 19 can.

Keeping each original base-wheel start class fixed prices the pointed version separately:

| Start mod 15015 | Common apex | Minimum even modulus | One attaining residue |
|---:|---:|---:|---:|
| 1982 | 3 | 570570 | 287267 |
| 2402 | 2 | 570570 | 167567 |
| 3557 | 2 | 510510 | 423977 |
| 8912 | 2 | 30030 | 23927 |
| 11642 | 2 | 510510 | 56687 |
| 14687 | 2 | 570570 | 375047 |
| 14687 | 3 | 9699690 | 8363027 |

In the three displayed minimizing free classes, no prime realization ends by 10^11. The 2–499 sieve leaves respectively 0, 0, and 1 starts; the last fails trial division. This excludes those particular classes, not all realizations of the words. Dickson's conjecture remains sufficient for infinitely many realizations of each admissible guarded class, since each fixed guard avoids the 17 imposed forms and any prime outside the modulus sees the usual admissible offset pattern.

Short actual comparison: the width-six word at 6264329 has a free minimum **6119 mod 39270** and an anchored minimum modulus **22059030**. In the displayed free class no copy ends by 10^10. In the anchored minimum class there is no second copy ending by 10^12. For the shortest width-two word, the free minimum is **197 mod 210**, versus anchored modulus **23370** through 4217.

## Why the minimization is global

A fixed divisor may be chosen prime and a repeated prime power never buys additional coverage. For any processed prime, a residue contributes the omitted offsets it covers; reject it if it covers any required site. The dynamic program retains the smallest product for each union of covered offsets. At a fixed layer future guards do not depend on the individual residues, only on coverage; CRT combines any one residue per distinct prime. In the pointed version the base primes are mandatory and their residues fixed.

When 2p exceeds the span, an odd prime p sees distinct residues at all even offsets: a collision would need difference at least 2p. Such a prime can guard any one remaining omission. Complete a mask by the smallest unused primes in that tail. This proves the minimum over **all** primes. Pruning by an explicit feasible modulus is sound, since later factors only increase it. The anchored actual-prime calculation instead permits only prime factors of each actual interloper. Branch on an uncovered offset and try each of its factors; the known required prime values are larger than any eligible shared factor and disjoint as offsets.

The [shared-witness card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) motivates guarding the union; [period versus an exact return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) motivates pricing free and pointed residues separately; the [exact-read card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) motivates preserving every omitted address rather than only its guard count. Together these distinguish arithmetic permission to realize a word from observed consecutive primes; none addresses the prime-2 wall.

```js
const isP=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1;};
const primes=Array.from({length:600},(_,i)=>i+2).filter(isP);
function free(G, constraints={},bound=10n**100n){
 const O=[0];for(const g of G)O.push(O.at(-1)+2*g);
 const J=[];for(let j=2;j<O.at(-1);j+=2)if(!O.includes(j))J.push(j);
 const small=primes.filter(p=>p>2&&2*p<=O.at(-1)), single=primes.filter(p=>2*p>O.at(-1)&&p>2);
 const full=(1n<<BigInt(J.length))-1n;
 let dp=new Map([[0n,[2n,[[2,1]]]]]);
 for(const p of small){
  const forced=Object.hasOwn(constraints,p);
  const opts=new Map();
  for(let r=0;r<p;r++)if((!forced||r===constraints[p])&&O.every(j=>(r+j)%p)){
   let k=0n;J.forEach((j,i)=>{if((r+j)%p===0)k|=1n<<BigInt(i);});
   if(k||forced)opts.set(k,r);
  }
  const next=forced?new Map():new Map(dp);
  for(const [m,[v,L]] of dp)for(const [k,r] of opts){
   const m1=m|k,v1=v*BigInt(p);
   if(v1<=bound&&(!next.has(m1)||v1<next.get(m1)[0]))next.set(m1,[v1,[...L,[p,r]]]);
  }
  dp=next;
 }
 let best=null;
 for(const [m,[v,L]] of dp){
  let z=v,i=0;const add=[];
  for(let j=0;j<J.length;j++)if(!(m>>BigInt(j)&1n)){const p=single[i++];z*=BigInt(p);if(z>bound||(best&&z>best[0]))break;add.push([p,(p-J[j]%p)%p]);}
  if(z<=bound&&(!best||z<best[0]))best=[z,[...L,...add]];
 }
 if(!best)return null; const [M,L]=best;let r=0n,m=1n;for(const [p,a] of L){while(r%BigInt(p)!==BigInt(a))r+=m;m*=BigInt(p);}
 if(m!==M||O.some(o=>L.some(([p])=>(r+BigInt(o))%BigInt(p)===0n))||J.some(o=>!L.some(([p])=>(r+BigInt(o))%BigInt(p)===0n)))throw Error("bad CRT");
 return {M:String(M),r:String(r),L,span:O.at(-1),sites:O.length,omissions:J.length,states:dp.size};
}
function factors(n){const out=[];for(let p=2;p*p<=n;p++)if(!(n%p)){out.push(p);do n/=p;while(!(n%p));}if(n>1)out.push(n);return out;}
function anchored(G,z){
 const O=[0];for(const g of G)O.push(O.at(-1)+2*g);
 const J=[];for(let t=2;t<O.at(-1);t+=2)if(!O.includes(t))J.push(t);
 const opts=J.map(j=>factors(z+j)).sort((a,b)=>a.length-b.length);let best;
 function f(L,v){if(best&&v>=best[0])return;const sel=opts.find(o=>o.every(p=>!L.includes(p)));if(!sel){best=[v,L];return;}for(const p of sel)f([...L,p],v*BigInt(p));}
 f([2],2n);return best?[String(best[0]),best[1]]:null;
}

function exactClass(w,M,r,X){
 const O=[0];for(const g of w)O.push(O.at(-1)+2*g);
 function pr(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
 const P=Array.from({length:500},(_,i)=>i+2).filter(pr).filter(p=>M%p);
 const D=P.map(p=>{const m=new Uint8Array(p).fill(1);for(const j of O)m[(p-j%p)%p]=0;return m;});
 let pass=0,W=[];
 outer:for(let z=r;z+O.at(-1)<=X;z+=M){
   if(z>499)for(let j=0;j<P.length;j++)if(!D[j][z%P[j]])continue outer;
   pass++;if(O.every(o=>pr(z+o)))W.push(z);
 }
 return {pass,W};
}
const data=[[[1,5,1,5,1,2,3,4,3,2,1,2,3,4,3,2],570570,287267],[[1,5,1,5,1,2,3,4,3,2,1,2,3,3,1,3],30030,23927],[[1,5,1,5,1,2,1,2,3,4,3,2,3,3,1,3],46410,6287]];
const counts=[0,0,1];
for(let i=0;i<data.length;i++){
 const [w,M,r]=data[i], g=free(w,{},BigInt(M));
 const a=exactClass(w,M,r,1e11);
 if(+g.M!==M||+g.r!==r||a.pass!==counts[i]||a.W.length)throw Error("width fourteen");
}
const fixed=[[1982,[1,5,1,5,1,2,3,4,3,2,1,2,3,4,3,2],570570,287267],[2402,[1,5,1,5,1,2,3,4,3,2,1,2,3,3,1,3],570570,167567],[3557,[1,5,1,5,1,2,1,2,3,4,3,2,3,3,1,3],510510,423977],[8912,[1,5,1,5,1,2,3,4,3,2,1,2,3,3,1,3],30030,23927],[11642,[1,5,1,5,1,2,3,4,3,2,1,2,3,3,1,3],510510,56687],[14687,[1,5,1,5,1,2,3,4,3,2,1,2,3,3,1,3],570570,375047],[14687,[1,5,1,5,1,2,3,4,3,2,1,2,3,4,3,2],9699690,8363027]];
for(const [z,w,M,r] of fixed){
 const a=free(w,Object.fromEntries([3,5,7,11,13].map(p=>[p,z%p])),BigInt(M));
 if(+a.M!==M||+a.r!==r)throw Error("fixed wheel");
}
const V=[1,5,1,5,4,3,2,1],T=[1,5,1,5];
if(free(V,{},39270n).M!=="39270"||anchored(V,6264329)[0]!=="22059030"
 || free(T,{},210n).M!=="210"||anchored(T,4217)[0]!=="23370")throw Error("actual widths");
if(String(exactClass(V,22059030,6264329,1e12).W)!=="6264329"
 || exactClass(V,39270,6119,1e10).W.length)throw Error("actual classes");
```
