# Span 294: completing the composite fence through guard 61

For the oriented [span-294 Gilbreath rival](https://github.com/eliottcassidy2000/math/blob/2aaeb43e4edacaaeddb01c2dc2cd5fd5a5f515f3/research/nemenyi-gilbreath-span-threshold-first-new-ambiguity-fourteen.md), a start with a complete guard fence through 61 cannot occur as an actual consecutive-prime window through **10²⁵**. Here a guard fence means every unmarked even offset is divisible by a prime at most 61, and none of the 47 marks is. This does not exclude starts needing a larger factor for at least one unmarked offset. Small starts through 61 also fail the marked-primality test directly.

## Phase counts and last holes

At each cap the census includes all allowed assignments for primes through that cap, even when some guards are redundant. “First cap” means least sufficient guard cap *in that assignment*, not least cap of the tape over all phases.

| Guard cap | Complete phases | First complete here | Unmarked offsets still open just before this guard (phase counts) |
|---:|---:|---:|:---|
| 47 | 1 | 1 | previously classified |
| 53 | 42 | 28 | 168 (15), 200 (13) |
| 59 | 1030 | 358 | 200 (358) |
| 61 | 33004 | 8284 | 42 (1652), 228 (4746), 240 (1886) |

Every new phase here is a **one-hole repair**. In particular, the 358 genuinely new 59-phases repair exactly the same hole at offset 200. At 61 the new phases repair three *different* offsets; each phase repairs just one. Adding a guard therefore changes the named defect, not merely a phase count.

## Marked-primality screen

Sieve the start classes by the first cap at which their assignment completes. Entries in distinct rows below are disjoint, even though complete phase counts above include extensions of older phases.

| First cap | Screened starts ≤10²⁵ | Survive mark screen through 179 | Last necessary screening prime in this calculation |
|---:|---:|---:|---:|
| 47 | 16,263,077 | 1 | 229 |
| 53 | 8,591,814 | 5 | 227 |
| 59 | 1,861,901 | 5 | 229 |
| 61 | 706,286 | 4 | 197 |

The start 2,560,236,173,354,271,072,117,689 (first cap 59) survives every marked screen through 227, but adding offset 242 gives a multiple of 229. This makes the cutoff 229 sharp for the stated ascending-prime screen. The [47-only calculation through 10²⁸](https://github.com/eliottcassidy2000/math/blob/4a2f0d3cfc4b8ae5fe2f5976b22ff1476325764f/research/hadamard-gilbreath-span294-47-phase-screen-10e28.md) is stronger on its own narrower subclass.

## Why the replay is exhaustive

Work with a bitset of uncovered even offsets. A target hole must be hit by at least one as-yet-unassigned prime. Branch on all its mark-compatible witnesses, then remove the witness prime from the menu. At a leaf, freely complete unused residue choices and deduplicate. The partial assignment itself determines the uncovered set, so memoization by assignment is exact. Once a phase is complete, CRT enumerates every odd start in the phase up to the bound; sweeping forbidden index residues removes precisely those starts with a marked factor at most the current screening prime. All tested marks exceed the screening primes: the smallest odd CRT representative in every screened class is above 2000 (asserted below).

Three archive moves matter here:
- The [shared span-292 adjacency fence](https://github.com/eliottcassidy2000/math/blob/fa8dd9c9715d3476ec9ea80924b4ebfba791b6c6/research/nemenyi-gilbreath-cap-ten-frontier-shared-adjacency-fence.md) separates guards that certify composites from the sieve that tests the marks.
- The [mixed triple hypergraph](https://github.com/eliottcassidy2000/math/blob/368ac42cbf0ee989283d9a1e1cafa7f90cff1189/research/weil-gilbreath-mixed-span-frontier-prime-wheel-hypergraph.md) distinguishes marginal from joint admissibility. Here full assignments are retained before any projection so the one-hole counts are conditioned jointly.
- The [divisor-board atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) retains the address of a carry instead of its total. Here the analogous extra register is the *name* of the uncovered hole; total deficit one alone does not see the two-to-one-to-three change in supports.

A fence-free finite check can instead intersect translated prime bitsets at the marked offsets and veto translated prime bitsets at every hole, in overlapping segments of width at least 294. That option needs no cap on the factors of intervening composites, but it does not inherit the enormous CRT skip.

## Replay (JavaScript)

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
const R={}, caps=[47,53,59,61], B=10n**25n;
const primes=[];for(let p=3;p<=2000;p+=2)if(primes.every(q=>q*q>p||p%q))primes.push(p);
for(const cap of caps) {
 const Q=[...P,53,59,61].filter(p=>p<=cap), idx=Q.indexOf(cap)+1, A=phases(Q);
 let total=0, newPhases=0, maxStop=0, last=null;const survivors={97:0,179:0,251:0,499:0,997:0,1999:0}, hist={};
 for(const v of A) {
  const as=v.split(",").map(Number);
  const first=Q.findIndex((_,j)=>holes.every(z=>Q.slice(0,j+1).some((p,i)=>(as[i]+z)%p===0)));
  hist[Q[first]]=(hist[Q[first]]||0)+1;
  if(first!==idx-1)continue;
  newPhases++;
  let root=1n,M=2n;
  Q.forEach((q,j)=>{const p=BigInt(q);while(root%p!==BigInt(as[j]))root+=M;M*=p;});
  if(root<=2000n)throw Error("small CRT representative");
  if(root>B)continue;
  const N=1+Number((B-root)/M),S=new Uint8Array(N);let rem=N;
  total+=N;
  for(const p of primes)if(p>cap){
   const pp=BigInt(p),a=Number(root%pp),m=Number(M%pp);let inv=1;while(inv*m%p!==1)inv++;
   for(const r of new Set(X.map(z=>(p-(a+z)%p)*inv%p)))
    for(let j=r;j<N;j+=p)if(!S[j]){if(rem===1&&p>=maxStop){if(p>maxStop){maxStop=p;last=[];} const s=root+BigInt(j)*M;last.push([s.toString(),X.filter(z=>(s+BigInt(z))%pp===0n),root.toString()]);}S[j]=1;rem--;}
   if(p in survivors)survivors[p]+=rem;
   if(!rem)break;
  }
 }
 R[cap]={total,newPhases,maxStop,last,survivors,hist};
}
const E={"47":{"total":16263077,"newPhases":1,"maxStop":229,"last":[["6600270544220826172887419",[18],"575631178183548719"]],"survivors":{"97":2185,"179":1,"251":0,"499":0,"997":0,"1999":0},"hist":{"47":1}},"53":{"total":8591814,"newPhases":28,"maxStop":227,"last":[["8716938849578810383430129",[78],"23329258494409094459"]],"survivors":{"97":4225,"179":5,"251":0,"499":0,"997":0,"1999":0},"hist":{"47":14,"53":28}},"59":{"total":1861901,"newPhases":358,"maxStop":229,"last":[["2560236173354271072117689",[242],"1042147299014049515519"]],"survivors":{"97":3348,"179":5,"251":0,"499":0,"997":0,"1999":0},"hist":{"47":224,"53":448,"59":358}},"61":{"total":706286,"newPhases":8284,"maxStop":197,"last":[["644680742833250341775789",[198],"58238836036215486859439"]],"survivors":{"97":3246,"179":4,"251":0,"499":0,"997":0,"1999":0},"hist":{"47":5376,"53":10752,"59":8592,"61":8284}}};if(JSON.stringify(R)!==JSON.stringify(E))throw Error("screen census mismatch");
console.log(R);
const expectedH={"53":{"168":15,"200":13},"59":{"200":358},"61":{"42":1652,"228":4746,"240":1886}};
for(const cap of [53,59,61]){
 const Q=[...P,53,59,61].filter(p=>p<=cap), actual={};
 for(const v of phases(Q)){
  const as=v.split(",").map(Number);
  const gap=holes.filter(z=>!Q.slice(0,-1).some((p,j)=>(as[j]+z)%p===0));
  if(gap.length)actual[gap.join()]=(actual[gap.join()]||0)+1;
 }
 if(JSON.stringify(actual)!==JSON.stringify(expectedH[cap]))throw Error("hole census");
}
const smallPrime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(p=>n%p);
for(let s=1;s<=61;s++)if(X.every(z=>smallPrime(s+z)))throw Error("small start");

```
