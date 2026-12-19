# Delayed one-prime refinement of the expired depth-five guard wheels

Start with the [exact fixed-wheel lifetimes](https://github.com/eliottcassidy2000/math/blob/ddd5299a9a2798837c2b3b91a19ca9c94bbd1f80/research/littlewood-gilbreath-optimal-guard-fixed-wheel-expiration.md) for the two marked translated cones. Freeze not just the original prefix and guard phase r modulo M, but *the entire forced admissible continuation* up to its first arithmetically impossible mark b. A delayed refinement may adjoin exactly one prime p not dividing M, keep the old phase mod M, and choose the new phase mod p. It may not delete an accepted required site. This is neither global minimization of a freshly chosen guard wheel nor a claim of prime realization.

## Exact refinement rule

The old tape consists of increasing even offsets x with gcd(r+x,M)=1; before the first failure the old wheel marks every skipped interloper composite. A lift which continues at all must delete b: otherwise b remains the first unguarded offset and the tuple immediately fails. Thus its p-phase is forced to −b mod p. It is allowed precisely when no accepted mark x is congruent to b mod p. The CRT produces the unique lift and removes from the future old tape exactly the residue class b mod p. The prime q whose classes fill at b is always a candidate: the prior prefix missed exactly the class b mod q, and q does not divide M. More generally every p>b is eligible, although a large p often buys less. One may have a formally valid repair which still cannot make any admissible append; no such assumption is needed in the table.

There is a useful all-primes cutoff: if deleting *just b* makes the tape next fail at c, then any odd p>(c−b)/2 behaves identically up to and including c. The second deleted even offset could only be at b+2p. Thus all potentially better primes lie in a finite, usually tiny, interval even with no modulus budget. The even prime is already in the guard. This cutoff compares arithmetic lifetime; for branches identical before expiration it compares the cold-apex record as well.

## Exact results

| Original endpoint | Old phase | First failure b | Cheapest added prime | Lifted CRT phase | Cold, admissible appends after repair | New failure |
|---:|---:|---:|---:|---:|---:|---:|
|60 or 64|6,848,857|360|23|35,947,927|1|366 mod 31|
|66|123,245,137|366|31|6,592,938,367|2|382 mod 29|
|70|46,800,727|84|11|5,340,186,097|41|336 mod 31|
|70|59,923,837|84|11|5,353,309,207|41|336 mod 31|
|70|359,732,437|84|11|3,888,656,017|46|366 mod 31|

In the first two rows **every** eligible prime ties the displayed count; the only accepted extra offsets are 364, or 372 and 376 respectively. For b=360 and b=366 the delete-only-next-failure bounds are 3 and 8, below any eligible prime. For b=84, deleting only b leads to four acceptable marks and then c=106 again fails mod 11, for all three old phases. The all-primes bound is exactly 11, and of primes up through 11 only 11 is outside the old wheel. Thus **11 is uniquely optimal** in each of those three phases; *every other eligible prime* buys exactly four cold appends. Every appended apex in the winning lanes is at most 1 at both old marks, in half-gap units, and the historical depth-five hits do not change.

The timing of a phase decision matters. Adding 23 late to the endpoint-64 wheel produces the same modulus as the early endpoint-66 wheel, but not the same phase: 35,947,927 rather than 123,245,137. The late phase kills 360 (15 mod 23) and the early phase kills 156 (18 mod 23). They agree on all old prime factors but necessarily disagree at the new prime.

For the base Gilbreath problem the first boundary is anchored at the prime 2, not at either of these translated positions. Adding a new guarding prime can change the very next required offset; it does not turn a translated certificate into an invariant on the actual anchored prime gaps. The exact cutoff is useful for checking finite repair arguments which propose that a larger wheel automatically extends a certificate.

## Exact replay

```js
const O=[0,4,10,12,22,30,36,42,46,60];
const configs=[[60,9699690,6848857],[64,9699690,6848857],[66,223092870,123245137],[70,588153930,46800727],[70,588153930,59923837],[70,588153930,359732437]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const P=Array.from({length:1000},(_,i)=>i+1).filter(prime);
function apex(a){while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];}
function run(A,M,r,p=0,at=0){
 const B=A.slice();let i=0,hot=0;
 for(let z=B.at(-1)+2;z<=10000;z+=2){
  if(gcd(M,z+r)>1||(p&&(z-at)%p===0))continue;
  B.push(z);if(B.length>1000)throw Error('prime table too short');const q=P.find(q=>q<=B.length&&new Set(B.map(x=>x%q)).size===q);
  if(q){B.pop();return {B,years:i,hot,fail:z,q};}
  const w=B.slice(1).map((x,j)=>(x-B[j])/2);++i;
  if(!hot&&Math.max(apex(w),apex(w.slice(3)))>1)hot=i;
 }
 throw Error("increase horizon");
}

const expected=[
 [354,360,23,364,366,31,1,35947927],
 [354,360,23,364,366,31,1,35947927],
 [364,366,31,376,382,29,2,6592938367],
 [72,84,11,334,336,31,41,5340186097],
 [82,84,11,334,336,31,41,5353309207],
 [82,84,11,360,366,31,46,3888656017],
];
for(const [j,[e,M,r]] of configs.entries()){
 const old=run(e===60?O:[...O,e],M,r), b=old.fail, q=old.q;
 function eligible(p){return M%p&&old.B.every(x=>(x-b)%p!==0);}
 if(!eligible(q)||P.some(p=>p<q&&eligible(p)))throw Error("cheapest prime");
 const lift=run(old.B,M,r,q,b);let R=r;while((R+b)%q)R+=M;
 if(lift.hot||JSON.stringify([old.B.at(-1),b,q,lift.B.at(-1),lift.fail,lift.q,lift.years,R])!==JSON.stringify(expected[j]))throw Error("lift");
 const skipOnly=run(old.B,M,r,1000000007,b);
 if(j<3 && (skipOnly.years!==lift.years || skipOnly.fail!==lift.fail))throw Error("skip");
 if(j>=3 && (skipOnly.years!==4 || skipOnly.fail!==106 || skipOnly.q!==11))throw Error("other prime");
 if(P.some(p=>p!==q&&eligible(p)&&p<=(skipOnly.fail-b)/2))throw Error("alternative could change the short tape");
 text([e,R,lift.years,lift.fail,skipOnly.fail]);
}
```
