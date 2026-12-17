# All 30 divisibility bits can vary independently on the two hulls

The [singleton CRT obstruction](https://github.com/eliottcassidy2000/math/blob/381dd7877d146fd16693fdad22e6e06dedb47ac9/research/gilbreath-hulls-756-776-terminal-bank-no-crt-transfer.md) to transferring the [finite 19-address bank](https://github.com/eliottcassidy2000/math/blob/cc76724a078c2d55d614538c71dc278d4ce82ec0/research/gilbreath-756-776-sharp-post199-shared-composite-offset-bank.md) generalizes to **all 2^30 masks on the joint union**, even at a common start. All starts pass the full divisibility sieve through 199. Each union offset is assigned its own distinct prime in [211,383], on which its residue is unique in the union. The 30th prime after 199 is 383, so this cap is sharp for an assignment reserving a distinct prime per address. This does not claim 383 is sharp for realizing every mask without a reserved prime assignment.

For each desired mask, prescribe the class −t modulo the prime assigned to t when its bit is 1. At other primes through 739 select any allowed residue; choose the *same* allowed class for all masks at every prime up to 199. Every needed allowed residue exists because the union of wanted sites is admissible. CRT gives an infinite progression for each mask, and at its sufficiently large starts every reported divisor is proper. At a common start the 26 genuinely shared offsets necessarily agree, but all remaining constraints disappear in this finite-prime divisibility model. In particular each individual 28-bit mask is possible; the two boards must agree precisely on their shared wanted sites. No such statement is made about actual primality, base-2 tests, or prime runs. The latter are strictly stronger than the finite divisibility model.

This is an exact binary-cube example of a tournament dictionary: six independent orientations of a labeled four-vertex tournament give one block of six bits. Any fixed partition of the 30 addresses into five blocks describes all five labeled tournaments independently. This interpretation adds no arithmetic conditions; restrictions would start only with a quotient or with primality.

```js
const U=[0,2,6,14,30,152,156,164,180,212,216,224,240,246,266,510,512,516,524,540,572,576,584,600,722,726,734,750,756,776];
const owners=[[211,776],[223,756],[227,750],[229,734],[233,726],[239,722],[241,600],[251,584],[257,576],[263,572],[269,266],[271,524],[277,540],[281,510],[283,516],[293,512],[307,246],[311,216],[313,240],[317,152],[331,156],[337,224],[347,6],[349,164],[353,212],[359,180],[367,2],[373,14],[379,0],[383,30]];
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
const P=Array.from({length:738},(_,i)=>i+2).filter(prime);
if(P.some(p=>new Set(U.map(x=>x%p)).size===p))throw Error('inadmissible union');
if(owners.length!==30||owners.map(x=>x[1]).sort((a,b)=>a-b).join()!==U.join())throw Error('offsets');
const Q=P.filter(p=>p>199&&p<=383);
if(Q.join()!==owners.map(x=>x[0]).join()||Q.length!==30)throw Error('prime inventory');
for(const [p,t] of owners)if(U.filter(x=>(x-t)%p===0).length!==1)throw Error('colliding owner');
```
