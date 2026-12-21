# Smaller sharp switch primes for the sixteen-tape prime grid

The [sixteen-tape affine prime grid](https://github.com/eliottcassidy2000/math/blob/8a94655cd0fb4937a7cc231b36eebc0aae0477cf/research/weil-gilbreath-mixed-quartets-single-parameter-prime-four-cube.md) used four large primes for the moving sites. Keep [Hardy's 36 shared guards](https://github.com/eliottcassidy2000/math/blob/6cc18c6a1e227674abd56e5c24c49678ae0827a9/research/hardy-gilbreath-mixed-quartets-sharp-shared-guard-bank.md) and the small-prime phases fixed. Then the largest additional switch prime can be lowered to **173**, and this is sharp even if phases need not be affine in the four bits. With one prime per coordinate the minimum-ceiling assignment is unique.

Each branch has four skipped sites inside the 81-site envelope, with half-offset spread at most 81. No fresh prime above 81 can cover two on the same branch. The only unused primes through 173 are 103,113,131,173; only three lie below 173. This is a lower bound for arbitrary phase assignments with the original exterior guards fixed.

A switch prime for a given pair must be able to hit each of the two sites without hitting any other point of the envelope. For either setting, every other envelope site can be retained by some branch with that bit, so this condition is both necessary and sufficient. The exact matching graph at the sharp ceiling is:

| Moving pair | Eligible primes |
|---|---|
| (348,346) | 103,113 |
| (345,343) | 131 |
| (285,283) | 103 |
| (282,280) | 113,131,173 |

The unique perfect matching is **113,131,103,173** in that order. This is analogous to the unrestricted [Klein-four and crown ceiling tests](https://github.com/eliottcassidy2000/math/blob/f11bfa060be19100d436ebb7622a4ef788b45618/research/littlewood-gilbreath-sharp-unrestricted-klein-guards-additive-crown-ceiling.md), but here the four-choice lower bound comes from the diameter and the fixed exterior bank rather than an individual smooth difference calculation.

The original exterior bank used a prime 1259. Replacing six exterior assignments as below keeps precisely 36 exterior guards, preserves all envelope sites and lowers the largest **composite guard anywhere** to **409**. This is an upper bound, not an optimality claim when the exterior bank is allowed to change. With the fixed phases through 81 and 40 distinct fresh guard primes, the elementary prime-count lower bound on that global ceiling is 293. The [guard atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/05c95c63245da882899d53dd1e3b802d165c4b2b/abstract-concepts/equal-read-diamonds-composite-guard-cost.md) supplies the phase-versus-menu distinction; the [finite-core atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) motivates holding all other primes fixed.

The same joint 1232-form admissibility argument applies. Some primes up to 1232 serve only to screen the retained tuple; they are not counted as composite guards. Dickson would realize the sixteen blocks simultaneously, but actual occurrence is still unproved.

## Replay

Run Hardy's replay, append the patch below, then run the affine-grid replay with Q replaced by [113,131,103,173] and the switch-prime floor changed from 1250 to 81. This was checked at every odd position of every block.

```js
{
const pairs=[[348,346],[345,343],[285,283],[282,280]], Q=[113,131,103,173];
const fits=(p,s,I)=>I.every(t=>(s-t)%p!==0);
const P=Array.from({length:174},(_,p)=>p).filter(p=>p>81&&isPrime(p)&&!bank.some(x=>x[0]===p));
if(P.join()!=="103,113,131,173")throw Error("fresh small primes");
const M=[];
function match(i,A){
 if(i===4){M.push(A.join());return}
 for(const p of P)if(!A.includes(p)&&pairs[i].every(s=>fits(p,s,U.filter(t=>t!==s))))match(i+1,[...A,p]);
}
match(0,[]);if(M.length!==1||M[0]!==Q.join())throw Error("switch optimum");
for(const {sites} of records){
 const holes=U.filter(s=>!sites.includes(s));
 if(holes.length!==4||Math.max(...holes)-Math.min(...holes)>81)throw Error("capacity");
}
const remove=[317,181,389,449,257,1259];
const add=[[277,[1,555]],[359,[238,597]],[257,[235,492]],[181,[525]],[347,[103,450]],[197,[268,465]]];
const improved=bank.filter(x=>!remove.includes(x[0])).concat(add);
const covered=new Set();
for(const [p,A] of improved){
 if(!isPrime(p)||p<=81||p>409||Q.includes(p)||U.some(t=>(t-A[0])%p===0))throw Error("external bank");
 for(const s of A){if((s-A[0])%p||!S.includes(s)||covered.has(s))throw Error("exterior");covered.add(s);}
}
if(improved.length!==36||new Set(improved.map(x=>x[0])).size!==36||covered.size!==82)throw Error("size");
bank.splice(0,bank.length,...improved);
}
```
