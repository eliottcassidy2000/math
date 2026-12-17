# Three-offset drift at stride eight: exact admissible ceilings

For actual prime marks >7 of the form a+8j+e_j with e_j∈{0,2,4}, the maximum possible length is **at most 27**. If direct 0↔4 jumps are forbidden, it is **at most 25**. These improve the all-stride bounds of 84 and 35 under this fixed stride. Unlike merely attaining the small wheel upper bound, **both ceilings have fully prime-admissible templates**. Under the prime-tuples conjecture both ceilings are attained by infinitely many runs of actual consecutive primes. The [known actual finite search](https://github.com/eliottcassidy2000/math/blob/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md) found 11 consecutive primes, not 25 or 27.

For each a mod105 keep at time j the labels with gcd(a+8j+e,105)=1. For unrestricted movement propagate every surviving label; for nearest-neighbor movement propagate only equal labels and adjacent labels. Each start meets a dead address in one period even in the unrestricted version by CRT (assign one prime to kill each offset). The following exact replay enumerates all 105 starts and tracks the set of feasible endpoints, which suffices by induction. The two explicit offset words, translated to make the first template address zero if desired, are:
```
27: 2,4,4,0,0,2,0,4,4,2,0,2,2,4,2,2,0,2,0,0,4,0,4,4,0,0,2
25: 0,2,2,4,4,2,4,2,2,0,2,0,0,2,0,0,2,2,4,4,2,4,2,2,0
```
For a word of length L only primes ≤L can obstruct tuple admissibility. All such primes miss a class for both words, as checked below.

To force the primes to be consecutive under the conjecture, assign each unused offset between the first and last addresses its own prime q greater than the address diameter. Prescribe a≡−offset mod q, so the unused addresses are composite for large a. At those q the selected addresses are automatically units. At every other prime they remain admissible after the CRT substitution, since the substitution's modulus is a unit there. Thus the conjecture applies on that progression to all selected addresses simultaneously. No assumed joint distribution of the gap word is needed, but this last existence statement is conditional, not a proof of the Gilbreath wall.

```js
const offsets=[0,2,4], gcd=(a,b)=>b?gcd(b,a%b):a;
function cap(neighbor){
 let best=0;
 for(let a=0;a<105;a++){
  let ok=7;
  for(let j=0;j<105;j++){
   let next=0;
   for(let k=0;k<3;k++)if(gcd(a+8*j+offsets[k],105)===1)next|=1<<k;
   ok=next&(neighbor?(ok|(ok<<1)|(ok>>1)):7);
   if(!ok)break;
   best=Math.max(best,j+1);
  }
 }
 return best;
}
const E=[
[2,4,4,0,0,2,0,4,4,2,0,2,2,4,2,2,0,2,0,0,4,0,4,4,0,0,2],
[0,2,2,4,4,2,4,2,2,0,2,0,0,2,0,0,2,2,4,4,2,4,2,2,0]
];
if(cap(false)!==27||cap(true)!==25||E[1].some((e,i)=>i&&Math.abs(e-E[1][i-1])>2))
 throw Error("wheel cap");
for(const w of E)for(const p of [2,3,5,7,11,13,17,19,23])
 if(new Set(w.map((e,j)=>(8*j+e)%p)).size===p)throw Error([p,w]);
```
Input and prior output: [three-offset switch and variation budgets](https://github.com/eliottcassidy2000/math/blob/7fe3915e0f88e82a7eebea1304d5f618c9705f4c/research/gilbreath-three-offset-wheel-sharp-variation-budgets.md).
