# The seventh-order fold-39 census also applies at added prime 103

The [seventh-order parity and occupancy calculation](https://github.com/eliottcassidy2000/math/blob/c5a5d61e44cbf8e2e89fed146b609eb19a57540c/research/gilbreath-seven-prime-fold39-exact-parity-and-occupancy-offset.md) uses seven extra primes ≥107 to separate all 47 physical deletion slots from one another and the anchor. **The entire histogram and all density coefficients remain valid with 103 allowed.** This does not require completing the magnitude census. The slot collision at 103 has only one form: the anchor aliases the very last audit slot. Conditional on the anchor surviving, that slot is genuinely inert for this prime.

## Exact cylinder argument

A fold-39 output uses 40 gaps, hence the anchor and the first 40 following survivors. Audit the next 47 old sites. For each base phase their combined diameter with the anchor is at most 208. All sites are odd, so a collision mod 103 requires difference exactly 206. Across all 48 phases this happens 15 times and always joins slots 0 and 47; no collision lies wholly in slots 1–46. The strict separation holds for every other allowed added prime.

Condition on anchor survival and fix all the other six prime reports. They can delete at most six of slots 1–46, leaving at least 40 earlier survivors. Therefore assigning prime 103 a nominal hit at slot 47 has **exactly the same effect as no hit**, irrespective of any report by the others. The real conditioned distribution forbids that hit, converting its weight 1/102 into no-hit weight. The unconditioned period and anchor survival normalizations are unchanged. Pushing the two distributions through the fold gives identical mass at *every* output value. This is not the same as a collision between two eligible slots, which can force one prime to make both deletions. Compare the [active prime-101 correction at order six](https://github.com/eliottcassidy2000/math/blob/a60db15ed9e269e41cc9e8297bb23394ea3fe703/research/gilbreath-six-large-primes-exact-fold39-density-and-101-correction.md).

The useful general rule: if d following survivors are needed and at most k−1 other marks can delete sites before the last audit slot in a d+k-slot window, aliasing that last slot with the protected anchor costs nothing. Any earlier aliased slot needs a new reachability test. This is the wheel version of the [shared suffix rule](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md): quotient only after the output predicate is invariant on the collapsed fiber. It concerns the [finite sieve model](https://arxiv.org/html/2607.04166v3#S2), not the prime wall.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:210},(_,i)=>i).filter(i=>gcd(i,210)===1);
const phase=[];
for(let s=0;s<48;s++){
 const x=Array.from({length:48},(_,j)=>W[(s+j)%48]+210*Math.floor((s+j)/48)-W[s]);
 if(x[47]>208)throw Error("diameter");
 for(let a=0;a<48;a++)for(let b=a+1;b<48;b++)if((x[b]-x[a])%103===0){
  if(a!==0||b!==47||x[b]!==206)throw Error("unexpected collision");
  phase.push(s);
 }
}
if(String(phase)!=="3,5,9,11,16,19,22,24,26,29,32,37,39,43,45")throw Error("phase ledger");
```
