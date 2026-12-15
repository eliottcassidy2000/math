# Ternary charge-two repairs cannot pay twice in a row

The [ordered minimum-pair synchronization](https://github.com/eliottcassidy2000/math/blob/86a9f430b82000dcc5b75a7c8ef642abdfed5f0c/research/gilbreath-three-loss-ordered-prime-pair-synchronization.md) tracks orientation inside a minimum-cost run. Tracking **the endpoint on both sides of each repair** gives a separate exact extra charge.

Use the same setting with half-gaps 1+H t_i on an odd three-loss plateau, and pair cost c=t_i+t_(i+1)≥1. Assume 3 divides H+2, equivalently H≡1 mod 3. A pair advances the prime by 4+2Hc≡1−c mod 3. Thus a minimum pair (c=1) keeps its endpoint residue, but a c=2 repair necessarily starts at residue 2 and ends at residue 1. A second c=2 repair cannot occur before a repair of cost at least three, no matter how many minimum pairs are inserted. This is an endpoint obstruction alone, so requiring the intermediate vertex to be prime cannot weaken it.

If j is the longest allowed minimum run, R repairs in M pairs obey R≥floor(M/(j+1)). At most ceil(R/2) of the repairs have cost two; every other repair costs ≥3. Their extra cost above the M units already paid is therefore at least floor(3R/2), rather than R. This prices the same actual pairs, with no independent addition of two estimates.

## Exact span

Keep the earlier L=345744867380, M=L/2 and q=345744867421. Take C=362000000000. As before, all primes in the interval exceed 97, and if H≤C then H is prime because all its prime factors are ≥q and C<q². For H>C the base span bound alone is above the new fence. For H≤C, either a prime ≤23 does not divide H+2, giving the standard endpoint-only bound
```
 2L+2q(M+floor(M/22)) = 124973127576925786799330,
```
or H+2 is divisible by 111546435. The latter case has exactly twelve prime H in [q,C]. Applying the ordered minimum-run caps through 97 and the new repair price gives a smallest span of **128078826580789990538192** (at H=346797866413). Thus the raw upper prime endpoint exceeds **124973127576925786799330** for the same hypothetical route. The remaining smaller branch is the one that uses only the endpoint test at a missing small prime. This does not verify Gilbreath up to the claimed endpoint or exclude routes outside the odd three-loss case.

```js
const q=345744867421n,L=345744867380n,M=L/2n,C=362000000000n,W=111546435n;
function prime(n){if(!(n%2n))return n===2n;for(let i=3n;i*i<=n;i+=2n)if(!(n%i))return false;return n>1n;}
let lo=2n*L+2n*C*(2n*M),count=0;
for(let H=((q+2n+W-1n)/W)*W-2n;H<=C;H+=W)if(prime(H)){
 count++;let j=97;
 for(let p=3;p<=97;p+=2)if(prime(BigInt(p))&&(H+2n)%BigInt(p)){
  let r=1;while(Number((H+2n)%BigInt(p))*r%p!==1)r++;
  j=Math.min(j,Math.max(r-2,p-1-r));
 }
 const R=M/BigInt(j+1),span=2n*L+2n*H*(M+3n*R/2n);
 if(span<lo)lo=span;
}
const fence=2n*L+2n*q*(M+M/22n);
if(count!==12||lo!==128078826580789990538192n||2n*L+2n*C*M<=fence||lo<=fence)throw [count,lo,fence];
console.log({count,lo,fence});
```
