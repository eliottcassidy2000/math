# Mixed Prouhet losses with wrong reports: exactly two erasures per wrong read

Combine [Gauss's mixed-site mark optimization](https://github.com/eliottcassidy2000/math/blob/1d2f90eda7a1c7b1cc4e97d2fb93df55fe26be8c/research/prouhet-mixed-fault-minimum-marks-two-histograms.md), [Hadamard's switch-count frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/a04b7723c9e0c60096e0a6296892494fe1be6c43/abstract-concepts/prouhet-mixed-erasures-exact-mark-optimization.md), and the [local-unit decoder](prouhet-robust-ideal-recovery-before-radix.md). Each of f site losses deletes every switch using the site, e further switches are erased, and at most t surviving reports can be replaced arbitrarily. We ask a synchronized version of the gcd-of-lcms read to return (b−1)^k b^h with some h≤H, at every integer radix. We do not require h to equal the start of any specific honest survivor.

Set m=e+2t+1 and D=H+1. Let R(n,l) count what remains after removing the f largest bins from n balanced early anchors across D bins and l separate late anchors. For n early switches, l late switches, and respectively a,u of parity grade (nonzero at −1), the exact optimization is

    R(n,0) ≥ m,   R(n,l) ≥ m+1,   R(a,u) ≥ m,
    minimize 2^k(a+u) + 2k(n+l−a−u),

with the same peak-occupancy bound n≤cD as before. This is exact at k=2,3,4,5,6,8 and is a lower bound in general. Replacing 2k by a known small step-product cost yields the corresponding upper bound.

## Necessity and sufficiency

The decoder takes the (t+1)-st smallest valuation at each prime, with zero reports at infinity. Before individual faults, after a legal site attack:

* At b=2, at least m early switches are needed. Otherwise erase and replace with zero enough early reports to leave at most t at 2-adic valuation ≤H. The identical argument at prime 3 for b=2 forces at least m parity switches.
* There must be at least m+1 switches total. With fewer than m the adversary can leave fewer than t+1 nonzero reports. With exactly m, any chosen survivor can be retained with t others, erasing e and zeroing the remaining t. Every such survivor must have normalized jump free of all primes outside b at every radix b. The normalization removes its start and (b−1)^k, leaving an integer polynomial with constant ±1; its value is coprime to b and thus must be ±1 at every b. It would be a constant ±1, which is impossible for a signed-unit stencil of order k≥2.

Attacking first sites gives the histogram conditions, by the same simultaneous majorization argument as Gauss. Attain them with Gauss's private-tail construction. At any prime not dividing b, distinct parity families have coprime divided responses, and every parity family is coprime to every cheap family. If all parity responses are units there, m survive the site faults; if one is nonunit, every other response is a unit and there are ≥m of those. The next e and t faults leave at least t+1 honest units. At a prime p dividing b, any honest switch's valuation is exactly its start times v_p(b). If the arbitrary wrong integer reports have unrelated valuations at distinct p, their (t+1)-st smallest valuations need **not** correspond to a common h. The raw order-statistic decoder therefore guarantees the bounded literal divisor
```
  (b−1)^k D_b,  D_b | b^H
```
but not automatically D_b=b^h. To obtain the stated literal power use the following amended read: at prime factors of b, ignore individual prime valuations and take the (t+1)-st smallest *whole-radix divisibility exponent* floor_b(w), meaning the greatest h with b^h | w (∞ for zero). Strip b's prime factors from the gcd-of-lcms output by repeated gcd with b and division, then multiply by b to that single decoded exponent. This uses no factorization and no trusted location of any wrong report. The same early lower bound at b=2 applies to the amended read. In particular, the optimization above is exact for this synchronized decoder. A raw gcd-of-lcms at composite radices is not interchangeable with it.

## Symbolic decoder and the extra seam

Over Z[z] the same construction works before choosing b: use the gcd of the lcms in the UFD Z[z]. At the irreducible z it leaves a single exponent h≤H; outside z it gives exactly (1−z)^k by the coprime step-family argument. The answer specializes to the bounded literal factor in any commutative ring. This is **not** a claim that the unmodified sum of ideal intersections always generates the same principal ideal in Z[z]. With t=1, after dividing by the common target let four reports be (1,z,z,2), the last being a corrupt (translated) report. The sum of pairwise intersections is (z,2), but the gcd of the pairwise lcms is 1. Thus the UFD read takes the divisorial hull: it discards an extra codimension-two ideal not determined by individual height-one valuations.

## Exact examples

* One wrong switch plus two missing sites, peak two, quadratic moments: 58 marks at H=3 and 46 at H=4, exactly the same as two individual erasures.
* One wrong switch **and** one individually erased, two missing sites, otherwise the same: 70 marks at H=3 and 66 at H=4.
* Two wrong switches, one individually erased, and one missing site, peak three, H=2, through degree four: 284 marks, with (n,l,a,u)=(9,4,3,4).
* For degree six, one wrong, one individually erased, one missing site, H=4 and peak two give a symbolic bracket 654–656; the 16-mark small product establishes the upper bound. This bracket is for this physical loss model, not the unshifted mark limit.

No estimate of prime-tuple cancellation is made.

```js
function tail(f,D,n,l=0){return n+l-[...Array.from({length:D},(_,i)=>Math.floor(n/D)+(i<n%D?1:0)),...Array(l).fill(1)].sort((a,b)=>b-a).slice(0,f).reduce((a,b)=>a+b,0);}
function solve(e,t,f,H,c,k,S=2*k){const D=H+1,L=2**k,m=e+2*t+1;if(D<=f||c*(D-f)<m)return null;let best=(c*D+1)*L,w=[];for(let n=0;n<=c*D;n++){if(tail(f,D,n)<m)continue;for(let l=0;S*(n+l)<=best;l++){if(tail(f,D,n,l)<m+1)continue;for(let a=0;a<=n;a++)for(let u=0;u<=l;u++){const cost=L*(a+u)+S*(n+l-a-u);if(cost>best||tail(f,D,a,u)<m)continue;if(cost<best){w=[];best=cost;}w.push([n,l,a,u]);}}}return [best,w];}
for (const [args,goal] of [
 [[0,1,2,3,2,3],58], [[0,1,2,4,2,3],46],
 [[1,1,2,3,2,3],70], [[1,1,2,4,2,3],66],
 [[1,2,1,2,3,5],284], [[1,1,1,4,2,7],654], [[1,1,1,4,2,7,16],656]
]) if(solve(...args)?.[0]!==goal) throw Error("budget");
```
