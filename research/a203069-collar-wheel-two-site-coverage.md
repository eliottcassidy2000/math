# A203069: how much of the eleven-prime collar can a finite wheel force?

Status: **exact** wheel counts and negative dependence; **conditional** prime-tuple asymptotic.

The [collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb) requires, apart from the finite prefix, that the center satisfy p = 47 mod 210, all eleven offsets in B = {-30,-28,-24,-18,-16,-10,-6,-4,0,6,12} be prime, and both p−36 and p−34 be composite. A [third-pair replay](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce) gives one progression forcing both composites; here is the count over **all** progressions on any finite wheel, including the ones it misses. “Unread” denotes an unqueried primality bit, not a missing permutation value.

## Exact wheel calculation

For each prime q from 11 through z, let A_q be the residues r for which every r+b avoids 0 modulo q, and let m_q=|A_q|. Put x_q=1 if 36 mod q lies in A_q and 0 otherwise; similarly y_q for 34. For p>z+36, a prime divisor from this wheel certifies compositeness at the corresponding collar site. The two exceptional residues at any q are distinct: a single q cannot certify both sites.

Uniformly over the admissible classes modulo 210 times the product of these primes, CRT makes the local choices independent across q. Thus the fraction forcing both composites is exactly
```
F(z) = 1 − product(1−x_q/m_q) − product(1−y_q/m_q)
         + product(1−(x_q+y_q)/m_q).
```
The last product cannot be replaced by the product of the two margins. For each q with x_q=y_q=1 it is strictly smaller, so the two indicators of wheel-certified compositeness are negatively correlated. At q=11 and q=13, for instance, an independence calculation gives 5/27 rather than the actual 1/9. This finite-wheel obstruction is a count of residue classes, not a statement about correlations of primality.

| Wheel through | All classes | Both composites forced |
|---:|---:|---:|
| 11 | 3 | 0 |
| 13 | 9 | 1 |
| 17 | 63 | 11 |
| 19 | 504 | 128 |
| 23 | 6,048 | 1,716 |
| 29 | 108,864 | 34,428 |

The unique double-forcing class through 13 is 47 mod 30,030. The second and third real centers instead both equal 27,347 mod 30,030: their p−34 is divisible by 11, but the least prime divisors of p−36 are 263 and 568,619, respectively. Thus even the wheel through 29 misses both of these actual double misses. “Fails to certify” and “rejects” are different decisions. Through 997 the wheel certifies both collars for about 65.427% of admissible *classes*.

### Calibration against the fourth pair and the 33:28 ratio

The [fourth-pair replay and independent sieve argument](https://github.com/eliottcassidy2000/math/blob/543ab9c57ea63aa0c87669cf22af9dc825bf72e5/research/a203069_fourth_double_miss_and_collar_asymmetry_20261213.md) give least collar prime factors 11 and 167 there. The minimum sufficient wheel cutoffs for the first four double misses are therefore **13, 263, 568,619, 167**, in chronological order. The [fifth-pair replay](https://github.com/eliottcassidy2000/math/commit/0fecc5c6076710dacb460e57ca2619aa3fec2562) adds cutoff **31**, from least factors 31 and 11. The cutoff is the maximum of the two least divisors, not a monotone function of center size.

That paper's 33:28 ratio has an unconditional finite-wheel counterpart. For every cutoff z≥23 the exact probabilities of *not* certifying the two collars have ratio 33:28. Their product quotient cancels every local term except q=13,17,23, where the quotients are 3/2, 6/7, 11/12 respectively. This is an equality of finite residue counts even though interpreting it as a ratio of prime failures at large centers remains conditional. The independent sieve gives D(X)=T(X)+O(X/log^12 X) and so removes the need for a progression-by-progression hypothesis for the asymptotic D(X)∼T(X); the proof below is the elementary CRT alternative when fixed-progression information is available.

## Conditional asymptotic using only eleven-form inputs

Assume Hardy–Littlewood for the eleven forms p+b on each fixed admissible progression above 47 mod 210 (including the progression modulo 210 itself). No twelve- or thirteen-form asymptotic is needed. On any fixed wheel every surviving class has the same leading weight: at a wheel prime the divisibility condition for each form is already decided, while at primes outside the wheel the progression's invertible step preserves the number of excluded residues. In the variable p, the weight per surviving class is the total weight divided by the number of such classes.

Let T(X) count all the eleven-prime centers in 47 mod 210 up to X, and D(X) those with both collars composite. The lower count from the wheel is asymptotic to F(z)T(X) for fixed z; the upper count is T(X). For q>48, all eleven forbidden residues are distinct, and both collar residues are allowed (each of their differences with the core sites is nonzero and at most 48). Thus x_q=y_q=1 and m_q=q−11, and divergence of the sum of prime reciprocals gives F(z)→1. Taking X→∞ first, then z→∞, proves D(X)∼T(X) under the stated eleven-form hypothesis. No estimate uniform in a growing wheel, or unconditional infinitude, is claimed.

## Small replay

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const primes=[];
let D=1n, U=1n, V=1n, N=1n;
for(let q=2;q<=997;q++){
  if(primes.some(p=>q%p===0)) continue;
  primes.push(q);
  if(q<11) continue;
  const allowed=r=>B.every(b=>(r+b)%q!==0);
  const m=Array.from({length:q},(_,r)=>r).filter(allowed).length;
  const a=+allowed(36%q), b=+allowed(34%q);
  D*=BigInt(m); U*=BigInt(m-a); V*=BigInt(m-b); N*=BigInt(m-a-b);
  const count=D-U-V+N;
  if(q<=29) console.log(q,String(count),String(D));
  if(q===997) console.log(Number(count*1000000000n/D)/1e9);
}
```
