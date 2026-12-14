# Equality at the fresh-power cubic cutoff is exactly the prime-square-plus-one lane

[Neményi's cubic bound](https://github.com/eliottcassidy2000/math/blob/b2555d777f3429b445c774b3619e1b68ddc68f78/research/erdos_straus_fresh_power_cubic_cutoff_and_small_base_cubes_20261214.md) gives D≤(m−1)³ for successful fresh powers of exponent ≥3 in the fixed +1 Type II prefix and exhibits examples attaining it. **Equality holds exactly at m=q+1, D=q³ with q=t²+1 prime and t positive even. Every such terminal has exactly one unordered compatible primitive divisor pair: (q−t,q+t).**

For m≥4 an equality case has D≥m². Its fresh base q<m and cofactor s obey D≤q(m−1)²/s. Equality forces s=1, q=m−1, and exponent three. Now Y=q²−q+1 and the earlier overlap is precisely q: the least multiplier for q² modulo m is q, so q² first occurs at D, whereas q already occurs earlier. The compatibility test is therefore existence of a coprime pair a,c with ac dividing Y and q dividing a+c.

## Diophantine rigidity even without primality or coprimality

Consider positive integers q,a,c,r,k with
```
rac=q²−q+1,   a+c=kq.
```
For each fixed r,k, if a solution with q≥2 exists, then k=2,r=1. We do not assume q prime or a,c coprime in this step.

If k=1, slide the base into the sum, q=a+c. This gives the quadratic in c with constant term a²−a+1 and other root c'=(r−2)a+1−c. At a solution ordered a≤c, the positive integer c' is strictly below a if a>1. It gives another positive solution at smaller q=a+c'. Descend to a=1, when cc'=1 forces c=1 and r=3. But any solution with the same r=3 and q>2 violates 3ac≤3q²/4<q²−q+1. Hence k=1 has only the q=2 boundary, not a cutoff equality case.

If k≥2, **conjugate the base q itself**, not the divisor c:
```
F(Q)=Q²−(rk a+1)Q+r a²+1.
```
Take a≤c. Because ac≤q²−q+1<q² for q>1, one has a<q. But F(a)=[1−r(k−1)]a²−a+1≤0. The other root q'=rk a+1−q is a positive integer (product ra²+1) and lies at or below a, hence below q. Reset c'=kq'−a; then rac'=q'²−q'+1>0. This preserves r and k and strictly lowers q. The descent terminates at q=1, where r=a=c=1 and k=2, proving the rigidity. With r=1,k=2, completing the square gives (q−a)²=q−1 and fixes the unordered pair.

For a prime q≥3 this means q=t²+1 with t positive even. Conversely that pair has product Y and sum 2q. It is primitive: both factors are odd and a common odd prime would divide both q and t, impossible. Thus it opens the terminal by the same compatibility criterion. At q=101 the pair is (91,111), with no other compatible unordered pair, not merely one successful construction.

The [Lucas atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/5dfc170a82df742859fad6e2ecaf8bb3401aa5d5/abstract-concepts/lucas-summand-graph-fresh-square-type-ii.md) uses Vieta on a **factor** while keeping the square target's carrier fixed. Here that fails to isolate the cubic equality family: instead conjugating the **base parameter** forces the two slack variables (unused product factor and sum multiplier) to their unique values. This is a transfer of the descent method, not an identification with Lucas primes.

A [replay script on main](https://github.com/eliottcassidy2000/math/blob/main/research/erdos_straus_fresh_power_cubic_cutoff_equality_replay_20261214.js) checks 1,437 odd primes through 12,000 and obtains 18 equality bases, each with exactly one unordered pair. No assertion is made about infinitely many q=t²+1 primes or the unrestricted Erdős–Straus conjecture.
