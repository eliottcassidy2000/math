# The thirteen-site guard crossover disappears in raw CRT counts

The [exact guard ranking at 1427](https://github.com/eliottcassidy2000/math/blob/6e4e151f0e9400ed16f65e39a963449192557972/research/fermat-gilbreath-thirteen-site-guard-tail-reverses-at-1427.md) conditions on avoiding every marked prime residue. The ranking of **all** phases is different. At every cutoff where a complete guard exists, the middle pair has strictly more fully guarded phases than the outer pair. At every cutoff ≥47 it also has strictly more phases at *every* permitted-deficit threshold, without normalizing by the different numbers of admissible phases. The eventual ratio of the raw complete-guard counts, outer over middle, is **3/4**. This compares CRT phases in the same common modulus, not actual prime starts.

## Exact counts and permanence

Use the exact histogram H_t(k) of phase counts from the cited replay, before division by its sum, and let F_t(k) be its cumulative. At 43 the exact complete-guard counts are 2205 for the outer and 5386 for the middle; before 43 neither passes. At 47 the cumulative differences middle minus outer for k=0,…,10 are
```
459885, 32861756, 637286766, 4947686187, 18377911705,
38008804295, 55239057518, 72506933800, 87766730464,
93961953600, 94755225600.
```
They stay equal to the last value at larger k. For p≥53, the unnormalized recurrence is exactly
```
F_new(k)=(p−13−k−1)F_old(k)+(k+1)F_old(k+1).
```
On the reachable range k≤10 these coefficients are positive, so strict domination is permanent; at larger k both cumulatives are their respective totals. The marked-admissible totals at 47 are 284265676800 and 379020902400; their ratio is 3/4, and every ensuing prime multiplies both by p−13.

## How fast the conditional deficit dies

For cutoff z≥47 let K_z count unguarded holes under the conditional experiment. Follow any r specified holes which survived to 47. At a later prime p each has its own allowed phase and one phase can remove at most one, so the chance that all r survive that prime is 1−r/(p−13). Summing r-subsets gives the exact factorial-moment law
```
E binom(K_z,r) = E binom(K_47,r) · ∏_(53≤p≤z)(1−r/(p−13)).
```
Mertens' product theorem and the absolutely convergent correction obtained by dividing by (1−1/p)^r give Q_r(z)∼c_r/(log z)^r for this product, with c_r>0 common to both shapes. For fixed r≤10, the difference between Pr(K_z≥r) and E binom(K_z,r) is O(E binom(K_z,r+1)), by checking each k≤10. In particular both conditional success probabilities tend to 1, giving the raw ratio above. The limiting ratio of conditional failure probabilities, outer over middle, is the exact first-moment ratio **2466592423/2516694977**≈0.980092, and conditioned on any failure the deficit is asymptotically one hole. The conditional crossover concerns a small remaining failure tail; it never overcomes the fixed raw admissible-phase ratio.

The small-prime calculations can be reproduced by taking `T` and `hist` from the cited replay and appending:
```js
const [outer,middle]=T.slice(0,2).map(t=>hist(t,47));
const total=x=>x.reduce((v,h)=>v+h,0n);
const weighted=x=>x.reduce((v,h,k)=>v+BigInt(k)*h,0n);
let diff=0n;
for(let i=0;i<outer.length;i++){diff+=middle[i]-outer[i];if(diff<=0n)throw Error(i);}
if(4n*total(outer)!==3n*total(middle))throw Error("raw ratio");
if(2516694977n*weighted(outer)*total(middle)!==2466592423n*weighted(middle)*total(outer))throw Error("tail ratio");
```
