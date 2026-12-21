# Three-short wheel price: retaining the actual tail weights gives 32/25

[Erdős's equal-run test](https://github.com/eliottcassidy2000/math/blob/94ed5a68f8173a74a48573139f3e6618fa8eeb68/research/erdos-gilbreath-three-short-gaps-exact-wheel-and-primorial-bracket.md) proves a (7/5) upper coefficient for (log B_{min}/M) at (t=2^n), n odd, (M=(t-2)/3). The coefficient can be reduced to **32/25**, using the exact varying sizes of the forbidden intervals rather than their maximum. The lower coefficient 1 remains. This is a wheel-admissibility theorem, not an occurrence claim for actual primes.

Use the same pattern ((A B^M)^3), (B=P(bM)) with any fixed (b>32/25) sufficiently close to 32/25, and force A≡0 mod 6. Align the three runs by (A\equiv-MB) at each unforced prime through (alpha M), with (alpha=21/10). The candidate interval (0<A<B) then has (exp((2b-\alpha+o(1))M)) members of one CRT progression. At every remaining prime p the bad phase proportion is
```
 r_p=(3M+5−p)/p       for αM<p≤3M+4.
```
Here the large-prime case of the exact wheel test applies. The number m of tail primes is (((3-\alpha)+o(1))M/\log M). Set κ=23/45 and truncate at the largest odd inclusion–exclusion order k≤κm. The CRT rounding error, divided by the count of progression members, is at most
```
 exp([κ(3−α)−(2b−α)+o(1)]M)=exp([64/25−2b+o(1)]M).
```

**Weighted Bonferroni.** Divide the first omitted elementary symmetric sum by the independent surviving fraction (prod_p(1-r_p)). For any fixed (u>1) the ratio is at most
```
 u^(−k−1) · ∏p [(1+u r_p)/(1−r_p)].
```
The prime number theorem on this fixed band turns its log divided by m into a limit at most
```
 −κ log u + (3−α)^(−1) ∫[α,3] log((1+u(3/x−1))/(1−(3/x−1))) dx .
```
For (u=15/2) the positive integral average is 1.025716… while κ log u is 1.029839…, so the ratio decays exponentially in m. For an exact sign check put (F(z)=z\log z-z); the integral average is
```
 ((F(177/10)−F(6))/13 − (F(6)−F(12/5))/4) / (9/10).
```
It lies in (1.025,1.026), while κ log u lies in (1.029,1.030), by the rational expansion (log z=2\sum_{j=0}^{99}w^{2j+1}/(2j+1)+E), (w=(z-1)/(z+1)), with (0<E<2w^{201}/(201(1-w²))). Since all r_p stay uniformly below one, the main term fraction is exp(−O(m)), larger than both relative losses after dividing each by the main fraction. Thus a valid A exists. Letting b decrease to 32/25 gives limsup log B_min/M≤32/25, or **32/75 relative to dyadic depth**.

The [one-short weighted shift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cc9ca60229d5daa27c43a61ce4bb559941472660/abstract-concepts/gilbreath-one-short-shift-density-endpoint-and-wheel-mean.md) distinguishes raw survivor counts from local weights; [the shorter one-short progression](https://github.com/eliottcassidy2000/math/blob/6ce58050302a09c9aa8ea55ce5b004c09c665bf7/research/weil-gilbreath-exact-primorial-with-power-saving-short-gap.md) supplies the interval-error comparison; and [named triangular halting rails](https://github.com/eliottcassidy2000/math/blob/8542c27f8d7451664d9cdb0f88b504672712579b/research/weil-triangular-clock-exact-metric-one-variable-per-port-arc.md) are the analogous setting where preserving labeled contributions buys more than a single worst-case bound. There is no inference from an admissible palette to actual prime occurrence.
