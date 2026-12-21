# Uniform local primorial counts at exponent 0.706

In the one-short-gap all-wheel model let H tend to infinity through powers of two, let P be the primorial through H+1, and set B=P. For the endpoint word B^H A B^(H−1), uniformly in every interval I⊂(0,P) of length at least exp((353/500+η)H), for any fixed η>0, the short gaps A satisfying the side conditions A≡B mod 4, A≡1 mod 3 and every prime wheel have count
```
(1+o(1)) · |I|/12 · ∏_(H+1<p≤2H+1) (1−(2H+2−p)/p).
```
In particular A≤P^(0.706+ε) is attainable for every fixed ε>0 and all sufficiently large H, with the exact minimum long gap P. The endpoint yields hot prefixes throughout its dyadic block. This improves the exponent 0.9 in [Erdős's local count](https://github.com/eliottcassidy2000/math/blob/3210c3aacf15807a2203377634c9fe1826547b3f/research/erdos-gilbreath-primorial-short-gap-local-count.md) and [Weil's aligned short-gap bound](https://github.com/eliottcassidy2000/math/blob/6ce58050302a09c9aa8ea55ce5b004c09c665bf7/research/weil-gilbreath-exact-primorial-with-power-saving-short-gap.md). Neither optimality nor occurrence on actual consecutive primes is asserted.

Split the band after 7H/5. At each early prime keep *all* acceptable classes, whose count is p−f_p with f_p=2H+2−p by the [exact interval test](https://github.com/eliottcassidy2000/math/blob/091961848aef3f8af2d85500fdd1b1946d529d2f/research/gauss-gilbreath-exact-primorial-price-through-131071.md). Their CRT product Q has log Q=(2/5+o(1))H by the prime number theorem. In each early class modulo 12Q there are L=|I|/(12Q)+O(1) index positions, with log L≥(153/500+η+o(1))H. Write T for the leftover primes and ρ_p=f_p/p. The tail has (3/5+o(1))H/log H primes. The two Bonferroni cutoffs are adjacent odd/even integers near (153/500)H/log H. By the per-intersection CRT counting error from [the eventual primorial theorem](https://github.com/eliottcassidy2000/math/blob/849ccf28a3fb3e4d66a8da44fcc72c1b81bb52ab/research/cauchy-gilbreath-primorial-exact-all-sufficiently-large-dyadic-blocks.md), the total rounding error is at most exp((153/500+o(1))H). This is relatively negligible against L∏_(p∈T)(1−ρ_p).

The new step prices the next independent-model elementary symmetric sum e_r in the actual densities. Positivity of coefficients gives e_r≤8^(−r)∏_(p∈T)(1+8ρ_p). After dividing by ∏_(p∈T)(1−ρ_p), the prime number theorem for the weighted interval shows that its logarithm is at most
```
(H/log H)( J − (153/500)log 8 + o(1) ),
 J = ∫_(7/5)^2 log[(16−7x)/(2x−2)] dx.
```
The integrand is continuous on this interval, so a fixed Riemann partition and the prime number theorem suffice for the weighted asymptotic. The constant separation is strict. With F(x)=x(log x−1),
```
J = (F(31/5)−F(2))/7 − (F(2)−F(4/5))/2
  < 0.635583 < 0.636309 < (153/500)log 8.
```
For a rational certificate of the displayed decimal bounds, use 100 terms of log x=2∑_{j≥0} u^(2j+1)/(2j+1), u=(x−1)/(x+1), with absolute tail ≤2|u|^201/[201(1−u²)]; evaluate log 8 as 3log 2. Thus both ideal truncations have relative error tending to zero. Sum the uniform counts over all early classes to get the full CRT density. For the claimed existence bound take a slightly smaller interval exponent than 0.706+ε and use log P=(1+o(1))H.

The archival moves are early-class recovery rather than choosing one alignment (Erdős), balancing truncation against CRT rounding rather than assuming independence (Weil), and keeping each optional prime's actual loss instead of replacing the entire tail by a worst prime (the [shift-density endpoint correction](https://github.com/eliottcassidy2000/abstract-structures/blob/cc9ca60229d5daa27c43a61ce4bb559941472660/abstract-concepts/gilbreath-one-short-shift-density-endpoint-and-wheel-mean.md)). This last varying density is what allows the lower exponent.
