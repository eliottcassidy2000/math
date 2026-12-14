# Balanced semiprimes have a square-root worst-case multiplier threshold

The [density-one result](https://github.com/eliottcassidy2000/math/blob/db66eb5a0709847e6f572ff4285d613f43f9d4d7/research/weil_balanced_semiprime_multiplier_cubic_threshold_20261214.md) places the typical first-center Hart multiplier at exponent 1/3. The **worst-case exponent is 1/2**, even for prime factors with ratio tending to 1.

Fix any number J of consecutive extra midpoint offsets to allow after ceil(sqrt(kn)). In every sufficiently large interval [X,2X] there are at least c_J X^(3/4)/(log X)^2 distinct semiprimes n=qr, q and r asymptotic to one another, such that no multiplier k≤c'_J sqrt(X) gives a proper-gcd square certificate in any allowed offset. Conversely for any fixed balanced range c sqrt(X)≤q≤r≤C sqrt(X), every such n has a proper-gcd certificate at the first midpoint for some k≤C' sqrt(X). This bounds the multiplier **size**, not the number of probes needed to discover it.

## Why a small multiplier cannot balance the split

Set Y=sqrt(X) and put q,r in [Y,1.1Y]. Write Δ=r−q. We choose constants 0<A<B with Δ in [A sqrt(Y),B sqrt(Y)] and A sufficiently large in terms of J. If k≤cY for a small fixed c, k<q,r, so a split of kn that gives a proper gcd with n must put q and r in different factors. Relabel the factors as u q and v r, for positive integers u,v. Let their midpoint be M, and set L=J+1. Passing requires M≤sqrt(kn)+L. In particular both u,v are O(sqrt(k)+1), from u q,v r≤2M, and

`(u q−v r)^2 = 4(M²−kn) ≤ 8LM.`

If u=v, then M=u(q+r)/2≤1.1uY, while the left side is u²Δ²≥u²A²Y. Taking A²>8.8L rules this out even for u=1. If u≠v, then |uq−vr|≥Y−vΔ≥Y/2 for all sufficiently large Y once c is small enough in terms of B. This contradicts 8LM=O_J(Y^(3/2)). Thus the obstruction is a narrow intermediate gap between nearly equal factors: equal multiplier sides cannot close it, while unequal multiplier sides overshoot it.

## Many prime pairs in the needed gap band

The prime number theorem gives N∼0.1Y/log Y primes in [Y,1.1Y]. Partition the interval into at most (0.1+o(1))sqrt(Y)/B cells of width at most B sqrt(Y). Cauchy–Schwarz gives at least (0.05+o(1)) B Y^(3/2)/(log Y)^2 unordered within-cell pairs. Pairs with gap below A sqrt(Y) are at most (0.4+o(1)) A Y^(3/2)/(log Y)^2: for each lower endpoint apply [Montgomery–Vaughan's Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=12) to the following interval of width A sqrt(Y), then sum. Choose B>16A. A positive constant times Y^(3/2)/(log Y)^2 pairs remain; distinct ordered-by-size prime pairs have distinct products, all in [X,2X]. Their ratios tend to one uniformly. No prime-pair conjecture or prime-in-every-short-interval assertion is used.

## Matching upper bound for all balanced factors

Apply Dirichlet approximation to r/q with denominator bound B₀=C₀ X^(1/4), where C₀ is a sufficiently large constant for the balanced range. Obtain u,v≤O(B₀) with positive v and |v r/q−u|≤1/B₀. Use k=4uv, a=uq+vr, b=|uq−vr|. Then a²−b²=kn, while b²≤C² X/B₀² and a≫sqrt(X). Choosing C₀ large makes b²<2a−1 uniformly, which says a=ceil(sqrt(kn)). Also 2u,2v<q,r for large X, so a−b and a+b give proper divisors by gcd, even for q=r. Thus k=O(sqrt(X)) for every balanced input. This is the same approximation as the density-one argument, but balances even the denominator-one boundary instead of removing the exceptional fraction.

The bound applies to arithmetic direct certificates, prompted by [the live-fold Hart replay](https://github.com/eliottcassidy2000/math/blob/d6c46ddbe1049fe416b712ebbf4f0282e52ada6c/research/gilbreath_actual_hot_hart_multiplier_square_bank_20261214.md). It does not show that the long Gilbreath fold selects any member of this exceptional family, or give a lower bound for other factoring methods.


## Sharp tradeoff with a growing midpoint allowance

The same exponent has a uniform two-parameter form. Put Y=sqrt(X) and L=J+1, where the permitted centers are ceil(sqrt(kn)) through ceil(sqrt(kn))+J. For sufficiently small absolute η>0 and **every** integer 1≤L≤ηY, the worst-case multiplier range on balanced semiprimes is

`K_max(X,L) ≍ Y/L.`

The upper implied constant can depend on the fixed balanced range. The lower bound holds for at least c·Y^(3/2) sqrt(L)/(log Y)^2 distinct products in [X,2X], with their factor gap in [A sqrt(LY), B sqrt(LY)] for fixed A,B.

**Lower bound.** Repeat the preceding split test with Δ between A sqrt(LY) and B sqrt(LY). If k≤cY/L then k<q,r. The same inequality is (u q−v r)²≤8LM, now with M≤1.1Y sqrt(k)+L. For u=v it contradicts A²>8.8. If u≠v, use v≤2.2 sqrt(k)+2L/Y to obtain

`vΔ ≤ 2.2 B sqrt(c)·Y + 2B η^(3/2)·Y.`

Choose c sufficiently small and then η sufficiently small so this is ≤Y/2. But the allowed squared difference is at most

`8LM ≤ (8.8 sqrt(cη)+8η²)Y² < Y²/4,`

contradicting |u q−v r|≥Y/2. For the lower count, choose B (say 100A) and then shrink η further so B sqrt(LY)≤Y/1000. Partition [Y,1.1Y] into cells of width B sqrt(LY). Cauchy gives ≫ B·Y sqrt(LY)/log²Y pairs within cells. With explicit constants its lower coefficient is at least .04, for all large Y. Brun–Titchmarsh with gap cutoff A sqrt(LY) discards at most (.4+o(1))A·Y sqrt(LY)/log²Y, uniformly since log(A sqrt(LY))≥(1/2)log Y+O(1). Subtract to obtain the stated family.

**Uniform upper bound.** In the Dirichlet argument take denominator limit B₀=ceil(C₀ sqrt(Y/L)) for a sufficiently large constant. Then b²≪ Y²/B₀², a≫Y, and a−sqrt(kn)=b²/(a+sqrt(kn))<L. Since a is integral, it lies within the allowed centers. Also u,v=O(B₀)=O(sqrt Y), so the candidate still gives a proper gcd, and k=O(B₀²)=O(Y/L). The endpoints of the tradeoff include the first-center worst case (L=1) and constant multiplier range with a square-root-size center budget. It does not say a tester must use every pair (k,center), nor that a fixed small residue wheel realizes this optimum.
