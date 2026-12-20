# The cap-nine carrier advantage reverses at most once along any fresh CRT wheel

For the [two fixed Gilbreath carriers](https://github.com/eliottcassidy2000/math/blob/62e80d3875322e285e11c8708691f66c1ed7fc14/research/gilbreath-cap-nine-carrier-exact-erosion-law.md), take fresh primes larger than both diameters, 32 and the old wheel primes. Work per eligible old phase, retaining all sites at the old primes. Let the advantage be the 32-site phase count minus the 30-site count, divided by F(L+4), where F(t)=∏(p−t) over fresh primes. This normalization is essential: counts at different banks are not on the same denominator.

**At lengths 22 and 23 the normalized advantage first rises and then falls, along every ordering of the fresh primes.** Once a strictly winning nonempty bank has become tied or losing, every strict superset loses. A sequence with ∑1/p divergent necessarily crosses. At length 24 each added prime strictly increases the normalized advantage, which is positive as soon as there is a fresh prime. This strengthens [Euler's first-two-primes and growing-wheel endpoints](https://github.com/eliottcassidy2000/math/blob/108fce0be584f0748e86bd984298f41f6f7bb453/research/euler-gilbreath-carrier-two-prime-exact-reversal.md); the primes need not be taken in increasing order.

## Length 23: two ordered clocks

Write P_j=∏(1−j/(p−27)). The normalized advantage is G=−1+4P₁−4P₂+P₄. Upon adding a prime with x=1/(p−27), its increment is −4xP₁H, where H=1−2R+S and R=P₂/P₁, S=P₄/P₁. With y=x/(1−x), updating the clock gives

    H_new − H = y(2R−3S).

The ratio S/R decreases strictly because each multiplier is (1−4x)/(1−2x)<1. Thus H initially decreases, then increases, with at most one change of increment sign. H starts at zero and is strictly negative after the first prime. Consequently the increment of G is first positive (after its first zero increment), and once it is negative it stays negative. If reciprocal mass diverges, all P_j with j>0 tend to zero, so G tends to −1. For the upward-closed assertion, order any proposed superset with the tied or losing bank as its prefix. A zero on the descending branch is strict afterward.

## Length 22: one decreasing clock

Now use P_j=∏(1−j/(p−26)). The normalized difference is G=−1+8P₁−9P₂+P₃+P₄. Put R=P₂/P₁, S=P₃/P₁, T=P₄/P₁. The increment is xP₁H with H=−8+18R−3S−4T, and the update is

    H_new − H = y(−18R+6S+12T) ≤ 0.

The inequality follows from R≥S,T and is strict after one prime. Since H begins at 3, G first rises, and can turn only once. It again tends to −1 for a divergent bank. By contrast at length 24 the normalized difference is 1−P₂−P₃+P₄ with p−28 in the products. Its increment is x(2P₂+3P₃−4P₄)>0, since both P₂ and P₃ are at least P₄>0.

The identities use named site sets to form the signed union ledger, then forget names only once the primes are large enough to see separate offsets. This is an instance of the [marked clock versus quotient distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): total mass drives the limiting clock, but the signed product comparison and its update need the different channels.

## The first finite-prime correction to the silver-ratio cutoff

At length 23 let x_p=1/(p−27), M_j=Σ x_p^j, and L₀=log(1+√2). Near M₁=L₀, as max x_p→0, Taylor expansion of log P_j gives

    G = g(M₁) − (M₂/2)g''(M₁) + O(M₃),
    g(s) = (1−e^(−s))²(e^(−2s)+2e^(−s)−1).

Indeed M₂²≤M₁M₃, so the squared-exponential remainder is caught by O(M₃) on a fixed compact M₁ interval. At L₀, g'<0 and g''/g'=5/√2−2 by differentiation. Hence the sign near the crossing is the sign of g'(L₀) times

    M₁ − L₀ − (5/(2√2)−1) M₂ + O((M₁−L₀)² + M₃).

At M₁=L₀ the larger carrier is still favored to first order. Concentrating reciprocal mass in fewer primes shifts the comparison away from the simple independent-site cutoff. The formula is a sign expansion for actual finite banks, not a claim that a discrete prime bank can attain an exact tie. The whole result is a wheel-phase result, not a prime adjacency theorem.
