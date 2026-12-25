# A phase discriminant reads both itinerary clocks

This extends [Heraclitus's algebraic height tariff](https://github.com/eliottcassidy2000/each-problem/commit/8a84d7502333f03aebafc92d1ee6faac8cf221ed). Let η=x₀+c₀ have degree d≥2, and let c_j=(3^K/2^L)η−x_j, with K,L the accumulated odd and shortcut counts, and x_j integral. Write a_j for the positive leading coefficient of the primitive integral minimal polynomial f_j of c_j, and Δ_j for its signed discriminant. No real boundedness assumption is needed below.

Once L exceeds all dyadic conjugate valuations of η and K clears all its ternary denominators, a_j=A·2^(dL), for one fixed positive rational A. Indeed the valuation of a_j at a prime p is the sum of the negative parts of root valuations in an algebraic closure of Q_p (multiplicativity of the Gauss norm). At 2 every conjugate has valuation v₂(η_i)−L, independent of the integer x_j. At 3 all roots are integral and the leading coefficient is a unit. At every other prime the multiplier is a unit and an integer recentering cannot change a negative root valuation or turn an integral root nonintegral.

All pairwise root differences are multiplied by R=3^K/2^L. The leading-factor power in the discriminant is 2d−2 and the root-difference power is d(d−1). Therefore
```
Δ_j = A^(2d−2) disc(minpoly_monic(η)) · (2^L 3^K)^(d(d−1)).
```
In particular, between any two mature rungs, the changes in the dyadic and ternary valuations of Δ are respectively d(d−1) times the changes in L and K. This recovers both count increments from one invariant, even when the real marked phase stays bounded. Degree one is excluded: there is no discriminant signal.

Replacing x_j by a second physical integer y_j with the same multiplier simply translates the polynomial by an integer, so it preserves both the primitive leading coefficient and the discriminant. A paired integer recentering alone cannot compete with the growth. This does not exclude an argument exploiting different slopes or new algebraic relations between the tracks, and does not imply descent.

## Replay
For c₀=√2/3, take the first 32 genuine shortcut steps of each starting integer from 1 to 1,000. At each prefix with L≥3 and K≥1, put B=3·2^L and C=3^(K+1)x₀−Bx_j. Divide the coefficients [B²,−2BC,C²−2·3^(2K)] by their gcd. Compute b²−4ac for the resulting primitive quadratic aX²+bX+c. All 29,756 prefixes give v₂(Δ)=3+2L−2v₂(9x₀²−2) and v₃(Δ)=2(K−1). The dummy phase tests the arithmetic identity only.

Archive comparisons: [centered score as a signed incidence read](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5) separates the effect of recentering from genuine data; the [Lucas two-mode transfer](https://github.com/eliottcassidy2000/math/commit/1e9ddd9d69d408570f70cb350a41615e231bf5f3) exhibits multiplicative amplification hidden by a coarse trace; the [Eisenstein norm calculation](https://github.com/eliottcassidy2000/math/commit/0d181b43d51f4d5f9031045961a41beca6bf8151) is a different arithmetic constraint that retains information beyond an ordinary size comparison.
