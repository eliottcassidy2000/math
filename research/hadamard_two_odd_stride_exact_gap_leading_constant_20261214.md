# Two arbitrary odd strides: the exact leading forbidden-gap constant

The [exact stride-one one-seam theorem](https://github.com/eliottcassidy2000/math/commit/c21d249e747009e7b9e4938e20814320d9958ff7) has leading coefficient 1/(4d). For distinct coprime odd a,b, the binary motif
```
B=(1+z^a)(1+z^b)
```
has, at odd m, optimal mean mark density
```
ρ_m = m/4 + 1/(4ab m) + O_(a,b)(m^(-2)).
```
For non-coprime odd strides, divide both by their gcd before computing the coefficient, since each gcd lane has the same optimization. Even m attains counting equality. This gives the exact leading constant for two strides, not an exact optimal period formula for all a,b.

**Two marks spend the excursion in a quiet window.** The only repeated root is −1, of multiplicity two. Thus on an exact window the two-step periodic register is an affine drift: on extending the recurrence integrally, x_(i+2ab)−x_i=(-1)^i S with S an integer (the contribution of every simple root vanishes after 2ab). This S is odd. Indeed put u_i=x_i+x_(i+a), so an exact solution satisfies u_(i+b)=m−u_i. Iterating the a-step equation 2b times writes the displacement as a signed alternating sum of those 2b u values. Pair terms b apart: since a,b are odd, u_(i+(l+b)a)=m−u_(i+la), and each pair contributes an odd integer. There are b odd-contributing pairs.

For any full B-window at the start of a run, exactly two of its four marks decline with successive jumps 2ab. After t such jumps that are still inside the run, both declining marks are nonnegative. Therefore their two original values together were at least 2t|S|, while the entire original B-window sums to m. This forces t≤m/2 and bounds zero runs by ab m+O_(a,b)(1). This incident-sum argument improves the bound obtained from tracking only one drifting coordinate. A periodic integer cover must pay at least one slack unit per ab m+O(1) sites.

**One integral seam reaches the coefficient.** Choose an odd period N≡1 mod 2ab and mN≡−1 mod 4. The cyclic map B has determinant ±4 because at each root ζ, ζ^N=ζ. Its image consists exactly of integer vectors whose sum is divisible by four (inclusion by evaluating at 1, then equality of indices). Thus the clean constant m plus one slack unit at a specified site has a unique periodic integer preimage.

The rational inverse has partial fraction form
```
1/B(z) = 1/[ab (1+z)^2] + terms with only simple poles at roots of unity.
```
The coefficient of the double pole follows by evaluation of B/(1+z)^2 at −1. For N≡1 mod 2ab, each simple pole term has bounded cyclic inverse coefficients: the inverse of 1−z/ζ is the geometric word divided by 1−ζ^(−N). The centered cyclic Green word of (1+z)^2 comes by squaring the word ((−1)^i/2) on the odd cycle. Its coefficients are (−1)^i(2i+2−N)/4, hence bounded in absolute value by N/4. The preimage of the slack seam is consequently bounded below by −N/(4ab)−O_(a,b)(1). Adding the response m/4 to the uniform part gives a nonnegative integral schedule whenever N≤ab m−C_(a,b). The two elementary period congruences are compatible and cost only O_(a,b)(1) in choosing the largest such N. Its excess is exactly 1/(4N), matching the lower coefficient.

The same proof gives a physical reading of the ab factor: it is both half the time between successive drift readings and the reciprocal coefficient of the double-pole part of the inverse. No arithmetic prime-gap assertion is involved.
