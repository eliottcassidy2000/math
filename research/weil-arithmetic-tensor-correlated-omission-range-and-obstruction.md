# Omitting 32% can reverse the all-one-outlier comparison

The [many-omission bound](https://github.com/eliottcassidy2000/math/blob/331f308410df847d01e231ba27d3c8ead675e218/research/heraclitus-fourier-leakage-many-omissions-sine-sum-budget.md) gives a sufficient range below 27.46% for every one-outlier to beat every multisite measure on one masked half-system. In the joint large-prime, large-mass regime, correlated Fourier losses improve the universal guarantee to **every fixed fraction below 2/7 (28.57%)**. A symmetric three-site construction reverses the comparison at **32%**. These statements concern uniform pairwise domination, not whether some other one-outlier still wins or what the full Pareto front is.

Let p be odd prime, use a set of representatives of the nonzero character pairs ±k, H=(p−1)/2, and retain a fraction 1−s of them. Since all magnitudes are invariant under sign, use k=1,…,H. Write λ_d(k)=2−2cos(2πdk/p). For m integral unit atoms, the normalized squared modulus is 1−Σ w_d λ_d(k)/m², where the w_d count unequal-site pairs by absolute difference. Compare with a one-outlier at difference c, whose loss in squared modulus is uλ_c(k) with u=(m−1)/m². The leakage budget of a mask is the sum of −log of the normalized Fourier magnitude over its retained indices.

## Universal comparison via correlation

A measure with ≥3 occupied sites has W=Σw_d≥2m−3. Put r=(2m−3)/(m−1). Its sum of squared-modulus deficits on the retained set is at least u times the smallest retained sum of rλ_a, over nonzero a. It suffices to compare that sum against the retained sum of λ_c for each c, with a margin. Under uniform k in the full half-system let g=rλ_a−λ_c. Its mean is (r−1)p/H, tending to 2. Its variance for a≠±c is 2(r²+1)+O(1/p), by finite Fourier orthogonality: averages of any nonconstant cosine are −1/(p−1) and products follow from the two sum/difference frequencies. For a=±c the variance is 2(r−1)²+O(1/p), no larger. These error bounds are uniform in all nonzero a,c and masks.

If R is the retained set of fraction 1−s, center both g and its indicator and use Cauchy–Schwarz:
```
E[1_R g] ≥ (1−s) E[g] − sqrt(s(1−s) Var(g)).
```
In the joint limit the right-hand side is 2(1−s)−sqrt(10s(1−s)), uniformly positive for s bounded above by any fixed value less than 2/7. Finally −log|hat μ/m| is at least half the squared-modulus deficit, even for a zero coefficient; for one outlier it is uλ_c/2+O(u²) uniformly. The positive normalized margin dominates accumulated O(Hu²). Thus the comparison holds for all sufficiently large p and m, no relative growth condition.

## A 32% obstruction with two symmetric outliers

Take E=(m−2)δ₀+δ₁+δ_{−1}, against the one-outlier at difference 2. Omit precisely k/p≥17/50; this is 8/25 of the half-system in the limit. The log-leakage difference per character, multisite minus one-outlier, is
```
(2λ_1(k)−λ_2(k))/(2m) + O(1/m²),
```
uniformly, since the actual unequal pair weights are 2(m−2) at distance 1 and 1 at distance 2. Set x=k/p. The limiting function is f(x)=2−4cos(2πx)+2cos(4πx), with full integral 1 on [0,1/2]. But
```
∫_(17/50)^(1/2) f(x) dx
 = 8/25 + (2/π)sin(17π/25) − (1/(2π))sin(34π/25)
 > 1.0015.
```
For an elementary rational check, reduce the two sines to sin(8π/25) and −sin(9π/25); use 3.14159265358979<π<3.14159265358980, and the degree-9 and degree-11 alternating sine truncations on [0,1.14] for upper and lower bounds. The retained integral is strictly negative. Riemann summation over a fixed interval and the uniform expansion show that the three-site measure has strictly **smaller** retained log leakage than the specified one-outlier at all sufficiently large p and m. As emphasized above this does not disprove one-outlier sufficiency.

## Archive links

- [Half-systems on odd abelian groups](https://github.com/eliottcassidy2000/math/blob/6f22e25a94fa03cb739516addaeaac745b82db5c/research/littlewood-arithmetic-tensor-mirror-halves-all-mass-pareto.md): the finite all-mass uniform bounds give a complementary regime. Here correlated rather than independent estimates on the missing marks improve the joint asymptotic.
- [Seven-clock pair-weight proof](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md): pair-distance counts again carry the deficits. The new counterexample exploits that +1 and −1 share a class, doubling its leading coefficient.
- [Lucas carry tensor with two outputs](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md): joint use of indexed residues preserves information lost by separate aggregate bounds. The correlated-loss estimate is for the Fourier register only, not for actual prime runs.
