# A conditional nearly-polylog bound for bounded-height runs via a growing joint sieve

[Weil's single-cell sieve](https://github.com/eliottcassidy2000/math/blob/283effad212caf607bceb704153684786978caa8/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md) and [Shannon's joint unit-pivot argument](https://github.com/eliottcassidy2000/math/blob/89125c95949668af60084c870aca7a1992f313dc/research/gilbreath_actual_prime_fixed_depth_joint_divisibility_sieve_20261214.md) hold at fixed block length. Here a coarser explicit sieve lets the number of consecutive constraints grow. It gives a conditional uniform result for **bounded heights**, a stricter condition than a parity or divisibility run.

Fix depth d≥1 and finite height palette A of cardinality K≥1. Consider an actual run of R consecutive normalized heights in A, with all input prime labels in [X,2X]. Assume just that the half-gaps in this run are ≤G≤C_0(log X)^2 (a Cramér-scale cap on this window suffices). For fixed d,K,C_0,
```
R ≤ exp( O_(d,K,C_0)( loglog X · (logloglog X)^2 ) ).
```
The estimate is uniform in the start and in the actual allowed heights, not just for literal zeros or a specified plateau value; for instance all values could lie in {0,1,2,3}. No growth of depth, no Cramér theorem, and no bound for small-fixed-modulus colors is claimed.

## Growing tuple upper sieve in a sliding interval

Suppose k distinct increasing integer offsets with first 0 have span ≤H, and count base points in an interval of length H at which every label is prime and >H^(1/4). For all large H with
```
log H ≥ C k (loglog(3H))^2
```
for a sufficiently large absolute C, their count is at most
```
2H · [ C' k (loglog(3H))^2 / log H ]^k .
```
Here is an elementary truncated inclusion–exclusion proof, avoiding an implicit constant depending on k in the usual [Selberg upper-bound framework](https://jtnb.centre-mersenne.org/item/?id=JTNB_2006__18_1_147_0). Let Δ be the nonzero product of offset differences. Sieve only primes 2k<p≤z not dividing Δ, so exactly k launch residues are forbidden at each. Set J to a large constant times k loglog(3H), rounded to an even integer, and log z=(log H)/(4J). Bonferroni through degree J gives a main term equal to H times the truncated product, and remainder bounded by O(z^J k^J)≤O(H^(1/2)). Indeed every squarefree product contributes an error at most k^ω, and the cutoff product is ≤H^(1/4). Writing λ for the sum of k/p over the good primes, we have λ≤C_1 k loglog(3H); the elementary symmetric sums are at most λ^j/j!. Choose the constant in J so their entire tail beyond J is at most exp(−2λ), hence no larger than the full product Π=∏(1−k/p) (each k/p<1/2). The main term is at most 2HΠ.

To bound Π, `log|Δ|≤k² log H`; discard all primes up to Y=(log H)^3 at reciprocal cost at most loglog Y+O(1). Primes dividing Δ above Y contribute at most k² log H/(Y log Y)=O(1), using k≤log H. The reciprocal sum over retained primes is at least loglog z−loglog Y−O(1) by the prime reciprocal sum estimate (the inequality also holds if z≤Y; then it is vacuous and the bound still follows). Thus Π≤[C_2 (loglog H)/log z]^k, which gives the estimate. Enlarging the constant absorbs the remainder under the growth condition, since k loglog H=o(log H) there. This proof prices bad offset coincidences jointly rather than taking a worst local denominator separately for every pair.

## Apply to a bounded-height run

Let H be its input prime span plus one, so H≤2G(R+d)+1 and H≤X+1. Since the gap block is contiguous and actual labels are >X−1, every prime tested is above the sieve cutoff. For r consecutive outputs at depth d, the k=d+r+1 input primes use d+r half-gaps. The trapezoid has at most dr+d(d−1)/2 signs; fix them, including arbitrary choices at ties. Each output equation has coefficient ±1 on its newest gap. Fix the first d half-gaps (≤G) and the r exact chosen heights in A. The remaining r half-gaps are then uniquely determined in order. Thus the number of offset patterns is at most 2^(dr+d(d−1)/2)·G^d·K^r. Ignore patterns with invalid or nonpositive gaps and those wider than H. Applying the explicit uniform tuple sieve to every remaining pattern gives
```
R−r+1 ≤ 2H · G^d · K^r ·
          [ C_d k (loglog(3H))^2 / log H ]^k .
```
The left side is exact whenever r≤R because every such start is contained in the same input interval. This counts overlapping cones without treating them as independent and therefore uses the pivot in precisely the regime where output marginals would not suffice.

Take r=ceil(loglog X). If log H exceeds B·loglog X·(logloglog X)^2 for a sufficiently large constant B depending on d,K,C_0, the growth condition holds and the bracket is at most exp(−(2d+5))/K. This uses monotonicity of log H/(loglog(3H))² for large H; at the threshold it is a sufficiently large multiple of (d+r+1)K. The hypothesized H also forces R≫r from H≤2G(R+d)+1. After using H/R≪G and G^(d+1)≪(log X)^(2d+2), the right side divided by R tends to zero, contradiction. Hence log H and also log R satisfy the claimed bound.

The same argument applies to any run with at most K distinct heights, even when the palette was not specified in advance: choose that run's own palette, and the constants do not depend on what its members are. The occurrence of long bounded high-depth runs is not addressed. The [actual paired positive-run obstruction](https://github.com/eliottcassidy2000/math/blob/e08b5cd4eba34d264361b9ef64f69e2e25685db9/research/hardy_gilbreath_period_two_quadratic_wheel_proper_positive_runs_20261214.md) remains compatible: Dickson places longer fixed templates arbitrarily far out, while this inequality is a maximum in terms of the prime-label scale and a gap cap. A fixed parity or mod-p color can retain O(G) heights; substituting that growing K does not give the desired bound for small fixed p.

## Sharper Selberg cutoff: only one factor of logloglog X

The Bonferroni proof above is optional. The [explicit optimal Selberg weights, Theorem 30](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) improve the bound to
```
R ≤ exp( O_(d,K,C_0)( loglog X · logloglog X ) ).
```
Use the same set of good primes but take Q=H^(1/8) as the cutoff on sieve divisors and take log z=(log Q)/(C_3 k). The Selberg denominator is the sum of g(e)=∏_(p|e)k/(p−k) over squarefree good-prime products e≤Q. Normalize the full Euler product `∏(1+g(p))` to a product probability measure; its random prime set includes p with probability k/p. Then its expected log product is k∑_(p≤z)(log p)/p≤C_4 k log z, by Chebyshev summation. For C_3≥2C_4, Markov puts at least half the total Euler-product mass at e≤Q. Hence the Selberg main term is at most 2HΠ for the same Π as above. The optimal coefficients have |λ_e|≤1: the denominator includes every product st with s|e and t≤Q/e coprime to e, whose total denominator weight contributes exactly the factor ∏_(p|e)(1+g(p)) times the truncated coprime sum in the explicit numerator. For e,f≤Q the root count ρ(lcm(e,f))=k^ω is at most lcm(e,f)≤Q² because only primes greater than 2k are used. Thus the remainder is O(Q⁴)=O(H^(1/2)). The earlier bad-prime estimate now yields the tuple upper bound H[C' k loglog(3H)/log H]^k (absolute constants). The proof is valid once log H exceeds a sufficiently large constant times k loglog(3H), which also guarantees z>2k. Taking r=ceil(loglog X) as before, that bracket beats exp(−(2d+5))/K as soon as log H exceeds B·loglog X·logloglog X. The same comparison with R yields the stated sharpening.

## Growing depth under the same gap cap

The scalar newest-gap inverse in [Littlewood's concurrent dimension-uniform sieve](https://github.com/eliottcassidy2000/math/blob/2ac63987009541eadd2978bb6f1dd7490bcddeeb/research/gilbreath_growing_depth_and_run_dimension_uniform_prime_sieve_20261214.md) strengthens the conditional **maximum** result. If the preceding d gaps are fixed, the output as a function of the newest gap is reflection of the shared-driver fold in space. Its inverse over one exact output has at most 2^d preimages (at most two branches at each backward step). There are therefore at most G^d(2^d K)^r possible offset patterns, with no enumeration of the whole sign trapezoid. In the sharp tuple bound choose r=ceil((d+1)loglog X) and k=d+r+1. To make the right side divided by R tend to zero it suffices to make the tuple factor at most exp(−5)/(2^d K), since G^(d+1)≤exp((2+o(1))(d+1)loglog X). This holds whenever log H exceeds a large constant times
```
K 2^d (d+1) loglog X · [1+d+log(2K)+logloglog X].
``
The inverse bound again works without knowing the permitted heights in advance. The inequality follows by applying monotonicity of s/log s at the displayed threshold. A packet whose length is less than 2r already respects the result. With fixed K and any fixed c<1/log 2, this gives uniformly at all d≤c loglog X a bound R≤exp((log X)^(c log 2+o(1))) under the stated gap cap. At fixed d it reproduces the sharper loglog X·logloglog X exponent. This treats low growing depths and genuine bounded-height strips; it does not treat arbitrary heights in a prescribed congruence class or arbitrary growing depths.
