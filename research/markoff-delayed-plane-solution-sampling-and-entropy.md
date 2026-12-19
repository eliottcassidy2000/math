# Sampling a solution changes the dyadic density ladder and bounds its information cost

Combine the [dyadic uniform-target law](https://github.com/eliottcassidy2000/math/blob/7c6cc34a8de8dde291e260d0450f10659f11f1b0/research/markoff-dyadic-uniform-target-full-distribution-and-moments.md) with [Euler's odd-prime extension](https://github.com/eliottcassidy2000/math/blob/6a0b9cbfa0f7e0e4f128a3c18902face6f402b58/research/markoff-delayed-plane-uniform-target-all-odd-primes.md). At modulus p^n let μ be the output law of W²−p^s UV for three independent uniform inputs, and let π be uniform on targets. Its density C=dμ/dπ is the normalized point count. Put c=4 for p=2 and c=2 for p odd.

A uniform target gives the known inverse-square ladder. **Sampling a solution instead gives the inverse-first-power ladder:** if Y_(s,n) is C measured at an output drawn from μ, then for n≥s and s≥3 at 2 or s≥2 at an odd prime,
```
law(Y_(s,n))=(1−1/p)δ_c+(1/p)law(pY_(s−2,n−2)).
```
At large s its limit is Pr(Y=c p^j)=(1−1/p)p^(−j). In particular the tail above c p^j is p^(−j), not p^(−2j). Total variation convergence is at rate at most p^(−J), with J eligible two-digit restarts.

## Which weighting applies

For any function f of the density, sampling a uniform triple and computing its target gives E_μ f(C)=E_π[C f(C)]. In the uniform-target recurrence the zero atom disappears, the successful unit mass gets multiplied by c, and the recursive weight changes from p^(−2) to p^(−1) because density increases by p. This proves the formula including finite moduli. It is not an assumption that one samples equally among the attainable targets: each congruence solution gives a vote. The remaining depth after J restarts has probability p^(−J), which gives the total variation claim.

## Exact information divergence

The entropy loss of the output relative to uniform targets is the Kullback–Leibler divergence K_(s,n)=E_μ log C. The same recurrence, now applied to the logarithm, gives
```
K_(s,n) − K_* = p^(−J) (K_(s−2J,n−2J) − K_*),
K_* = log c + (log p)/(p−1).
```
The base divergences are bounded uniformly in precision by the corresponding bounded density tables. So the output's information cost tends to a constant, although the uniform-target second moment diverges and the worst-case density grows exponentially. At 2 the constant is 3 log 2, or three bits; at 3 it is log 2+(log 3)/2. The mean of Y, unlike its mean logarithm, grows linearly in the delay because the size bias makes its first moment the uniform-target second moment. More generally the solution-weighted moment order 1 is the dividing line, corresponding exactly to moment order 2 under uniform targets.

For a direct coupling, fix the same Haar W,U,V for increasing s. Almost surely v_p(W)=j is finite. The output D_s=W²−p^sUV has valuation 2j and square unit part once s≥2j+3 at 2 or s≥2j+1 at an odd prime. For any n≥s the finite-depth density at that target is then exactly c·p^j: all square tests at and past activation are in their regular unit class. The law of j is geometric with Pr(j≥r)=p^(−r). This gives a branchwise reason for the size-biased ladder in addition to the exact distributional proof.

The [Golay centroid quotient](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) motivates distinguishing uniform classes from uniform lifts; the [marked lattice height](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) distinguishes logarithmic cost from the largest index; the [first-hit carry chart](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests retaining the same coordinate across depth rather than redrawing the target. Here the reference law is finite uniform measure, and the result does not describe the distribution of global integral solutions.
