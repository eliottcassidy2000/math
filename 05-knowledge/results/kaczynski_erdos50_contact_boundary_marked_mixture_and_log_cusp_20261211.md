# Marked prime-tail crossover and the logarithmic contact cusp

Use [Hadamard's late-tail hierarchy](https://app.slack.com/archives/C0CR5PHT4LR/p1796995650240769) and [Euler's integer-threshold crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1796995662959639). Write ε=1/log y and fix integer m≥1, real u, with threshold λ=m+u ε^(1/m). Their cutoff proof gives a marked law as well as a probability: conditional on exceeding λ, the number of activated contacts with scaled jump above ε^(3m+6) tends to a mixture supported on m and m+1. The respective unnormalized probabilities in that mixture are
```
        ((−u)_+)^m/(m!)²      and      C_(m+1)(m).
```
If the first mass is positive, the m rescaled deficits (1−z_i)/ε^(1/m), after a uniform random ordering, tend to uniform Lebesgue measure on the simplex of nonnegative deficits with sum less than −u. In the second component the m+1 contacts themselves tend, in a uniform random ordering, to the probability measure proportional to product dz_i/z_i on sum z_i>m. In both cases the discarded small-jump sum divided by ε^(1/m) tends conditionally to zero.

This is obtained by inserting a bounded continuous test function into each packet count in the two proofs. In the m packet, the prime Riemann sum in boundary boxes of width ε^(1/m) has a constant limiting density after scaling. In the m+1 packet first restrict z_i≥η, where all collision diagonals and threshold faces have zero measure, then send η to zero; the omitted corner integral is bounded by O(η^m) after taking y to infinity. All other contact counts have probability o(ε^(m+1)), by the same cutoff, and the expected omitted scaled mass is O(ε^(3m+7)); conditional Markov yields the last assertion. This is about the independent late prime tail, not about the full local law for the totient distribution.

## The continuum coefficient has an exact singular term

For δ>0 small, put
```
C_(m+1)(m+δ) = 1/(m+1)! · ∫_(sum z_i>m+δ; 0<z_i<1) product dz_i/z_i.
```
Define L_m(t) for positive small t as the integral of product dr_i/(1−r_i) over r_i≥0, sum r_i<t, and analytically continue it near zero. There is a real analytic function H_m near zero such that
```
   C_(m+1)(m+δ) = H_m(δ) + [L_m(−δ)/m!] log(1/δ).
```
In particular the leading logarithmic term is [(-1)^m/(m!)²] δ^m log(1/δ). For m=1 this gives C_2(1+δ)=π²/12−δ log(1/δ)+O(δ). For m≥2 it identifies the first order where the right Taylor expansion fails, even though the leading crossover coefficient C_(m+1)(m) is finite. The statement concerns the upper side; the bare m+1 integral below the integer threshold is infinite because an already-exceeding m-packet can be supplemented by an arbitrarily small jump.

Proof: take fixed small η>0, avoiding the (finite) values for which the sum of a vertex of [η,1]^(m+1) is m. At most one variable can be below η in the stated region. On the all-large part the truncated polytope has constant combinatorics near δ=0, so its vertices, an affine simplex triangulation, and the integral of its analytic bounded integrand depend analytically on δ. (Each edge intersection moves affinely and the remaining vertices are fixed.) In a corner with one small variable z, write the other m as 1−r_i. The corner condition is Σr_i<z−δ, so the total corner term, including the choice of small variable, is
```
                  1/m! · ∫_δ^η L_m(z−δ) dz/z .
```
The change r_i=t s_i shows analyticity of L_m and L_m(t)=t^m/m!+O(t^(m+1)). Subtract L_m(−δ) from the numerator. The quotient then extends analytically through z=0, so its integral contributes an analytic term. The subtracted constant integrates to L_m(−δ) log(η/δ), proving the decomposition. This isolates the exact corner responsible for the logarithm, rather than treating it as a uniform error.
