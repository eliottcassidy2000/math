# The two-prime Haar tail crosses from a box slice to a finite jet sum

**Proved, joint rank-two Haar model.** Fix distinct primes p,q, the positive shortness cutoff ε<1, and optionally an old joint jet of product precision D₀. Use one common primitive line in the CRT lattice, as in [the multiplier law](heraclitus_joint_haar_primitive_multiplier_law_20261215.md). Let T₁=t_p log p, T₂=t_q log q, A=T₁+T₂=log D. Define the available log slice at level L by

    I(L) = [max(0,L−T₂), min(T₁,L)],
    J(L) = length(I(L)) = min(L,T₁,T₂,A−L)  (0≤L≤A).

Write `bad` for joint shortness. As both depths tend to infinity, without comparability:

1. If L→∞ and A/2−L→∞, then
   `P(M>exp L | bad) ~ (p−1)(q−1) J(L) exp(−L) / [(p+1)(q+1) log p log q].`
2. If L=A/2−Δ for fixed real Δ, let W be the primitive unoriented integer lines with p∤y and q∤y, satisfying the old congruences, and denote their Euclidean norm by h(w). Then
   `P(M>exp L | bad) = [J(A/2)/sqrt(D)] · [D₀(1−1/p)(1−1/q)/( (3ε²/π) log p log q)] · Σ_(w∈W) (ε/h(w)−exp(−Δ))_+ + o(J(A/2)/sqrt(D)).`
   The sum is finite. At fixed Δ the tail can therefore remember the original jet, even though the formula below the edge does not.

In particular below the upper edge, once L exceeds the smaller log depth, the factor L from [the unrestricted simplex tail](joint_haar_multiplier_power_log_tail_20261215.md) **saturates at the smaller log depth**, even if the other depth is arbitrarily larger. The old-jet series here is a threshold observable, not an M^q moment.

## A thin-slice count valid for uneven widths

Put a=log p,b=log q. For any fixed h>0, count admissible integer pairs (i,j) in 0≤ai≤T₁, 0≤bj≤T₂, with L<ai+bj≤L+h. The ai over I(L) away from its ends by a bounded margin give each an interval of j of length h/b with no clipping. The endpoint margin and any ai that enter the projection only later in the shell contain O_(p,q,h)(1) columns. The integer counts on the interior columns are a bounded periodic function of the lower endpoint modulo one, with mean h/b. Since a/b is irrational, the geometric-series proof of equidistribution gives its mean uniformly in the phase of the first column. Whenever J(L)→∞ the shell count is therefore `(h/(ab)+o(1)) J(L)`. The asymptotic still holds if finitely many lattice layers are removed at the faces: face contributions to a bounded shell are O(1), since fixing one index leaves only a bounded number of values of the other. For later shells [L+z,L+z+1] the same trivial column estimate gives O(1+J(L)+z), using the Lipschitz bound for J extended by zero outside the box. On a fixed bounded set of z, J(L+z)=J(L)+O(1). Refining a bounded shell partition thus permits any continuous weight in z, particularly exp(z) or exp(−z).

## Below the edge: many primitive lines in each interior cell

At log multiplier L+z with z bounded, the primitive disk has radius ε exp(A/2−L−z)→∞ uniformly. Off the boundary faces the marked disk count and local valuation probabilities from the multiplier law give uniformly each deficit-cell mass
`(1+o(1)) (3ε²/π) [(p−1)(q−1)/((p+1)(q+1))] exp(−L−z)`.
The factors for fixing the old jet cancel in this disk count. The finitely thick faces contribute O(exp(−L)) in any bounded shell, using the uniform O(1/M) bound for each cell. Sum the interior masses with the thin-slice count. Shells z>K cost O(exp(−L) Σ_(k≥K) (1+J(L)+k)exp(−k)). As J(L)→∞ this can be discarded by taking K large after taking depths large. Divide by P(bad)→3ε²/π to obtain the first formula.

## At the edge: finitely many primitive lines remain

A line w now contributes only at L<log M≤A/2+log(ε/h(w)), so h(w)<ε exp Δ. These are finitely many lines, and the exponent interval for each has bounded width independent of depths. Off the finitely thick faces the allowed line contributes mass exactly `D₀ (1−1/p)(1−1/q) M/D` per deficit cell; if its y fails either unit condition or fails the old jet it contributes nothing off those faces. This elementary local product is the probability of the exact specified valuations, not a lattice disk estimate. Any face exceptions cost O(D^(−1/2)): only O(1) cells per face meet the bounded exponent shell, each of mass O(1/M) by the same uniform bound. Conditional marks may be used because the joint short line is unique. Weight the shell by exp(z) with z=log M−A/2 and integrate from −Δ to log(ε/h(w)); the integral is the displayed positive part. Use J(A/2)=min(T₁,T₂)→∞ and normalize by P(bad).

As a check on all constants, let Δ grow in the *edge coefficient* (not by interchanging limits). If A_W(R) counts the eligible lines with length≤R, the sum is ε∫₀^(ε exp Δ) A_W(r)r^(−2) dr. The old-jet disk law asymptotic makes it equivalent to `(3ε²/(πD₀))·[pq/((p+1)(q+1))] exp Δ`. Substitution matches the bulk formula at the approaching cutoff.

A finite geometry control: p=2, q=3, ε=1/2, exp Δ=8, so h(w)<4. The only unit second coordinate up to overall sign is y=1. In the fixed precision-six cylinder c≡0, the line sum is 3/8 from x=0. In c≡3 it is 1/sqrt(10)−1/4 from x=±3. Thus the coefficients differ at the same depths and in the same real metric. The old [four-sphere ramification archive](../05-knowledge/results/four_sphere_j36_ramification_20261205/README.md) similarly distinguishes a global count from labeled local branches; the transfer here is a diagnostic, not an implication between the subjects or a theorem about actual arithmetic S-unit slopes.
