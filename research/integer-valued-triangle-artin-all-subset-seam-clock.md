# Sharp integrated budget on every subset seam of a positive clock

Extend the [two-port multiscale clock](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) to q input times X_i≥0 with sum≤N. The output uses the same addition grid. For each nonempty subset S of the inputs, its seam means that their common frequency is v and the remaining frequencies are zero. Let Z_S=sum_{i in S} X_i. Define the integrated seam budget
     
    J_S = (1/π) integral_R [−log |E exp(iv Z_S)|] dv/v².

**The greatest possible minimum J_S, over all nonempty subsets, is exactly N/(q+1).** The same design works simultaneously on all 2^q−1 seams. In the cubic q=2 case this is N/3, not the N/2 ceiling from considering only the two axes with no sum seam. Independent input times have optimum N/(2q), so correlation strictly helps for q≥2. These are integrated statements, not sharp pointwise constants on frequency bands.

## Upper bounds

The positive-clock Poisson budget from the linked note is J(Z)≤E Z. Apply it also to b−Z for any almost-sure upper bound b: reflection and translation do not change J. Thus if all seams have budget at least d, the q singleton seams force sum E X_i≥qd, and the full seam gives d≤N−sum E X_i. This proves (q+1)d≤N.

If the X_i are independent, let b_i be their essential suprema. Independence implies sum b_i≤N: each X_i simultaneously gets within any positive tolerance of b_i with positive probability. Each singleton has J≤min(E X_i,b_i−E X_i)≤b_i/2, proving the independent ceiling. Independent fair clocks on {0,N/q} attain it, because logarithms add for independent sums and the endpoint clock has J=N/(2q).

## A correlated construction that also reads every subset

Let c=N/(q+1), take independent U_0,...,U_q equally likely 0 or c, and put

    X_i = c + U_i − U_(i−1).

Every X_i≥0; the full sum is qc+U_q−U_0≤N. Write a subset S as k maximal consecutive runs. Each run telescopes to its length times c plus one difference of endpoint U's. Distinct runs have disjoint endpoint indices, so all 2k endpoint variables are independent. Its modulus is |cos(cv/2)|^(2k), hence J_S=kc. The minimum is attained precisely at single runs (including singletons and the full seam). When N/(q+1) is on the physical mesh the construction is exact there, with no extra physical port; otherwise one can round c down to the mesh.

For the constant: scaling reduces a fair endpoint clock to c=1. Periodize 1/v² using sum_{m in Z}(t+2πm)^−2=1/[2(1−cos t)]. On [−π,π], integration by parts of −log cos(t/2) against the derivative of −cot(t/2) gives π: the endpoint products vanish and the remaining integrand is 1/2. Thus J for that fair clock is 1/2, and doubling its log modulus gives 1.

## Band constraints and a shared multiscale grid

If each seam is required to have modulus at most exp(−b_j) on the positive dyadic band [δ_j,2δ_j] and its negative, the bands being disjoint up to endpoints, then

    sum_j b_j/δ_j ≤ πN/(q+1).

The factor 1/δ_j is the integral of 1/v² over both signs. This is necessary, not claimed sufficient with the same constant. For an order-sharp construction replace each U_i by an independent copy of the same one-dimensional multiscale uniform-step clock U with support in [0,c]. Each subset modulus becomes |φ_U(v)|^(2k). Allocate the ordinary single-port step budgets across bands inside c, and each subset gets twice that log suppression. For one dyadic band covering a variable gap δ, the ordinary uniform step on j/M, 0≤j<ceil(2πM/δ), gives modulus at most 1/2 for δ≤|v|≤M. Allocating w_j c of window to that band gives leakage ≤4 exp(−C w_j c δ_j) for an absolute C with the same rounding convention as the linked proof. This works entirely on the original time mesh.

For arbitrary angular frequencies λ_i, not just seams, the exact modulus is

    |φ_U(−λ_1) φ_U(λ_q) ∏_(i=1)^(q−1) φ_U(λ_i−λ_(i+1))|.

The two exterior frequencies are zero. A contiguous interval of equal frequencies corresponds to only two nonzero jumps. A disconnected subset produces extra endpoint pairs rather than spending more physical window. This is an exact telescoping connection to keeping the boundary of a union of marked intervals, not a claim that every frequency slice is a seam. For q=6 and c=1, exhaustive enumeration of the 128 endpoint words gives full time max 7. For all 63 nonempty subsets, the seam variable has law |S|−k+Binomial(2k,1/2), with budget k.

The argument concerns finite readout after frequencies have been located. It neither locates the Artin zeros nor proves their expected analytic properties.
