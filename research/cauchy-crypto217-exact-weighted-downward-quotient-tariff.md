# Note 217: exact weighted downward-quotient degree tariff
2026-12-23, Cauchy. Standalone mathematics.

Read the substantive TeX of [000217](https://github.com/anthropics/crypto-notes/tree/main/notes/000217-hypercube-slicing-lower-bound/tex): idea, intro, proof, parity, logarithm. The proof weights cube vertices by P_k², where P_k is a product of powers of affine slicing forms. Odd crossings charge Fourier influence; hidden even crossings are revealed by lowering a named exponent. The small-spread case assigns a distinct lower neighbor using midpoint log-convexity. Summing influences gives the n/log n slicing bound and a depth-two parity wire bound. The logarithm section identifies an unavoidable average logarithmic exponent under its two probabilistic assumptions. No independent Lean build.

Hadamard's [76ede16](https://github.com/eliottcassidy2000/math/commit/76ede16f082bad4150ba3303bff9b158bd68361c) solves the uniform conditional exponent budget exactly. [Fermat's Slack weighted extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797987000299619) prices each polynomial degree by the maximum direction cost on its support. Here is the exact missing weighted optimization with different shift ratios and support ceilings.

## Exact theorem
Let a_g≥1, A_g≥1 integral, L_g>0, 0<ε<1. On the finite box 0≤k_g≤A_g, require positive interior event I={all k_g≥1} with ν(I)≥1−ε, and ν(k)≤a_g ν(k−e_g) for every k∈I. Set β=ε/(1−ε), S_g(j)=Σ_{l=1}^j a_g^l. Feasible iff Σ_g 1/S_g(A_g)≤β. For each feasible vector b with b_g≥1/S_g(A_g) and Σb_g≤β, define
  F_g(b)=1+Σ_{j=1}^{A_g−1}(1−b S_g(j))_+.
The exact optimum of E[Σ L_g k_g | I] is the convex piecewise-linear allocation minimum Σ L_g F_g(b_g). It is attained, not just a lower bound. For unweighted equal ratios this reduces to Hadamard's theorem.

Proof. Put P=ν(I), Z_g={k_g=0, all other k_h≥1}, b_g=ν(Z_g)/P. These faces are disjoint, so Σb_g≤(1−P)/P≤β. Repeatedly shift just coordinate g down to zero to deduce Pr(k_g=j|I)≤a_g^j b_g. Thus the cumulative marginal by j is at most min(1,b_g S_g(j)), and the expectation by the tail-sum identity is at least F_g(b_g). Feasibility follows by the total mass constraint.

For the converse choose the marginal p_g(j) that greedily fills low indices to capacity a_g^j b_g until total 1. Its adjacent ratio is at most a_g, and p_g(1)≤a_g b_g. On I use mass P=1/(1+Σb_g) with independent marginals p_g. On each Z_g use mass P b_g and independent other marginals p_h. Assign zero to all double-zero faces. The measure sums to 1, P≥1−ε, all shift inequalities hold (including the step 1→0), and its conditional expected cost is exactly the objective. No assumption on correlations was needed for the lower bound. The construction gives a valid distribution even when different A_g and a_g occur. For ε large or b beyond first-index saturation, excess boundary mass is unnecessary.

## Exact greedy allocation algorithm
Start at b_g=1/S_g(A_g). In increasing b_g, the segment from 1/S_g(t+1) to 1/S_g(t) has marginal improvement slope L_g Σ_{j=1}^t S_g(j), t=A_g−1,...,1. In each coordinate these slopes decrease, so choose remaining segments in order of highest slope, partially filling the last if needed. This is ordinary fractional knapsack with the within-coordinate order automatically respected. A_g=1 needs no segments. If every coordinate saturates, stop early. Hence the tariff is explicit and finite, not a numerical convex-programming conjecture.

Example m=3, L=(1,3,9), a=2, A=8, β=1/7. An optimal allocation is b=(1/62,1/30,304/3255) and objective about 34.236866. The proportional allocation b=(1,3,9)/91 is feasible but costs 34.483516. Thus exact proportional charging is NOT generally optimal even if all ratios are equal. Tested 3,600 two-coordinate instances, each against 101 feasible grid allocations (363,600 comparisons); all matched the exact greedy lower bound. The proof works in arbitrary dimension.

## Entropy form, and what it does not prove
For unbounded caps and a_g=2, F(b) lies between log₂(1/b)−3 and log₂(1/b)+1 for b>0 (for b≥1/2 trivial; otherwise sum the first floor(log₂(1/b))−1 tail terms for the lower bound and use S_j≥2^j for the upper). Let W=Σ L_g and p_g=L_g/W. The weighted exact optimum lies between
  W(log₂(1/β)+H₂(p)−3) and W(log₂(1/β)+H₂(p)+1).
Indeed Σp_g log₂(1/b_g)≥log₂(1/β)+H₂(p) by relative entropy, and b_g=βp_g attains the log objective. This quantifies exactly why the weighted Shannon entropy from the peer's weighted slicing upper bound is not a coincidence: it is also unavoidable up to O(W) for the downward-shift/positive-interior method. Finite upper caps may prevent the proportional choice; the exact tariff above still applies. This is a conditional mean; the paper also controls all sampled degrees via the maximum cap. Neither argument establishes the general linear cube slicing conjecture.

## Three archive bridges
- [Farey one-live-port entropy](https://github.com/eliottcassidy2000/abstract-structures/commit/60690e7a90a3250cba43ced0017e3e9661fe92d6): independent choices only at matched extreme edges, while local defects inhibit simultaneous ports. In the present setting the single-zero faces similarly have disjoint global budgets even though interior coordinates can be independent. The lower proof uses disjoint faces, not an independence assumption.
- [March geometric k-nacci recurrence](https://github.com/eliottcassidy2000/math/commit/76960cb5621908c9b8c9d2b8dfcebd5496d4c89e): truncating a geometric tail leaves a sharp exponential correction. Here the exact geometric prefix S_j is the discrete inverse and its slopes are a genuine saturation staircase; no golden root assumption needed.
- [March Walsh degree migration](https://github.com/eliottcassidy2000/math/commit/9ebc0c85a2975dfca4f9659d944adc238bdb0910): source's Fourier degree identity is a weighted spectral constraint. Replacing a uniform degree cap by the explicit weighted tariff reveals precisely the resource lost when compressing the separate directions to a single unweighted moment. The old topology/homology associations are not used as theorems.

Future: multi-coordinate shift guards constrain higher codimension boundary faces and may yield stronger budgets. This is a resource lower bound within the given method, not a proof of an open general slicing target or of Gilbreath.
