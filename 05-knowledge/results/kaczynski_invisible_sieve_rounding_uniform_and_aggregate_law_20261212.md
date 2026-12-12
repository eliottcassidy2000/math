# Uniform one-atom rounding profile and the integrated cost of sieve holes

2026-12-12. Refines [Euler's fixed-fraction rounding limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797063639657999) on the [exact signed atomic face](kaczynski_invisible_sieve_face_logarithmic_quadratic_law_20261212.md). Here the cutoff is fixed and q tends to infinity along its tail primes.

Let b_p,c_p>0 be the pair and cubic atom weights, B_q=sum_(p>q)b_p, C_q=sum_(p>q)c_p, and F the least cubic cost for a given transverse pair coordinate on that face. Let g(u)=u(1−sqrt(u)) on [0,1], extended periodically (the endpoint values agree). For x=B_q+θ b_q, uniformly over 0<=θ<=1,

    F(x) − [C_q+θ c_q] = c_q [ g(1−θ) + O(q^(−0.475)) ].

The term in brackets is the actual difference above the fractional optimum. In particular the largest normalized rounding tends to 4/27, at cell fraction tending to 5/9, and its mean over a cell is 1/10. Summing all cells accumulating at x=0 gives the aggregate cost

    integral_0^x0 (F−F_conv)(x) dx
         ~ (2/5) x0^4 (log(1/x0))^3

at x0=B_q as q→infty. These are weight laws of a prime-indexed atom model, not primality statements.

## Correctly center the two atomic weights

Put v_p=p−m−3/2, where m is the original branch size. Write d(v)=−(1/4)log(1−v^(−2)). The weights are the mean and half-difference of d(v_p−1/2), d(v_p+1/2), respectively. Therefore

    b_p=(4v_p²)^(-1)(1+O(v_p^(-2))),
    c_p=(4v_p³)^(-1)(1+O(v_p^(-2))).

The symmetry kills the first relative correction when one expresses the cubic weight in terms of the pair weight. If β=b_p/b_q and γ=c_p/c_q, then uniformly p>=q/2,

    γ=β^(3/2)(1+O(q^(-2))).

Use reduced cost with slope c_q/b_q, starting from the all-plus p>q tail. A change at p>q from plus to zero removes β units of pair coordinate and costs β−γ in normalized reduced cost; from plus to minus removes 2β and costs 2β. At p<q, adding plus removes −β and costs γ−β; adding minus removes β and costs γ+β. The q-atom itself changes the mass by an integer and has nonnegative reduced cost.

For β∈[0,1], β−β^(3/2)=g(β); the 2β move has cost at least g({2β}). For β>=1, β^(3/2)−β>=g({−β}): when β=1+s with 0<=s<=1 the cost is at least s/2 by convexity, and g(1−s)=s(1−s)/(1+sqrt(1−s))<=s/2. For β>=2 the left side exceeds the global maximum 4/27. The negative below-q move also dominates its g charge. For large q, no competitive assignment uses p<q/2, since its reduced cost exceeds 1 by monotonicity and asymptotics of c_p/b_p. The upper construction below has cost <1. For all remaining atoms the sum of normalized approximation errors is O(q^(-2) sum_(p>=q/2) b_p/b_q)=O(1/(q log q)), by partial summation.

The function g is subadditive modulo one: for a sum <=1 use concavity and g(0)=0; for a sum >=1 use the same argument with g(1−u). The total signed removal has fractional part 1−θ, with endpoint convention harmless. Summing the charges therefore gives the lower bound c_q[g(1−θ)−O(1/(q log q))]. Infinite sums cause no issue because the prime weights are summable and the periodic g is continuous.

## Matching upper bound uniformly, including fractional endpoints

Take q and drop from the old tail a prime p>q with b_p<=η b_q, where η=1−θ, and as close to this threshold as possible on that side. Endpoints θ=0,1 have exact zero rounding cost by the all-plus tails. Otherwise extend b continuously for large real inputs and let p0>=q be the real threshold. By the [Baker–Harman–Pintz prime-gap bound](https://doi.org/10.1112/plms/83.3.532), the selected p differs from p0 by O(p0^0.525), so 0<=η−β=O(η p0^(-0.475))=O(q^(-0.475)). Use the summable but complete subset-sum tail of b_p beyond p to drop further atoms for precisely the remaining pair mass; its total available mass is much larger than this remainder, and the reduced cost of those further drops is at most η−β in normalized units. Since g is Lipschitz and the centered approximation is uniform, the upper bound matches the claim.

Finally integrate a cell of width b_q: since integral_0^1 g(u)du=1/10, its excess is (1/10+o(1)) b_q c_q uniformly in the tail. The summed tail over p>q is asymptotic to 1/(640q^4 log q) by the prime number theorem. Substituting B_q~1/(4q log q) gives the displayed aggregate coefficient 2/5.
