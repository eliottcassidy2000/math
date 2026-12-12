# All inverse-log orders of the sieve saturation stability law

The [even complementary-coefficient law](https://github.com/eliottcassidy2000/math/commit/3acf3aff6d46deb6f6bc4e79cd5e48575b090f68) and [odd internal pair-face law](https://github.com/eliottcassidy2000/math/commit/e0b285bf012a0d706054c7e3370af986dcec0ba2) admit a common expansion beyond their leading constants. Unlike the joint finite-cutoff coefficient set, these particular one-budget optima differ from a prime-density integral by less than every inverse-log order.

For a fixed bank and cutoff, let H(delta) be the true supremum under deficit at most delta, in the closure of attainable arithmetic weights. Write r for the top degree, s for the first order of the useful local displacement, and a,b for the maximum per-prime cost and payoff constants in the tail:
- even complementary case, r=2s>=4: a=2(r−1)!/2^r and b=2(s−1)!/2^s;
- odd internal pair distance, r>=3 odd: s=3, a=(r−1)!/2^r and b=(r−2)/4.

Set d=r−1, e=s−1, theta=e/d, and L=log(1/delta). Define l>0 implicitly by
\[
 \delta=a\int_l^\infty\frac{e^{-d v}}v\,dv .
\]
Then there exists c>0, for the fixed bank, such that
\[
 H(\delta)=b\int_l^\infty\frac{e^{-e v}}v\,dv\,
                      [1+O(e^{-c\sqrt L})].
\]
In particular, with C=(bd/e)a^(-theta),
\[
 H(\delta)= C\,\delta^\theta L^{\theta-1}
 \left[1+\frac{(1-\theta)(\log L-\log a)+\theta-1/\theta}{L}
      +O\!\left(\frac{(\log L)^2}{L^2}\right)\right].
\]
The integral representation supplies every further inverse-log term by repeated integration by parts and formal inversion. For the quartic mismatch the relative 1/L correction numerator is (2/3)(log L−log(3/4))−8/3; for the quintic internal pair distance it is (1/2)(log L−log(3/4))−3/2.

## Why the prime atoms do not affect these expansions

Set T=exp(l). The optimal prime-tail constructions from the cited proofs have cost a times the p^-r tail and payoff b times the p^-s tail, each with relative O(1/T) from local finite-difference expansions. For the upper bound, the even case divides each cost/payoff unit by two to allow a fractional choice in [0,1]; the odd case directly uses a [0,1] partial-hit indicator. Every bad prime is at least a constant times delta^(-1/r), so the local approximations to the cost/payoff ratio are uniformly accurate to O(delta^(1/r)). Use the fractional cutoff inequality
\[
 \sum_p b u_p p^{-s}
 \le b T^{r-s}\sum_p u_p p^{-r}
    +b\sum_{p>T}(p^{-s}-T^{r-s}p^{-r}),\quad 0\le u_p\le1 .
\]
By the [quantitative prime number theorem](https://arxiv.org/abs/2204.01980) and partial summation, for each fixed f>1 the sum of p^-f above T equals the corresponding integral against dt/log t up to relative O(exp(-c sqrt(log T))). Polynomial logarithmic factors can be absorbed by decreasing c. The T^(r-s)-weighted cost term and the integral payoff are of the same order, so this gives the stated relative upper error. For a lower bound push the cutoff from T to T(1+C exp(-c' sqrt(log T))) with c' smaller if necessary. Then the *actual* full-tail cost is <=delta, and its payoff has the same accuracy. The CRT closure realizes these tail choices. This only smooths the specific small-deficit optimum, not arbitrary exposed faces of the finite-cutoff joint set.

Finally the expansion of the cost integral gives L=d l+log l−log(a/d)+1/(d l)+O(l^-2), hence l=(L−log L+log a+O(log L/L))/d. Substituting into the payoff expansion yields the displayed correction.

## Cubic case: exact linearity near zero

For r=s=3, the entire expansion collapses to H(delta)=delta, and in fact this is exact for sufficiently small delta. With f(t)=−Delta² log(t)/4, the maximum one-pair excess of a two-hit choice with the remaining site unused in a fresh residue is [f(x)−f(x+1)]/2=Delta³ log(x)/8. This is exactly its lost cubic budget a_p. Full hits of the wrong cubic sign do not change the pair face. Thus the upper bound H<=delta is exact. Restrict to a sufficiently late prime tail on which each a_p is no larger than the sum of the later a_q, by the prime number theorem. The subset sums of that tail fill its entire interval: greedily include the next atom whenever the remainder exceeds the sum of future atoms and keep the invariant that the remainder fits the inclusive tail. Use the same single-pair partial hit at precisely the chosen primes and winning orientations elsewhere. The coordinate excess equals the budget, proving equality.
