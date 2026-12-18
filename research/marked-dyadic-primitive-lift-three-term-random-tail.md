# Three-term tail for random marked primitive-lift heights

Sharpening [Shannon's leading tail](https://github.com/eliottcassidy2000/abstract-structures/blob/d687c540c32686d0b497d9eeebaf51da15edf271/abstract-concepts/marked-dyadic-primitive-lift-height-exact-tail.md). Fix dimension m≥2 and let P_R denote the limiting probability of no primitive lift of infinity height ≤RM in a uniformly random nonzero-parity dyadic chart, taking M→∞ first. Set L=2R, K=L^m, δ=1/[ζ(m)(1−2^(−m))], and c_m=π/[m sin(π/m)]. Then
```
−log P_R =
 δK [(m−1)log K + m log log K
     +(m−1)log δ − (m−1) − m log c_m] + o(K).
```
The m log log K term is the cost of using actual *primes* as injective witnesses. Replacing them with all integers erases this term.

**Uniform number of survivors.** Inherit the independent-residue model on the offset cube of side L. After revealing odd primes ≤L, let N be the count of survivors. Put z=c log L for small fixed c. The product Q of primes up to z is ≤L^(1/4) by Chebyshev with c small. Full Q-cubes count the surviving density exactly by CRT, with error O_m(Q L^(m−1)) from the boundary. The remaining small primes z<p≤L can each remove at most (2L/p)^m sites, and Σ_(p>z) p^(-m)≪_m z^(1−m)/log z by the prime-number upper bound and summation by parts. The same estimate controls the local density product remainder. Hence N=δK+o(K/log K), uniformly in the small-prime marks.

**The elementary-symmetric coefficient is exponentially exact.** Put w_p=p^(-m) for p>L and A=N!e_N((w_p)). Given the survivors, an injection of distinct primes into their named cells gives the union bound A. For a lower bound force all unused primes to miss the survivor set. Now different assignments are disjoint and each receives the extra factor at least ∏_(p>L)(1−Nw_p). Since N≤(δ+o(1))K with δ<1, its negative log is O_m(N Σ_(p>L)w_p)=O_m(L/log L)=o(K). Thus log P(cover|marks)=log A+o(K), uniformly. This controls assignment multiplicity rather than just counting assignments.

**Saddlepoint retaining the prime density.** Write G(x)=∏_(p>L)(1+xw_p). Let x=W^m be the unique positive saddle with Σ_(p>L) xw_p/(1+xw_p)=N. The mean is continuous and strictly increasing from zero to infinity. By the prime number theorem and summation by parts,
```
Σ_(p>L) [1+(p/W)^m]^(-1) ∼ c_m W/log W,
log G(W^m) ∼ m c_m W/log W
```
at this saddle. For detail: L=o(W), since at W=L the mean is O(L) whereas N∼δL^m, and W≥const·N by comparison with all integer sites. The deleted p≤L have negligible contribution (even the logarithmic sum is O(L log W), versus W/log W). On any compact interval in p/W away from zero the prime number theorem gives the corresponding integrals. The tails can then be bounded using π(t)≪t/log t: at large p/W both kernels are O((W/p)^m); near zero the mean kernel is bounded, while the logarithmic kernel is O(1+log(W/p)). The part p≤√W costs O(√W log W); summation by parts controls the rest near zero. The two integrals are c_m and m c_m, respectively, the latter by integration by parts. Therefore W∼N log N/c_m and log G(x)=mN+o(N).

For completeness the saddle coefficient has only logarithmic additional cost. Tilt to independent Bernoulli variables indexed by p>L with success probabilities xw_p/(1+xw_p); their sum S has mean exactly N and variance V comparable to N (use primes in [W,2W] for the lower bound). Then
`e_N=G(x)x^(−N) Pr(S=N)`.
Fourier inversion at integer N gives Pr(S=N)∼1/√(2πV): each centered Bernoulli contributes −v_p θ²/2+O(v_p |θ|³) to the log characteristic function near zero; on |θ|≤N^(−2/5) the summed cubic error is o(1). Outside this range, the full characteristic function has absolute value at most exp(−2V sin²(θ/2)), negligible on [−π,π]. This argument is valid for the countable product since the Bernoulli means sum to N.

Finally use Stirling and the saddle formulas:
```
−log A=(m−1)N log N + mN log log N − [m−1 + m log c_m]N + o(N).
```
Substitute the uniform survivor estimate and average over small-prime marks. The o(K) term is uniform because N/K is uniformly within o(1/log K) of δ, so the unconditioned probability has the same three-term logarithmic expansion. A random-chart asymptotic with this order of limits is not a worst-chart bound or a claim about genuine arithmetic auxiliary sections.
