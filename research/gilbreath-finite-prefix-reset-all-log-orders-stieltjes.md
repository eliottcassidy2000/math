# The finite-prefix reset count has an all-orders logarithmic expansion

Keep the periodic tape and the selected-window schedule fixed, with no holes between consecutive selected windows. Use the [linear second-term theorem](https://github.com/eliottcassidy2000/math/blob/3c27575468210a65204900ef872cbae1cb1f4fbb/research/weil-gilbreath-finite-prefix-reset-second-term.md), including its rate ρ_p, coefficient H, and uniform estimates. Let A be the divided physical period, k the number of selected windows per period, d(a) the largest projected gap in unit class a mod A, and t_a=A/(k d(a)). Resets are counted separately for each eligible prime, as in that theorem.

For every fixed integer K≥1 the exact optimum on N selected windows satisfies
```
R(N) = H N + (N/φ(A)) Σ_{a unit} t_a
                [log log(t_a N) + Σ_{j=1}^K c_j / log^j(t_a N)]
       + O_{tape,K}(N/log^{K+1} N),
c_j = ∫_0^1 (floor(1/x)−1/x) (−log x)^(j−1) dx.
```
In particular the next coefficient after the linear term is explicit:
```
R(N) = C N log log N + H N + J N/log N + O(N/log² N),
C = average(t_a),
J = average[t_a (log t_a + γ−1)].
```
The constants c_j are universal: c_j is (−1)^(j−1) times the (j−1)-st derivative at s=1 of ζ(s)/s−1/(s−1), with the pole canceled. Thus c_1=γ−1 and c_2=γ+γ_1−1 in the convention ζ(1+z)=1/z+γ−γ_1 z+⋯. The term J and all subsequent displayed coefficients are unchanged by adding or dropping finitely many eligible primes; only H changes.

## Proof

For sufficiently large p in class a inverse, the largest usable segment from any selected index is p/t_a+O(1), uniformly in the index. Greedy longest segments minimize the reset count; after m such segments the advance is m p/t_a+O(m), with a constant independent of p and m. Therefore the comparison of that advance with N can differ from the comparison of m p/t_a with N only when p is within O(1) of t_a N/m. A prime above t_a N+O(1) needs no reset, already from its first greedy segment.

Fix one unit class and put Y=t_a N, L=log Y, δ=L^(-K-3). On δY≤p≤Y there are only O(δ^(-1)) relevant integers m. Outside O(δ^(-1)) integers in the short exceptional bands just described, the exact reset count is floor(Y/p). This is because the number of needed segments is ceil(Y/p) off the boundary, and the number of resets is one less. The distinction at integral ratios is absorbed in the same bands. All errors there are bounded uniformly, by R_p(N)=Nρ_p+O(1) and ρ_p=t_a/p+O(p^(-2)). The sum of N(ρ_p−t_a/p) over this upper range is also at most polylogarithmic in N. On p<δY do not use the floor formula: R_p(N)−Nρ_p is bounded, so its contribution is O(π(δY))=O(N/log^{K+1} N). The O(1) primes in the endpoint band near Y are harmless.

The remaining upper-range correction involves f(x)=floor(1/x)−1/x at x=p/Y. On [δ,1] its total variation is O(δ^(-1)). The fixed-modulus prime number theorem with a log-power saving of arbitrarily high order, or its usual exponential error form, therefore permits partial summation against f at precision O(N/log^{K+1} N). (See the fixed-modulus case of [Siegel–Walfisz in Tao's notes](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/).) This replaces the prime sum by
```
(Y/φ(A)) ∫_δ^1 f(x) / (L+log x) dx.
```
Expand the denominator through L^(-K). The integral of |log x|^K on (0,1) is finite, and L+log δ is comparable to L, so the integrated remainder is O(L^(-K-1)). Extending every coefficient integral down to zero costs less than the same bound. This yields the c_j correction.

Finally sum Nρ_p up to the class-specific cutoff Y. The absolutely convergent correction series in H has tail O(1/Y) by the O(p^(-2)) bound, so truncating it changes the total by O(1). Partial summation of the same effective prime number theorem gives the reciprocal-prime sum up to Y as log log Y/φ(A) plus its class constant, with error O(L^(-K-1)). Primes dividing A and fixed eligibility exceptions contribute through H with O(1) finite-prefix error. Adding the finitely many classes gives the expansion. For the universal coefficient, substitute u=1/x and integrate by parts or sum the jumps; ∫_1^∞(floor u−u)u^(-s-1)du=ζ(s)/s−1/(s−1) for real s>1, and the bounded integrand extends that identity to a neighborhood of s=1.

## Numerical illustration

For the original period-six tape (17,3,15,102,40,72), J≈921.9741553 per selected window. For the improved local seam tape (29,39,17,31,77,75), J≈911.2625515. This comparison is independent of the small-prime part of H. Compute J by the same integer gap loop as in the second-term note, accumulating t(log t+γ−1) once per unit instead of just t. The result is modular phase accounting, not evidence of a run of consecutive primes.

## Inverse reading: the coefficients recover the entire slope histogram

All the inverse-log coefficients, together with C, determine the relative multiplicity of every slope t_a. They do not determine which residue class has which slope. To see this, set u_a=log t_a and give u_a weight t_a/φ(A). The coefficient of N/log^j N is the weighted average of a polynomial in u of degree j. The contribution from log log(t_a N) has leading term (−1)^(j+1)u^j/j, and each Stieltjes term has degree at most j−1 at that precision. The transformation is triangular with nonzero diagonal, so the coefficients recover all moments of the finite weighted distribution, with moment zero equal to C.

If there are at most s distinct slopes, the moments through order 2s−1 already determine the distribution among measures with at most s atoms. Indeed the difference of two candidates has at most 2s atoms, and its first 2s moments form a nonsingular Vandermonde system on their distinct positions. After recovering a weight at u, divide it by exp(u) to get the proportion of residue classes at that slope (multiply by φ(A) for counts when the period is known). Thus the asymptotic law forgets residue labels but does not forget their slope histogram. In particular the third coefficient obeys
```
J ≥ C (log C + γ−1),
```
with equality precisely when all slopes coincide, by strict convexity of t log t. This gives a simple consistency check before attempting the full inverse calculation.
