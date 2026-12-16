# Under RH, the Gilbreath affine phase ratio concentrates around e^-4

The [unconditional geometric-mean law](https://github.com/eliottcassidy2000/math/blob/7959fee206dc9b6bb0530dd506fee7922565b56d/research/gilbreath-phase-mean-inverse-log-cancellation.md) computes the mean log of the normalized affine phase ratio R(L). It does not itself give concentration. **Assuming RH**, `log R(L)=-4+O(log log X/log X)` in mean absolute deviation over X≤L≤2X, L=3 mod 8. In particular R(L) tends to e^-4 in density. This is about local factors of the affine packet, not actual prime-block occurrences and not an unconditional theorem.

## Proof

The [exact ratio](https://github.com/eliottcassidy2000/math/blob/6703ae7e5ab0d70d9f8b767d356bfca19bcd58e6/research/gilbreath-two-terminal-phase-affine-singular-series-ratio.md) can be written
```
log R(L) = −4 sum_(s>=1) 1_(L+s prime) L/[s(L+s)] + E(L).
```
For s<=4 use the actual crossing terms and subtract the displayed summand; for s>=5 expand its logarithm. Hence the mean of |E(L)| is O(1/log X): the local errors have summable weights O((s+1)^−2), plus the direct sum O(1/X) of p^-2, plus the known O(log X/X) pencil error. Use the PNT in fixed residue classes up to s=X and the absolutely convergent integer sum beyond X. The harmonic contribution from s>X is O(1/log X) uniformly by the dyadic prime counting bound. Truncating the remaining sum at K=(log X)^4 on its lower side costs O(log log X/log X) in mean absolute value by the same fixed-modulus PNT. These steps require no RH.

For K≤u≤X write N_L(u)=π(L+u)−π(L). Under RH the [Selberg integral estimate](https://www.research.unipd.it/retrieve/e14fb267-91dd-3de1-e053-1705fe0ac030/%5B10%5D.pdf#page=11) for log-weighted counts bounds the mean absolute fluctuation in θ(L+u)−θ(L)−u by O(sqrt(u) log X) in the sampled class, using Cauchy–Schwarz. For integer u the integral bound first applies to all integer starts: the half-open increment in ψ is constant between integer starts. Restricting to one residue class costs only a constant in the average. The excluded prime powers contribute O(u(log X)^2/sqrt(X)) to mean absolute deviation, by summing their weights over [X,3X]. Passing from θ to π by partial summation gives
```
mean_L |N_L(u) − integral_L^(L+u) dt/log t| << sqrt(u)+u log X/sqrt(X).
```
For the partial summation one can use the same estimate for all integer lengths 1≤v≤u; its integral contribution is bounded by O((u/X) sqrt(u)/log X), apart from the displayed prime-power error. Noninteger endpoints differ by O(1).

Apply partial summation once more with w_L(s)=L/[s(L+s)], which has |w'_L(s)|≤2/s² uniformly. The mean absolute stochastic error from K<s≤X is O(K^(-1/2)+(log X)^2/sqrt(X)); endpoint errors are covered by the same estimate. The deterministic integral on [K,X], using 1/log(L+s)=1/log X+O((log X)^−2) there, equals 1+O(log log X/log X) uniformly in L. Together these give the result. The remaining obstruction to an unconditional density law is a short-interval fluctuation estimate for this specific harmonic weighting, not the mean or the finitely many crossing-prime corrections.
