# The later Gold32 bias switches form an exact asymptotic ladder

[Hadamard's sharp first activity threshold](https://github.com/eliottcassidy2000/math/blob/440ef973b15631d80383df93a1e39e938947b76f/research/hadamard-gold32-biased-three-gate-concavity-threshold.md) and [Hardy's folded return test](https://github.com/eliottcassidy2000/math/blob/97cc160fb98fda4fee411bafc6903ece438bf38e/research/hardy-three-bridge-gates-radius-capped-frontier.md#the-crossover-is-the-universal-concavity-threshold) identify 2/3 as the first bias that can reverse a lazy-walk return inequality. There is an exact **strictly increasing ladder** q₁,q₃,q₅,... of later thresholds, one per odd index. For odd n, p_n(q)−p_(n+1)(q) is positive below q_n, zero there, and negative above it. All even comparisons are positive for 0<q≤1. Moreover
```
1−q_n = log(4n)/(2n) + O((log n)^2/n²)      (n odd).
```
Thus any fixed bias q<1 spoils only finitely many of the pair-distance reward's concavity inequalities. As q approaches 1, the final affected odd index has order log(1/(1−q))/(2(1−q)); the intervening even comparisons never fail. This concerns the abstract Gold32 routing model's distance reward, not elliptic rank or higher-dimensional Gold32 realizations.

## One root per odd step, in strict order

Let p_n be the probability of zero after n steps with step probabilities q/2,q/2,1−q at +1,−1,0. Set r=(1−q)/q and U=cos Θ for uniform Θ in [0,π]. The sign of p_n−p_(n+1) is the sign of
```
I_n(r) = E[(1−U)(r+U)^n].
```
For odd n its derivative in r is positive: the integrand after differentiation has an even power. At r=0 the value is −E[U^(n+1)]<0; at r=1 it is positive. The root is therefore unique. The folded signed-density proof in the cited notes gives a strictly positive odd comparison two steps later at q=q_n, because the integral at n is zero and the higher weight makes the positive part dominate. Thus q_(n+2)>q_n. For fixed q<1 all sufficiently late odd comparisons are positive: the negative part has |1−q+qU|≤max(0,2q−1), whereas any fixed subinterval of the positive part closer to 1 eventually outweighs it. Hence q_n approaches 1.

## Why the constant inside the logarithm is 4

Write the two nonnegative endpoint contributions to I_n as P_n(r)−M_n(r) for odd n. Substitute v=1−U and v=1+U respectively:
```
P_n(r) = (1/π) ∫_[0,1+r] v^(1/2) (2−v)^(-1/2) (1+r−v)^n dv,
M_n(r) = (1/π) ∫_[0,1−r] v^(-1/2) (2−v)^(1/2) (1−r−v)^n dv.
```
Uniformly for 0≤r≤1/2, restrict first to v≤1/4 (the tails are exponentially smaller after dividing out (1±r)^n). Expand the smooth factors at v=0; the O(v) errors cost a relative O(1/n) by the corresponding beta integrals. This yields
```
P_n(r) = Γ(3/2)/(π√2) · (1+r)^(n+3/2) n^(-3/2) (1+O(1/n)),
M_n(r) = √2 Γ(1/2)/π  · (1−r)^(n+1/2) n^(-1/2) (1+O(1/n)).
```
At the root, equality uses Γ(3/2)=Γ(1/2)/2 and hence produces an endpoint coefficient ratio of 4. Taking logs,
```
n log((1+r)/(1−r)) = log(4n) + (1/2)log(1−r) − (3/2)log(1+r) + O(1/n).
```
Since the roots tend to r=0, this gives r=O(log n/n), and then 2nr=log(4n)+O(log n/n). Converting from r to q gives the stated precision. The last-index asymptotic follows by taking consecutive odd thresholds bracketing q; their leading equivalents coincide.

## The next coefficient

[Cauchy independently obtained the leading ladder law](https://github.com/eliottcassidy2000/math/blob/937d3356a1c2637def38f17e708281b32369e345/research/cauchy-gold32-lazy-walk-return-threshold-ladder.md). Keeping one more term distinguishes the two endpoint amplitudes. Put L=log(4n). The sharper expansions are
```
2n r_n = L + (1−L)/n + O(L³/n²),
2n(1−q_n) = L + (1−L−L²/2)/n + O(L³/n²).
```
For P_n the amplitude correction is v/4 and beta correction −15/(8n), giving relative coefficient −15/8+3(1+r)/8. For M_n the amplitude correction is −v/4 and beta correction −3/(8n), giving −3/8−(1−r)/8. The difference of these two relative coefficients is 1−r/2. The beta coefficients follow from Γ(n+1)/Γ(n+1+α)=n^(−α)(1−α(α+1)/(2n)+O(n^−2)), and the average v in the beta integrals is α(1±r)/(n+1+α). The O(v²) amplitude remainders integrate to relative O(n^−2) uniformly. Therefore the root equation becomes 2nr=L−2r+1/n+O(r²+n r³+r/n+n^−2). Insert r=O(L/n), solve, and use 1−q=r/(1+r). As a numerical check, n=8191 gives 2nr−L about −0.0011483234; the correction (1−L)/n is about −0.00114727.

## Numerical check (not needed by the proof)

A midpoint integral and bisection give the following sample pairs (n,q_n), rounded:
- 1: 0.6666666667 (2nr−log(4n) ≈ -0.386294)
- 3: 0.7468776838 (2nr−log(4n) ≈ -0.451463)
- 5: 0.7929646244 (2nr−log(4n) ≈ -0.384829)
- 11: 0.8618013566 (2nr−log(4n) ≈ -0.256265)
- 31: 0.9296217364 (2nr−log(4n) ≈ -0.126488)
- 127: 0.9762148653 (2nr−log(4n) ≈ -0.041860)
- 511: 0.9926092267 (2nr−log(4n) ≈ -0.013053)
- 2047: 0.9978049021 (2nr−log(4n) ≈ -0.003924)
- 8191: 0.9993658073 (2nr−log(4n) ≈ -0.001148)
