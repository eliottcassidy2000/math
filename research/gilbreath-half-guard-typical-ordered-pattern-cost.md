# Typical ordering cost of the optimal half-guard

Gauss's [sharp count envelope](https://github.com/eliottcassidy2000/math/blob/dcf205b741623e4522b7c52196efda53bcca162b/research/gauss-gilbreath-half-guard-sharp-pattern-count-envelope.md) concerns the cheapest guard over walls realizing a given pass/failure word, then the extremes over all words with fixed counts. Here is the typical order in two explicit synthetic models. It is not a probability model for consecutive primes and does not estimate the guard of the actual prime wall.

## Independent words and uniformly shuffled words

Let x in (0,1) be the failure probability and p=1−x. Read the word backward. Use Gauss's five states a,b,c,d,e with transitions
```
state                a   b   c   d   e
pass next            b   b   a   e   b
failure next         c   d   a   a   e
pass surplus charge  0   0   1   2   0
```
There is no charge on a failure besides its unit baseline. The possible final correction stays between zero and two. This is precisely the edge-potential form of the cited minimum recurrence, not the recurrence for a fixed sequence of heights.

The stationary law in state order a,b,c,d,e is
```
(x², p, x³, xp, xp) / D,    D=1+x−x²+x³.
```
Indeed c=xa, d=xb, e=d, and a=c+xd in the stationarity equations, and the displayed entries sum to D. The chain is irreducible and aperiodic. The ergodic average minimum cost per step is therefore
```
m(x)=x + p(x³+2xp)/D.
```
In particular a fair shuffled-looking word costs **8/11 per step**, not merely the baseline 1/2 nor the sharp maximum of the count envelope.

The same limiting value holds in probability and in mean when a word is shuffled uniformly with exactly f failures and N−f passes, if f/N→x. Two consecutive passes synchronize every state to b. For a fixed lookback L, replace the actual state by one computed from just the last L symbols with arbitrary initialization. In the independent model it differs only when the lookback contains no PP, an event of probability at most (1−p²)^floor(L/2), by checking disjoint pairs. In the fixed-count model the law on any fixed L-window approaches that independent law by sampling without replacement, so the expected fraction of exceptional windows has the same limit bound. Bounded functions of fixed windows have variance O_L(1/N) for the empirical mean: intersecting pairs contribute O(L/N); for disjoint windows the joint hypergeometric law differs from the independent product of local laws by O_L(1/N), uniformly when f/N stays in a compact subset of (0,1). First take N→∞, then L→∞; the terminal correction is bounded and vanishes after normalization.

## Fair fluctuations

In the independent fair case the stationary law is (2,4,1,2,2)/11. Let Y be the baseline-plus-charge edge reward. The Poisson adjustment h=(-2,0,1,5,−5)/11 satisfies (I−P)h=E[Y | state]−8/11. Thus Y−8/11+h(next)−h(state) is a bounded martingale increment. Its conditional pair of possible values, in units 1/11 and in pass/failure order, is
```
a: (−6,6)   b: (−8,8)   c: (0,0)   d: (4,−4)   e: (−3,3).
```
Its mean conditional variance converges to (2·36+4·64+2·16+2·9)/11³=**378/1331**, by the finite-state ergodic theorem. The bounded martingale central limit theorem now applies: bounded increments give the Lindeberg condition, and the adjustment from the endpoints is bounded. Hence the fair synthetic minimum, centered at 8N/11 and divided by sqrt(N), converges to a centered normal with that variance. This fluctuation statement is for independent symbols, not for the fixed-count shuffle.

The key transfer is the synchronizing PP word. It turns global ordering optimization into a local-window average except on a quantifiable rare event, while the failure amplitudes themselves are still optimized by the original three-state forward recursion.

## Conditioning on exact counts: the shuffle also has a CLT, with smaller variance

Take a uniform shuffle with exactly N/2 failures (N even). Center at 8N/11 and divide by sqrt(N). The variance rate is now **2394/14641**, not the independent-word rate 378/1331.

Here is a finite-matrix conditioning proof. With independent fair labels, tilt each transition by exp(uY+vF), where Y is its baseline-plus-charge reward and F its failure indicator. Let λ(u,v) be the simple Perron eigenvalue near (0,0), and Λ=log λ. The first and second derivatives of Λ are the mean vector and asymptotic covariance matrix of (∑Y,∑F); this follows by analytic spectral projection for the moment generating matrix, whose remaining eigenvalues have smaller moduli near zero. In particular Λ_uu=378/1331 from the martingale calculation, and Λ_vv=1/4 from the independent failure count. The tilt by v alone changes the Bernoulli probability to x=e^v/(1+e^v), giving Λ_uv=m'(1/2)/4. Differentiating the displayed rate yields m'(1/2)=84/121, hence Λ_uv=21/121.

For exact conditioning, insert Fourier inversion for ∑F=N/2 in the joint characteristic function with u=it/sqrt(N), v=iθ. The only Fourier saddle is θ=0 modulo 2π: for any other θ, equality of spectral radius with 1 in the entrywise triangle inequality would force all transition phases to be a common phase times differences of vertex phases, by irreducibility. The pass self-loop at b and failure self-loop at e would then require both 1 and exp(iθ) to equal that common phase, impossible. Thus the spectrum is uniformly separated from 1 off a neighborhood of zero, also for u near zero. Near zero, write θ=z/sqrt(N). The quadratic expansion of Λ gives, after centering, the factor exp(−(Λ_uu t²+2Λ_uv tz+Λ_vv z²)/2). The local integral is justified by a Gaussian bound: the real part in the θ-direction is at most −cθ² near zero, with perturbation O(|tθ|/sqrt(N)+t²/N), and the leading eigenprojection tends to its unperturbed coefficient. Dividing by the analogous integral at t=0 and completing the square gives variance
```
378/1331 − (21/121)²/(1/4) = 2394/14641.
```
The bounded endpoint correction changes the conditional characteristic function by O(1/sqrt(N)) and has no effect. This proves the fixed-count shuffle law without assuming a shuffle is unconditionally independent. It is still a law for optimized synthetic patterns, not a model of consecutive primes.
