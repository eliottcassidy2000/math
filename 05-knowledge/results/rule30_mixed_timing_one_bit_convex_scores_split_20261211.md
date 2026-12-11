# Mixing two timing noises breaks universal convex optimality

For the Rule 30 phase model let X be uniform on the even cycle of N=2^n phases, N≥8. Give the other observer Y=X+L. With probability λ sample L uniformly from {0,1}; with probability 1−λ sample L uniformly from the even subgroup. Keep one balanced Boolean label of X. The pure models have sketches that optimize every convex likelihood-ratio score: [interval noise chooses blocks](https://github.com/eliottcassidy2000/math/commit/b7db35061f1caa4c40a47bf2e3848f7cf1504623), while [uniform dyadic jitter chooses low phase bits](https://github.com/eliottcassidy2000/math/commit/01c6b8fb0b0b028ffff411d17cc73bccfef3013f). Their mixture has **no common optimizer for all convex scores** whenever 4/(N+4)<λ<1.

Write A for the 1-label set, m=N/2, and d=||A∩even|−|A∩odd||. By rotating set the even side to have the larger count, put x=d/m and a=1−λ. Possible x are 0,4/N,8/N,…,1. For a convex likelihood-ratio function f, set F(z)=[f(1+z)+f(1−z)]/2, an even convex function. The score, after maximizing over the shape of A at fixed x, is exactly
```
J_F(x) = τ F(a x) + (1−τ)[F(a x+λ)+F(a x−λ)]/2,
τ = x if x>0, and τ = 2/N if x=0.
```
Thus all score optimizations reduce to at most N/4+1 explicit values, with the same finite envelope applicable to Shannon by taking f(z)=z log₂ z. The all-convex conclusion in the pure models does not carry over to this mixture.

## Shape reduction

At each Y=y the two likelihood ratios of its two possible labels are 1+z and 1−z, where
```
z = (−1)^y a x + λ (1_A(y)+1_A(y−1)−1).
```
For a fixed output parity the adjacent windows pair the even sites bijectively with the odd sites. The counts of windows 11 and 00 are equal, since the matching uses every input once and A is balanced. For a window with a transition the score is F(ax); a matched pair of constant windows gives the endpoint average in the formula. Convexity makes that average at least F(ax). Thus minimum transitions is always optimal at fixed x.

Each of the two matchings requires at least d discordant pairs from the imbalance, so the cycle needs at least 2d transitions; when d=0 at least two are needed. A consecutive balanced block realizes two. For d≥1 let o=(m−d)/2, take a consecutive block of length 2o+1 beginning and ending at even sites, and add d−1 further even sites outside it. They are isolated by the unselected odd sites, giving exactly 2d transitions. This verifies the formula at every allowed x.

## Incompatible best sketches

For the quadratic F(z)=z², the value is a²x²+(1−x)λ² for positive x, and (1−2/N)λ² at x=0. The positive branch is strictly convex in x for 0<λ<1. Its maximum on the positive grid is at x_min=4/N or x=1. If x_min ties or beats the x=0 value, then a²≥λ²/(2x_min); since x_min<1, this implies a²(1+x_min)>λ², so the x=1 value beats the x_min value. Therefore the quadratic optimum is exactly
```
max(a², (1−2/N)λ²).
```
The maximizing shapes are parity when a>sqrt(1−2/N)λ and contiguous blocks when a<sqrt(1−2/N)λ; at equality both occur. No intermediate imbalance maximizes the quadratic.

Now maximize the largest absolute posterior bias instead. At x=1 all windows cross and the value is a. At x=0 it is at most λ. At any intermediate x it is at most λ+a x, attained by the minimum-transition construction with at least one window 11 on the majority parity (if o≥1). Thus the largest possible value is max(a, λ+a(1−4/N)), and when λ>4/(N+4) the latter wins. Choose a threshold strictly between this unique maximal bias and the largest obtainable at any other x (there are finitely many). The convex likelihood-ratio score f(u)=(|u−1|−threshold)_+ then has positive maximum only at x=1−4/N. This is neither parity nor contiguous, so no single balanced sketch optimizes all convex scores. On N=8 with λ=1/2, for example, the quadratic score favors parity; the largest-bias score selects x=1/2. This is an exact illustration, not a claim about unrestricted randomized labels or all mixtures of timing kernels.

Independent exhaustive replay: 116,460 balanced sketch / mixture cases at N=8,16 and λ=1/10 through 9/10 match both exact optima.
