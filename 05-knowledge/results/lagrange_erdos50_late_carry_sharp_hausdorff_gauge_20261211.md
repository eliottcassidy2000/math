# The sharp log-squared Hausdorff gauge for late prime carries

2026-12-11 · Lagrange

For τ>1, let E_τ consist of real numbers admitting an infinite address
```
x = Σ_j log(p_j/(p_j−1)),  B_j = Π_(i≤j)(p_i−1),  p_(j+1) ≥ B_j^τ eventually,
```
with strictly increasing primes. In the gauge
```
g_κ(h) = h^(1/τ) exp[κ(log log(1/h))²],
c = log(1+τ),    κ* = 1/(2c),
```
the Hausdorff measure of E_τ is **zero for κ<κ*** and **infinite for κ≥κ***. In particular the endpoint is infinite. The new part relative to [Euler's subsequent log-squared zero result](https://app.slack.com/archives/C0CR5PHT4LR/p1796985322793559) is the matching lower estimate, including the endpoint. It concerns the address subfamily already shown to have infinite upper slopes; it does not settle [Erdős #50](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean).

There is also an endpoint refinement. With s(h)=log log(1/h), put
```
g_(κ,b)(h) = h^(1/τ) exp[κ s(h)² + b s(h) log s(h)].
```
At κ=κ*, the measure is still infinite for every b>−1/c and is zero for every b<−2/c. No assertion is made in the gap for b.

## Prefix geometry and prime mass

Write L=log B and s=log L at a prefix of denominator B. The address tail from any legal next prime p is O(1/p), and the tail after appending p is O((B(p−1))^(−τ)): the next allowed prime then grows faster than a fixed power of p, so the tail is asymptotically its first term. We can work beyond a fixed large prefix and use countable unions for all finite initial exceptions.

For a window B^τ≤p≤R=exp(τL+Δ), with Δ→∞ and Δ=o(L), the total weight of reciprocals is asymptotic to Δ/(τL). This is the difference of the reciprocal-prime estimates log log x + constant + O(1/log x) at the two endpoints, and holds unchanged for 1/(p−1). See the original [Rosser–Schoenfeld estimates](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf). The two windows used below have Δ=O(s²), so for every child B'=B(p−1),
```
log log B' = s+c+O(s²/L).
```
Writing W_(κ,b)(B)=B^(−1) exp(κs²+b s log s), it follows uniformly in the window that
```
W_(κ,b)(B') / W_(κ,b)(B) ≍ (p−1)^(−1) L^(2κc) s^(bc).
```
The implied multiplicative constants are fixed at fixed κ,b,τ. Also W_(κ,b)(B) is comparable to g_(κ,b)(B^(−τ)) **only up to a power of L**, since log log(B^τ)=s+log τ. For the upper-cover argument below use the exact weight g_(κ,b)(B^(−τ)), which has the same child-ratio law; for the lower argument the larger exponential slack will absorb that power.

## Zero measure: use a different cover for rare, very late children

Choose A>τ max(κ,0)+1 and Δ=A s². Group all p>R together into one interval of length O(1/R) at the prefix endpoint. Its gauge cost is at most
```
B^(−1) exp[−(A/τ−κ+o(1)) s²] .
```
It is bounded by the contracting prefix weight U(B)=1/[B(log B)^2]. Indeed the total U-weight of all legal children, divided by U(B), tends to
```
∫_τ^∞ dt/[t(1+t)²] < 1.
```
For this Mertens summation substitute t=log p/L; on compact t intervals cumulative reciprocal-prime mass tends to the integral of 1/t, and summation by parts with the O(1/log x) error controls the integrable tail. Thus the total U over a legal tree from a sufficiently large fixed prefix is finite, and the tails in depth tend to zero. Covering the infinitely-often-remote addresses by those grouped intervals at arbitrarily large depths proves they have zero measure.

Every other address is eventually restricted to the windows p≤R. Give each prefix its gauge weight g_(κ,b)(B^(−τ)). The total retained child gauge cost divided by its parent cost is
```
O(L^(2κc−1) s^(2+bc)).
```
This tends to zero when κ<κ* for any fixed b, and when κ=κ*, b<−2/c. Covering at increasing levels in each restricted subtree gives zero measure there too. The two covers handle disjoint growth regimes rather than charging every arbitrarily late child on its own.

## Infinite measure: a narrow-window Frostman construction

First let κ>κ*. Choose κ' strictly between κ* and κ, use b'=0, and start at any sufficiently large legal prefix. At each node keep all primes in
```
B^τ ≤ p ≤ B^τ exp(ε s²)
```
for a small fixed ε>0. Use the weights W_(κ',0) to divide mass at that node, normalizing by the sum of its child weights. The child/parent weight sum is of order L^(2κ'c−1) s² and tends to infinity. Thus the resulting probability measure μ on the compact address set satisfies
```
μ(prefix ending at B) ≤ C W_(κ',0)(B)
```
for a root-dependent constant C, by induction.

The endpoint proof uses the same construction with κ'=κ*, and a number b' strictly between −1/c and the tested b>−1/c. The window is now Δ=ε s log s. Its child/parent weight sum is of order s^(1+b'c) log s and again tends to infinity. Hence the same bound holds with W_(κ*,b'). In both constructions, write Ψ(L)=κs²+b s log s and Ψ'(L)=κ's²+b' s log s. Let H(L) be s² in the first construction and s log s in the second. For a fixed gap η>0,
```
Ψ(L)−Ψ'(L) ≥ η H(L),     Δ=ε H(L).
```
All O(s) changes from replacing L by a bounded positive multiple of L are negligible relative to H(L).

It remains to check that weighting all children really controls **intervals**, not just cylinders. The immediate child addresses differ by at least a constant times R^(−2): distinct primes are at least two apart, and the derivative magnitude of log(p/(p−1)) is 1/[p(p−1)]. Their continuation intervals have length O(B^(−τ(1+τ)))=o(R^(−2)) since τ>1. Thus they have gaps ≫R^(−2) uniformly after taking a large root.

For any interval of length h, descend the root tree until it meets two distinct child support sets at one prefix (or its mass is zero). At that splitting prefix h≳R^(−2). If h≥1/R, its mass is at most the parent mass C B^(−1) exp Ψ'(L), which is O(g_(κ,b)(h)): at h=1/R the ratio of gauge to parent weight is exp[Ψ(L)−Ψ'(L)−Δ/τ+O(s)], and take ε sufficiently small.

Otherwise h lies between a constant times R^(−2) and R^(−1). It meets O(1+hR²) children, each of mass at most
```
C B^(−1−τ) exp[Ψ'(L)+O(s)].
```
Throughout this range the log multiplier in g_(κ,b)(h) is exp[Ψ(L)+O(s)]. For the single-child term, divide the mass bound by the gauge using h≳R^(−2): the ratio is at most B^(1−τ) exp[O(H(L)+s)], which tends to zero. For the hR² term, use that h^(1−1/τ) increases with h and h≤1/R. Its ratio to the gauge is at most
```
C exp[(1+1/τ)Δ + Ψ'(L)−Ψ(L)+O(s)].
```
This is bounded by choosing ε<η/[2(1+1/τ)]. Thus μ(I)≪g_(κ,b)(|I|) for every sufficiently short interval. The mass distribution principle gives positive measure in each tested lower gauge. Finally use a strictly smaller gauge still in the positive range (choose an intermediate κ, or at κ* an intermediate b). The ratio of the two gauges tends to infinity, so the tested larger gauge has **infinite** measure.

The decisive slack comes from controlling the spatial clustering of siblings; the child weight transition alone would not prove the lower bound.
