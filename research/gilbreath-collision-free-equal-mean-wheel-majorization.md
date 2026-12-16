# Equal-mean comparison of collision-free CRT wheels

[Kaczynski’s exact thinning](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) and [Euler’s Bernoulli factorization](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) control one collision-free tail. The following compares **two different tails with the same survivor mean**, even after starting from a mixture of marked prefixes.

Start with at most m live sites. A collision-free step of rate x=1/a kills each specified live site with probability x and kills at most one. Admit abstract rates 0≤x≤1/m; 0 pads a list and corresponds to no step. Suppose two lists have the same singleton survival s=∏(1−x). Compare their lists of log-hazards h=−log(1−x) after zero padding. If one list majorizes the other (its decreasing initial partial sums are all at least as large, with equal total), then the more concentrated list yields a count smaller in convex order: it has no larger expectation of any convex function of count. In particular it gives **no greater chance of complete clearance**. Among fixed-length abstract banks of a given mean the balanced log-hazard list maximizes clearance; this is an upper envelope, not an assertion that the balanced list is a prime wheel.

## Exact two-step proof

Keep all other primes fixed and move them first by CRT. Conditional on j live sites immediately before the two chosen steps, their probability of making two deletions is j(j−1)xy. The expected number of deletions is j[1−(1−x)(1−y)]. Thus, at fixed (1−x)(1−y), changing xy by Δ changes the expected final payoff by exactly
```
j(j−1) Δ [φ(j−2) − 2φ(j−1) + φ(j)]     (j≥2).
```
For j=0,1 the change is zero. This identity follows by shifting mass Δj(j−1) to each of j−2 and j, and removing twice that mass at j−1. It applies after averaging over *any* shared distribution of j from preceding steps, so does not assume the active-prefix mixture retains real roots. Alternatively the one-step count operators commute because each is I+xL for the same operator L.

At fixed h₁+h₂, balancing h₁,h₂ reduces e^(−h₁)+e^(−h₂) and increases xy=1−e^(−h₁)−e^(−h₂)+e^(−h₁−h₂). Repeated pairwise balancing gives the majorization assertion; each intermediate rate stays within the original global bounds. The m=1 case is simply a Bernoulli with parameter s, including x=1. For clearance, φ(j)=1(j=0) is discretely convex and the displayed second difference is nonzero only at j=2. Each balancing step therefore has an exact clearance gain of 2Δ·Pr(other steps leave exactly two live sites). This identifies when a seemingly beneficial equal-mean replacement is immaterial.

For instance, abstract steps a=(4,9) and a=(5,6) both retain a singleton with probability 2/3. Add a common step a=7 and start with three sites. The final means are the same; clearance is respectively 1/42 and 1/35, with gain 1/210. These integers specify eligible-class counts in the categorical model, not actual moduli for the shift-30 packet.

This compares finite conditional CRT distributions, not primality. For two concrete wheels whose log-hazard profiles are incomparable the theorem gives no total ordering. The exact gain formula can still be used to rank comparisons connected by explicitly chosen two-step transfers.
