# Exact forbidden-run drift at a prescribed color density

The [two-cap stationary optimum](https://github.com/eliottcassidy2000/math/blob/6a400cd911f30ef1928e47ced3d0f57a80bccf88/research/gilbreath-local-drift-two-forbidden-run-lengths-sharp.md) lets the zero density float. At a fixed density the optimum may instead force early *continuations* in one color. Here is the exact finite formula, with no Markov restriction in the lower bound.

For cap h, define C_h(L) on 1≤L≤h by linearly interpolating the following points:
```
(1,1)
(j+2−2^(1−h+j), j+2^(1−h+j)),    j=0,...,h−1.
```
For a process forbidding zero runs longer than h and one runs longer than k, prescribe zero density ρ. This is possible iff 1/(k+1)≤ρ≤h/(h+1). Its minimum stationary mean absolute conditional bias is
```
min [C_h(ρ T)+C_k((1−ρ)T)]/T
over max(1/ρ,1/(1−ρ)) ≤ T ≤ min(h/ρ,k/(1−ρ)).
```
It suffices to test the ends and any interpolation breakpoint in either argument. For example with both caps 3, the cost at density 1/2 is 1/7. Fixing a density away from 1/2 can raise the cost substantially.

## The one-run lower boundary

For a run with at most h occupied sites, minimize its expected bias cost minus λ times its expected length, including the conditional decision at the last site. At each step the expression is |2p−1|−λ+pF, where p is its conditional continuation probability and F is the optimal subsequent value. This expression is minimized at one of p=0,1/2,1. Thus this lower bound holds even for decisions using the entire prior history.

If λ≤−1, immediate stopping is optimal at all remaining lengths by induction, since F≥2. If −1≤λ≤1, the fair branch is optimal at all nonterminal states: the fair-run value C−λL lies between −2 and 2, so it beats both extremes. If λ>1, F starts at 1−λ and decreases strictly as remaining length increases, since the fair branch has value −λ+F/2<F when F>−2, and the continuation branch has value 1−λ+F<F when F<−2 (ties are harmless). It follows that the policy forces continuation at the first j sites, then switches to fair coins up to the cap. Its expected length and cost are exactly the listed point with index j. These points form the lower convex chain: its slopes are −1, followed by (1+2^(−h+j+1))/(1−2^(−h+j+1)) between points j and j+1, strictly increasing. Supporting lines prove the full lower boundary for arbitrary history-dependent strategies.

For attainability on a segment between two listed points, the two deterministic-choice policies for adjacent j differ at just one run age. Vary its conditional continuation probability between 1/2 and 1; survival until that age is fixed, and expected length and cost interpolate affinely with no sign change in the bias. Between immediate stopping and the fair policy, vary the first continuation probability between 0 and 1/2. This yields every boundary point using observable run age only and avoids assuming that a hidden mixture gives the same conditional cost.

## Gluing the two colors

In stationarity, starts of zero runs and one runs have the same positive flux ν. The mean lengths at such starts must then be ρ/ν and (1−ρ)/ν, so T=1/ν is their sum. The runwise lower boundary gives the claimed objective by summing the two conditional costs at their starts; bounded run lengths justify ignoring endpoint remainders. Conversely alternate the two interpolating policies, which depend on current color and its observable age. The finite run-age chain has a stationary distribution with exactly the specified density and cost. On every region between the breakpoints the objective has the form a+b/T, hence need only be checked at region ends.

With h=k=3 and ρ=2/3, T ranges from 3 to 9/2. The breakpoints are T=3, 15/4, 9/2 (the zero-run length crosses 5/2 at 15/4). The respective ratios are 5/9, 3/5, 7/9. Thus the optimum is **5/9**, attained at mean run lengths 2 and 1. This is a stationary binary-process theorem, not a prime-gap estimate.
