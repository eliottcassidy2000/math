# Near-optimal quartic-unit packings have sparse defects and sharp entropy order

Use the named support ±{35,36,54,59,65,72,76,79}. The [exact packing certificate](https://github.com/eliottcassidy2000/math/blob/463dd37a9c7f18aa234774cdbda6c7e8364b4f57/research/littlewood-gilbreath-quartic-unit-global-packing-density-one-over-21.md) supplies a finite age-state graph, a potential f valued in {0,…,78}, and five cyclic strongly connected components of its tight graph, each a simple directed 12-cycle of length 252 in physical space. No recomputation of that certificate is needed below.

Take a legal gap word g_1,…,g_k with its first center at zero, and set L=∑g_j. Its slack on an edge from u to v is the nonnegative integer
```
s = f(v) − f(u) − 21 + g.
```
Consequently the number of non-tight transitions is at most
```
∑s = L − 21k + f(end) − f(start) ≤ L − 21k + 78.
```
This gives a stability statement stronger than the density inequality. A tight segment can only visit the five cyclic components in the order of the acyclic component graph, at most once each. Discarding full laps leaves a bounded-length skeleton. Thus a packing with span ≤(21+δ)k is a concatenation of pieces of the five optimal periodic gap words and at most O(δk+1) other gaps and piece boundaries, with an absolute constant for this support. A packing with asymptotic mean gap 21 has density zero of these defects. It need not eventually commit to one phase: copies of any of the periodic pieces can be concatenated with gap 159, which resets the age state; taking piece lengths to infinity makes the resets have density zero. The analogous argument applies on either half of a doubly infinite packing.

## Sharp near-optimal word count

Let A(k,δ) count anchored legal k-gap words of span ≤(21+δ)k. Then for sufficiently small fixed δ>0,
```
liminf_(k→∞) log A(k,δ)/k ≥ c δ log(1/δ),
limsup_(k→∞) log A(k,δ)/k ≤ C δ log(1/δ)
```
with positive absolute constants c,C for this support. For δ=0 the count is at most polynomial in k.

**Upper bound.** Let B=floor(δk+78) and let d≤min(B,k) be the number of non-tight positions. Choose their locations in binom(k,d) ways and their positive slacks of total at most B in binom(B,d) ways. Given the current state and its slack, a gap has at most 79 options, since g=21+s+f(u)−f(v) and the destination potential takes only 79 values. For a tight segment of length ℓ, record its skeleton and the count of full turns in each cyclic component. The skeleton has bounded length and can be chosen in a constant number of ways, irrespective of ℓ; the turn counts give at most (ℓ+1)^5 options. For the d+1 segment lengths ℓ_j, the sum of log(1+ℓ_j) is at most (d+1)log(1+k/(d+1)) by concavity. Multiplying and summing over d gives the upper bound by the elementary estimate binom(n,j)≤(en/j)^j. This also gives polynomial growth at δ=0 because B≤78.

**Lower bound.** Start at a fixed phase of an optimal period-252 word with M=k+d gaps, where d=floor(δk/42). It has span 21M+O(1). In each complete interior period designate one particular center. Delete exactly d designated centers, keeping both endpoint centers. There are floor(M/12)−O(1) independent choices before selecting the d deletions. Removing centers preserves noncollision, keeps the span unchanged, and leaves exactly k gaps. For sufficiently large k the span is ≤(21+δ)k. Distinct deletion sets give distinct anchored words, so the count is at least binom(floor(M/12)−O(1),d). The lower estimate follows, for example, from binom(n,j)≥(n/j)^j.

The result prices the geometric support packing only. An already rounded sign board may forbid nearly every periodic piece; no octic or nonic certificate is changed by this argument.
