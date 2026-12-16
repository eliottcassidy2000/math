# Equal petals: exact randomized two-batch erasure budget

Extend the [randomized last-round law](https://github.com/eliottcassidy2000/math/blob/57903ba224368001231f5a8061f686b6df6f287a/research/erasure-sunflower-randomized-round-edge.md). There are m disjoint petals of q flags each, with baseline all zero versus one petal all one, and at most e<q located erasures fixed before private coins. Count every query in a batch. Among zero-error two-batch strategies, the exact worst-input expected budget is
```
min over 1≤b≤e+1 of  m b + (e−b+1) binom(e,b)/binom(q,b).
```
There is no gain from starting on an asymmetric subset of the petals. The minimizing width can exceed one; for (m,q,e)=(2,100,50) it is four, with cost about 10.76039 instead of 27 at width one. This is about the oblivious expected budget, not the deterministic worst transcript.

## Optimal second batch and a lower distribution

On the all-zero input, a petal remains unresolved exactly when all its first-batch queries are erased, including a petal not queried at all. If a first transcript has a observed erasures, the second batch must query at least e−a+1 distinct remaining flags in each unresolved petal to ensure a live read. This is also sufficient, and enough physical flags remain since q>e and every first read on that petal was erased. An all-one petal can only end the procedure earlier.

For a lower bound choose a uniformly random target petal and erase e uniformly chosen flags there. Fix a deterministic opening with widths b_i and B=Σb_i. Let k be the number of zero widths. On this distribution the expected total is bounded below by
```
B + k(e+1) − k e B/(m q) + (1/m) Σ_{i:b_i>0} h(b_i),
h(b)=(e−b+1) binom(e,b)/binom(q,b) for b≤e; h(b)=0 otherwise.
```
The third term accounts for the expected observed erasures on the target, which reduce the cost of each unopened petal. The final term is the target's unresolved risk if it did open and all of its first reads were erased.

If k>0, changing one of the zero widths to one decreases this expression by the negative increment
```
−e + (e/(m q))(B−k+1+e) < 0  (e>0),
```
since B≤(m−k)q and e<q. Thus no optimum of the lower-bound problem leaves a petal unopened. With k=0 the expression separates over petals and is minimized by giving each the same minimizing width b. This bounds randomized mixtures as well as deterministic openings, since the lower distribution is fixed. At e=0 the answer is trivially m.

## Balanced opening attains it

Choose uniformly random b-flags independently in every petal. Then use the optimal second batch above. If s erasures were placed in a particular petal its unresolved probability is binom(s,b)/binom(q,b). Conditional on that event there are b observed erasures in it and an expected b(e−s)/q in all others when the adversary uses the full budget. Thus its expected second-batch contribution is
```
g(s)=binom(s,b)/binom(q,b) · (e−b+1−b(e−s)/q).
```
For s<b this is zero. For s≥b rewrite the factor after the binomial as A+(b/q)(s−b), where A=e−b+1−b(e−b)/q>0. The identity (s−b)binom(s,b)=(b+1)binom(s,b+1) expresses g as a nonnegative linear combination of binomial sequences, which are discretely convex. Consequently the sum over petals is maximized by concentrating all erasures in one petal. For an adversary using fewer than e, let the actual erasure count be E<e; the same convexity proof for the function with e−b+1−b(E−s)/q shows concentration at E is worst, giving (e−b+1)binom(E,b)/binom(q,b)≤h(b). Adding mb attains the formula.
