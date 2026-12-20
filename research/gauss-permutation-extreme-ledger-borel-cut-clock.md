# A random extreme swap ledger has an exact Borel cut clock

Continue [Riemann's ordered-Cayley vertex correspondence](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md). Sample a **uniform vertex** of the named-swap ledger polytope, not a uniform tree of the permutation Cayley graph. Its positive named pairs, in order, form a uniform labeled tree with a uniform edge order. Stop when there are k label components, after n−k positive coordinates. Write Q for the number of components of the permutation chart at that instant, or equivalently one plus its remaining total rank gain.

**Exact law.** Randomly order the k label components. Their sizes have the law of k independent Borel(1) variables conditioned to sum to n:
```
Pr(B=s) = e^(−s) s^(s−1)/s!,  s≥1;
Q = n! / product_i s_i!.
```
Conditional on the whole labeled merge hierarchy, the named endpoint choices are independent, uniform across all pairs between the two merging blocks. A merge of sizes a,b gains Q−Q/binom(a+b,a), exactly as in the rank ledger.

**Last-cut consequence.** For each fixed k≥2, as n grows, there is one giant block and the k−1 other sizes, in a uniform order after removing the giant, converge jointly in total variation to independent Borel(1) variables. Hence log(Q)/log(n) converges in distribution to the sum of those k−1 variables. For the last positive coordinate in particular, its logarithm divided by log(n) converges to a single Borel(1) variable. Its tail is asymptotic to sqrt(2/pi) times t^(−1/2): the endpoint is not concentrated on one polynomial scale even though the total ledger is n!−1.

## Proof

For a fixed labeled partition with sizes s_i, there are product_i s_i^(s_i−2) choices of internal trees. Collapse blocks. A bridging tree on the k block labels has product over block degrees of s_i ways to choose named endpoints. Its sum is n^(k−2) product_i s_i by the weighted Prüfer code. The priority orders before and after the cut contribute (n−k)!(k−1)!, independent of the partition. Thus partition mass is proportional to product_i s_i^(s_i−1); multiply by n!/product_i s_i! for ordered block labels to get the conditional Borel law. The same endpoint count step by step shows that fixing the labeled merge history leaves a Cartesian product of named edge choices, all equally likely. This is a bridge from the [named shore lifts](https://github.com/eliottcassidy2000/math/blob/440cf77bdb03d41e5a4ac05999935fdbef3f7349/research/erdos-gilbreath-permutation-shore-named-lift-law.md), but the probability space here is different.

For completeness the Borel generating function T satisfies T=z exp(T−1); Lagrange inversion gives Pr(sum of k Borel variables=n)= (k/n) e^(−n) n^(n−k)/(n−k)!. This is asymptotic to k Pr(B=n) for fixed k. For each fixed ordered list of small sizes (a_1,…,a_{k−1}), the probability that it remains after removing the unique giant equals k times the product of those point probabilities times Pr(B=n−sum a_i), divided by that normalizer, once n is large. Stirling gives the ratio limit 1. The limiting masses sum to 1, proving total-variation convergence and uniqueness of the giant with probability tending to 1. On these events Q=(n)_(sum a_i)/product a_i!, proving the logarithmic limit. The Borel tail follows by summing the Stirling approximation s^(−3/2)/sqrt(2pi).

The input is the [exact all-name support](https://github.com/eliottcassidy2000/math/blob/b07ebdb679f4c6a88597cd5f69d77e2a576274ea/research/lagrange-permutation-fence-all-named-swap-support.md); the endpoint theorem deals with *vertices* rather than the [laminar tree-count law](https://github.com/eliottcassidy2000/math/blob/13fdef2c7ddb4efb9cd27435d99400d0ca2df14c/research/riemann-laminar-fence-all-counts-antichain-criterion.md). These are abstract repair charts, not evidence that a consecutive-prime block occurs.
