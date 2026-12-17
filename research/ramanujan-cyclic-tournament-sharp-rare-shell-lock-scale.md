# The sharp rarity scale for cyclic tournament simplex aliases

Fix an odd prime p and put n=p^e. Among uniformly chosen marked cyclic tournaments, the probability that the simplex metric has more than its converse pair is
```
exp(−Θ_p(sqrt(n log n))).
```
This identifies the order in the exponent, not a leading constant. It sharpens the earlier [two-hub upper bound](https://github.com/eliottcassidy2000/math/commit/bc793ec8953307c13d2f28d766fe0ec4410f7241). The [lock graph theorem](https://github.com/eliottcassidy2000/math/commit/2a413b3cab44b1f72b70b6016a813f993b7329d9) equates the event with graph disconnection.

## Upper bound: keep the precision of the collision

Put B_p(L)=sum_a (2^(−L) binom(L,a))^p, the chance that p independent Binomial(L,1/2) counts tie. For fixed p, −log B_p(L)=Θ_p(1+log L) for L≥1: the upper bound on B follows from the maximum atom bound O(L^(−1/2)), taking the (p−1) remaining factors out of the sum; a central interval of Θ(sqrt L) entries with atom ≫ L^(−1/2) gives the reverse order by Stirling. The uniform constants absorb small L, where B<1.

For edge i—j, i<j, the independent parent pairs at depth j−1 in shell i number (p−1)p^(j−i−1)/2. Each must have equal child counts, of length L=p^(e−j). Hence its absence costs
```
−log Pr(i—j absent) = Θ_p(p^(j−i)(1+e−j)).
```

Keep the 1—e edge, join small intermediate j to e, and join large j to 1. The clock switch is at j_*=floor((e−log_p e)/2), not the midpoint at e/2. On the small side p^(e−j)≳sqrt(ne). On the large side p^j(1+e−j)≳sqrt(ne): this expression is increasing for integer j≤e, so evaluate at the junction where e−j is comparable to e. The 1—e edge costs Θ_p(n). The spanning-tree union bound gives the claimed upper bound because its e−1 prefactor is subexponential on this scale.

## Lower bound: an exact isolated-shell event

Isolate the single shell j nearest that switch. Incoming edge absence says that the children of every noncentral parent at level j−1 agree in plus count, no matter which earlier shell the parent occupies. This costs B_p(L)^((p^(j−1)−1)/2). Outgoing edge absence says every noncentral child in the central parent at level j−1 must be monochromatic, by upward induction from its leaves. There are (p−1)/2 independent root coset pairs, each with L signs; the cost is 2^(−(p−1)(L−1)/2). The two events concern disjoint shells, so exactly
```
Pr(shell j is isolated) = B_p(p^(e−j))^((p^(j−1)−1)/2)
                         * 2^(−(p−1)(p^(e−j)−1)/2).
```
At the chosen j, p^(j−1)(1+log L) and L are both O_p(sqrt(ne)), proving the matching lower bound. At n=27, direct integer enumeration gives isolated-shell counts (32,224,32) among 8192 words and 272 words disconnected. These individual counts exactly reproduce the one-packet census, but the two-sided large-size scale comes from optimizing which valuation shell is isolated.

**Transfer boundary.** The extra square-root logarithm comes from keeping the actual integer child-sum collision at the coarser hub, whereas a one-bit match would give only the square-root bound. The [noisy hot-run example](https://github.com/eliottcassidy2000/math/commit/8f9292032695583853fe42fd4bca92bb971d4691) likewise distinguishes exact integer summaries from binary marks, but neither independence of child blocks nor these binomial laws are asserted for actual prime gaps. Conversely the [Hamiltonian run bijection](https://github.com/eliottcassidy2000/math/commit/9f0b2669ec121ded57bf2e77cc6dd4ccc772f732) concerns the special modular concatenations; the rare-isolated-shell construction above does not imply that cycle counts are constant on general metric fibers.
