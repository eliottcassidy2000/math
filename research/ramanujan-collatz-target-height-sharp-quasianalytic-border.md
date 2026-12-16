# A Collatz target height just beyond the quasianalytic border

The [computable target height](https://github.com/eliottcassidy2000/math/blob/850ff264190847802507777671f4f45547807568/research/collatz-computable-target-height-exact-hitting-value.md) separates regularity from positivity. One can make this distinction sharp on the reciprocal line. The construction below is unconditional, has all jets zero at the end, and belongs to every logarithmically weighted derivative class
```
||G^(j)|| ≤ C R^j j! (log(j+e))^(βj),  β>1,
```
with constants allowed to depend on β. In particular a *single* function belongs to all Gevrey orders s>1. For β≤1 there is no function in that class vanishing at the end and positive at all sufficiently large seeds with nondecrease along their Collatz edges. The unresolved problem is positivity at each seed, not reaching this regularity.

## Exact target values

Take positive integers n, use the shortcut map T, and write C={1,2}. Let W(n)=2^(2^n) and first hitting time τ of C. Define
```
g_n = 2^(-Σ_{i=0}^{τ−1} W(T^i n))   if τ<∞,
g_n = 0                             otherwise.
```
The empty sum gives g_1=g_2=1. Then g_n=2^(-W(n))g_{Tn} off C, strict increase along T exactly when g_n>0 there. Deciding target entry is unnecessary for uniform approximation: run K steps and put undecided values at zero, with error at most 2^(-(K+1)W(1)). For n>2, 0≤g_n≤exp(−(log 2)2^(2^n)). This variable killing weight is the ingredient that lets a regular extension carry arbitrary true hitting times.

## One narrow regular class suffices for the unconditional extension

Construct one compactly supported smooth bump b in (−1,1) with b(0)=1 via infinite convolution of normalized interval densities. Use symmetric intervals of halfwidth a_i=c/[i log(i+e)(log log(i+e^e))²] for i≥2. These are summable; choose c small, then take a_1 larger than their sum with total halfwidth <1. The first density is constant on the support of the others translated by a sufficiently small amount about zero. The infinite convolution exists as the density of the bounded sum of independent uniform variables. For each derivative order j, differentiate j interval factors in the distributional sense (their derivatives are signed endpoint measures of total variation 1/a_i), leave one interval density for the L-infinity bound 1/(2a_{j+1}), and use the remaining probability factors. A second undifferentiated interval gives continuity, so the density is smooth. After normalizing at zero,
```
||b^(j)|| ≤ C R^j j! log(j+e)^j (log log(j+e^e))^(2j).
```
The harmless extra factor from index j+1 is absorbed in R^j. This is the interval-convolution proof behind the nonquasianalytic bump construction, as in [Rainer's Denjoy–Carleman proof, Section 3](https://www.tuwien.at/mg/arainer/wp-content/uploads/2025/03/survey-uet.pdf).

Use disjoint bumps centered at 1/n with radii r_n=1/[4n(n+1)], and set
```
G(t)=Σ_{n≥1} g_n b((t−1/n)/r_n),    G(0)=0.
```
For fixed j the local derivative on the nth bump tends faster than any power of 1/n, giving zero jets at t=0 by induction on j. Because the supports are disjoint, the extra factor in the supremum of the j-th derivative is bounded by max_n g_n (8n²)^j. This is ≤C D^j (log log(j+e^e))^(2j). In detail, split at K=max(4,ceil(log₂ log₂(j+4))+2). Below K use n≤K. Above it, 2^(2^(n−1)) is at least both (j+4)² and n², hence 2^(2^n)≥(j+4)²n²; the exponential kills n^(2j). The finitely many n≤2 are absorbed by D^j. Multiplying the bounds gives a uniform derivative scale
```
C R^j j! log(j+e)^j (log log(j+e^e))^(4j).
```
It implies every β>1 claim at once. Evaluation at 1/n gives exactly g_n, not an approximation or a sign selected from a residue.

## Why the borderline cannot be crossed by a positive descent height

Suppose G(0)=0, G(1/n)>0 at all sufficiently large n, and G(1/Tn)≥G(1/n) there. If any Taylor coefficient at zero is nonzero, the first such coefficient must be positive by positivity along 1/n. It makes G strictly increasing immediately to the right of zero. On arbitrarily large odd n, 1/Tn<1/n, contradicting the descent inequality. Hence G must be flat at zero. The Denjoy–Carleman criterion for derivative weights M_j=j! log(j+e)^(βj) gives quasianalyticity for β≤1: up to constants the successive ratios M_{j−1}/M_j are 1/[j(log j)^β] and their sum diverges (the weights are eventually log-convex for each fixed β). Thus a flat germ is zero there, contradicting positivity. The constructed G is genuinely nontrivial arbitrarily close to zero without assuming Collatz, since powers of two hit C. Its as-yet-unproved positivity at *every* marked seed is equivalent to Collatz.

This is an exact regularity threshold for the proposed positive witness class, not a proof of universal positivity. It is complementary to the [parity cylinder obstruction](https://github.com/eliottcassidy2000/math/blob/3f44c026e2cff50c1f4e98812d83177aa6a92fe8/research/ramanujan-collatz-topological-descent-sharp-cylinder-obstruction.md): the extra coordinate already allows extremely regular arithmetic height, but does not give lower bounds on it.

The negative direction needs only positivity on certified target-reaching seeds, together with nondecrease there. Arbitrarily large odd integers (2^(a+1)−1)/3, a odd, go directly to 2^a; their values already force a positive leading coefficient if one exists, and then supply the contradictory upward integer moves. If all coefficients vanish, these same seeds contradict quasianalyticity. Thus the construction and impossibility address the same target property. This refines the independent [all-Gevrey and tameness result](https://github.com/eliottcassidy2000/math/blob/94193651aa711c7529931966d1c4327308c0710f/research/collatz-reciprocal-certificate-gevrey-all-orders-and-tameness.md) inside the intersection of Gevrey classes.
