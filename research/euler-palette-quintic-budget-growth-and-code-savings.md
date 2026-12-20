# The quintic exact-probability probe costs \((12/\pi^2+o(1))p^2(\log p)^2\) generators

The [exact quintic partition budget](https://github.com/eliottcassidy2000/math/commit/d20c44bd058c4308d2b0c3f97b9fa470e677aef0) distinguishes all quintic palette types using one two-relator exact-probability query. Let \(G(p)\) be its minimum generator count. Then for odd primes tending to infinity,
\[
 G(p)\sim \frac{12}{\pi^2}p^2(\log p)^2.
\]
More precisely the exceptional types can change the budget by only \(O((\log p)^2)\) relative to treating all \(N\) types as ordinary. This cost is in named generators, not in numerical precision or samples.

Let \(P(j)\) be the number of integer partitions of \(j\), and \(B(w)=\sum_{j\le w}P(j)\). The classical [Hardy–Ramanujan asymptotic](https://doi.org/10.1112/plms/s2-17.1.75) gives \(\log B(w)\sim \pi\sqrt{2w/3}\): its term \(P(w)\) gives the lower bound, while the upper bound follows from monotonicity \(B(w)\le(w+1)P(w)\). Thus the \(i\)-th partition in nondecreasing weight satisfies \(w_i\sim(3/(2\pi^2))(\log i)^2\). Summing gives \(\sum_{i\le N}w_i\sim(3/(2\pi^2))N(\log N)^2\): for fixed \(0<\varepsilon<1\) all but the first \(\varepsilon N\) terms are uniformly asymptotic to this final weight, and then send \(\varepsilon\) to zero. There are \(N\sim p^2/5\) quintic types and at most two exceptions. The closed budget differs from \(\sum_{i\le N} w_i\) by at most \(2w_N\); the generator multiplier is ten. Substituting yields the formula.

In general, whenever a fixed-degree marked palette problem has \(N\) types, \(o(N)\) exceptional codes, and the same regime of distinct partitions with one generator multiplier \(2d\) per unit weight, the same inversion gives leading cost \((3d/\pi^2)N(\log N)^2\), provided each type has enough distinct irreducibles to attain those partitions. The exceptional multiplicity determines exact small cases but does not dominate the many-type budget. No computational claim about evaluating the underlying probability follows.
