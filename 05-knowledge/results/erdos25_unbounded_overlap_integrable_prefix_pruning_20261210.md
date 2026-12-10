# Erdős #25 with several arbitrarily deep prime powers via overlap pruning

2026-12-10. Build on the [bounded-overlap-depth result](https://app.slack.com/archives/C0CR5PHT4LR/p1796912821801829) and complement the [one-deep-coordinate theorem](https://github.com/eliottcassidy2000/math/commit/3f03ea00). This is a natural-density subclass of the activated [Erdős problem #25](https://www.erdosproblems.com/25), not the general case.

**Scope correction.** For the original one-residue-per-modulus problem, bounded rank alone was already covered by the [squarefull-kernel truncation theorem](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation), which only bounds the number of exponent-one primes. The argument below gives an alternate prefix-pruning proof and allows arbitrary residue multiplicities subject to its stated overlap condition, not a new bounded-rank singleton case.

Each modulus has at most \(k\) distinct prime divisors. At each prime \(p\), collect the distinct local marked cylinders used by the rules, with arbitrary finite exponents. For \(x\in\mathbf Z_p\) let \(N_p(x)\) count the marked cylinders containing \(x\), possibly infinitely many. Put \(\beta_p(D)=\Pr(N_p>D)\).

**Theorem.** Suppose \(N_p<\infty\) almost surely for every \(p\), and for some \(D_0\) one has \(\sum_p\beta_p(D_0)<\infty\). Then the activated avoidance set has natural density equal to its Haar avoidance probability. Any number of prime-power coordinates in a packet may have arbitrarily large exponents; the assumption is on the union of the exceptional overlap events, not on the number of deep coordinates.

In particular the claim holds if, at each prime, all local residues come from at most \(O(p^c)\) coherent p-adic centers, uniformly for some fixed \(c\). The centers at different primes can be completely unrelated. This permits simultaneous unbounded depths at every prime of a modulus, and overlap depth can be unbounded even at a single prime. One center per prime gives an explicit \(O(2^{-D})\) pruning error.

## Proof

A local marked cylinder has finitely many strictly larger marked ancestors. Its order in the marked tree is one plus the number of these ancestors, ignoring levels with no tag. Discard any rule containing a local tag of order \(>D\). In the retained family every p-adic point belongs to at most \(D\) distinct marked tags at each prime. The bounded-overlap theorem therefore gives Haar-equal natural density for this family.

At a fixed prime, the union of discarded local tags is exactly the disjoint union of the marked cylinders of order \(D+1\). These are pairwise disjoint because two intersecting p-adic cylinders are nested, in which case their orders differ. Their total mass is \(\beta_p(D)\). If an original activated rule is hit but was discarded on account of \(p\), its hit belongs to one of those outermost discarded cylinders. Its modulus \(d\) divides the original modulus, so it too is activated at the hit. Up to \(X\), its count is zero when \(d>X\) and at most \(X/d+1\le2X/d\) otherwise. Hence over all primes the ordinary-density cost of discarded rules is at most \(2\sum_p\beta_p(D)\), and the Haar cost is at most \(\sum_p\beta_p(D)\). These bounds do not count how many rules reuse one bad tag.

For each \(p\), \(\beta_p(D)\to0\). The \(\ell^1\) majorant at \(D_0\) and dominated convergence give \(\sum_p\beta_p(D)\to0\); squeezing between the retained family and this error proves the claim. Equivalently, the hypotheses say that the union over \(p\) of the discarded local events has Haar probability tending to zero: those events depend on independent coordinates, and
\[
 \Pr(\text{some }N_p>D)=1-\prod_p(1-\beta_p(D)).
\]
The product formula also shows exactly where this uniform pruning argument stops.

If each prime has at most \(C p^c\) centers, any order-\(D+1\) cylinder has actual exponent at least \(D+1\) and each center can belong to at most one such cylinder. Thus \(\beta_p(D)\le C p^{c-D-1}\). This is summable for \(D>c\); it also tends to zero individually. For \(C=1,c=0\), the bound by the sum over all integers \(n\ge2\) is \(2^{-D-1}+2^{-D}/D\). This example has no prohibition on deep coordinates occurring together and no common rational anchor.

## Archive draws

The [Moore partial-flag repair](https://github.com/eliottcassidy2000/math/commit/1ea98cba) suggested keeping the first dropped mark rather than tallying every descendant. The [planar collision triple separation](https://github.com/eliottcassidy2000/math/commit/e0f33491) suggested separating each local overlapping cluster before the global density limit. The [Fermat physical factorization distinction](https://github.com/eliottcassidy2000/math/commit/37714ff7) suggested checking the actual divisibility of the witness modulus before transferring its probabilistic cost to integers.
