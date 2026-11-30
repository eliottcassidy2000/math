# Conjectures.io shortlist: a stronger pentagon absorption lemma and a totient support obstruction

November 30, 2026. Target pages checked in the [Conjectures.io catalog](https://conjectures.io/problems). These are restricted results, not resolutions or Lean submissions. This extends the [previous catalog pass](../conjectures_io_overnight_index_20261129/README.md).

## First choice: Erdős 23, absorb many sparsely connected satellites

[Target](https://conjectures.io/problems/erdos23-erdos-23): make every triangle-free graph on \(N=5n\) vertices bipartite with at most \(N^2/25\) edge deletions.

**Theorem.** Suppose there are five disjoint core classes \(V_i\), cyclically indexed, of size at least \(a>0\). Each core vertex misses at most \(\Delta\) neighbors in each adjacent class. Let \(D\) bound the maximum degree in the graph induced on the satellites (all noncore vertices). If
\[
 15D\le a,\qquad 15D+39\Delta\le2a,
\]
the desired cut exists, with **no bound on the number of satellites**. In particular for independent satellites it suffices that \(39\Delta\le2a\). This uses actual contact counts, and does not assume the graph maps to a pentagon.

**Proof.** The inequalities imply \(a>2\Delta\), so core vertices of incompatible types (same or at distance two around the five types) cannot be adjacent: they already share a common neighbor in a core class. For a satellite \(x\), declare a core class heavy when \(x\) has more than \(\Delta\) neighbors in it. Consecutive classes cannot both be heavy (a neighbor in the first cuts out at most \(\Delta\) vertices in the second), so the heavy classes belong to the two neighbors of some type. Give \(x\) such a type. In each of the three incompatible core classes, \(x\) has at most \(\Delta\) neighbors.

Separate two levels of defects:

* A satellite is **weak** if it sees at most \(\Delta\) vertices in either adjacent class. Only weak satellites can have incompatible core contacts: otherwise a core neighbor incompatible with its type would share a neighbor with it in one adjacent class. A weak satellite is missing at least \(a-\Delta\) intended core edges.
* A satellite is **below majority** if in either adjacent class its neighbor set is at most half that class. It is then missing at least \(a/2\) intended core edges. Every incompatible satellite–satellite edge has a below-majority endpoint, because two strict majorities in a shared class intersect. Charge such an edge to one such endpoint. Each receives at most \(D\) charges. Every weak vertex is below majority.

Compare with the full pentagon blow-up of the assigned type sizes, **including all satellites** in those sizes. The [five-cut lemma](../conjectures_io_rational_charts_pentagon_cuts_20261129/README.md) supplies a distribution with expected uncut count at most \(N^2/25\) and every omitted-pair probability at least \(2/15\). Each missing intended edge saves at least \(2/15\). Same-type incompatible edges cost 1, while distance-two edges cost at most \(11/15\) (either of two omitted pairs on the shorter path cuts them). Hence each weak vertex costs at most \(37\Delta/15+D\) and saves at least \(2(a-\Delta)/15\). Each other below-majority vertex costs at most \(D\) and saves at least \(a/15\). The hypotheses compare the two costs to their savings; the charged missing edges are distinct. Thus one of the five cuts works.

**New range.** The previous [defective-core bound](../conjectures_io_defective_pentagon_absorption_20261129/README.md) was \(15s+37\Delta\le a\) for \(s\) satellites. At \(a=20,\Delta=1\), take one special vertex per core class, delete the five links between consecutive special vertices, and add 1,000 independent satellites each joined to the five special vertices. The new criterion applies, and the earlier one does not. The graph is triangle-free and not pentagon-homomorphic: a nonspecial core transversal fixes the five types up to symmetry, two adjacency tests force every special vertex's type, and a satellite sees all five types. The example has 1,100 vertices, so the catalog divisibility requirement holds.

One sensible next step: optimize the assignment of the heavy classes and evaluate the incompatible edges with endpoint-specific missing-edge allowances, instead of replacing the actual outside subgraph by its maximum degree. The proof already gives the test: sum the missing intended edges, weighted by the five-cut probabilities, and compare with the incompatible costs. No theorem is claimed for arbitrary triangle-free graphs lacking a near-complete pentagon.

## Second choice: Erdős 51, a restriction independent of the 2-adic budget

[Target](https://conjectures.io/problems/erdos51-erdos-51): are the ratios of the least preimage \(n_a\) to its totient \(a\) unbounded? The earlier [small 2-adic layers](../conjectures_io_totient_inverse_low_valuation_20261129/README.md) bounded these ratios with \(v_2(a)\) fixed. The following gives another restriction even when \(v_2(a)\) grows without bound.

**Theorem.** If \(a=\varphi(n)\), let \(u\) be its odd part and \(R=u/\varphi(u)\), with \(R=1\) when \(u=1\). Then *every* preimage satisfies
\[
       \frac{n}{a}\ \le\ 4\exp(R-1).
\]
In particular, fixed \(\omega(u)\) forces a uniform bound even as the odd exponents and \(v_2(a)\) vary. Any positive answer must choose \(u\)'s with \(R\to\infty\), not only an arbitrarily large number of prime-power exponents. Equivalently, the sum of \(1/q\) over odd primes \(q\mid a\) must tend to infinity; the difference from \(\log R\) is bounded by the absolutely convergent sum of \(O(q^{-2})\).

**Proof.** Let \(S\) be the odd prime support of \(a\). For any odd prime \(p\mid n\), \(p-1\mid a\). Write \(p-1=2^k d\) with \(k\ge1\) and \(d\) odd and \(S\)-smooth. The contribution of \(p\) to \(n/a\) is \(1+1/(p-1)\). If \(d=1\), prime \(2^k+1\) requires \(k\) to be a power of two, by factoring \(X^m+1\) for odd \(m>1\). The product over these primes is at most 2: the full product of the potential factors \(1+2^{-2^j}\) telescopes by the binary doubling identity. The prime 2 itself contributes at most 2. If \(d>1\), bound the log product by the sum over **all** pairs \((k,d)\), ignoring primality:
\[
 \sum_{k\ge1}2^{-k}\sum_{\substack{d>1\\d\ S\text{-smooth}}}d^{-1}
 =\prod_{q\in S}(1-1/q)^{-1}-1=R-1 .
\]
This proves the bound. For example, if the only possible odd prime factor of \(a\) is 3, all preimages have \(n/a\le4\sqrt e\), uniformly in both exponents. If every odd prime factor is at least \(P\) and there are at most \(k\) of them, replace \(R\) by \((1-1/P)^{-k}\). Together with the old valuation restriction, this rules out growing either budget alone. It does not show how to force all alternative preimages to have a large ratio; see [Ford's totient work](https://arxiv.org/abs/1104.3264) for broader inverse-fiber context.

## Watchlist

- [Erdős 44](https://conjectures.io/problems/erdos44-erdos-44?mode=counterexample) is a third credible target: the [integer Sidon-prefix proof](../conjectures_io_moment_curve_sidon_bottlenecks_20261129/README.md) gives asymptotic \(1/\sqrt 2\) of the target. The next distinct obstacle is the three-new/one-old collision \(b_1+b_2=b_3+a\), not the two-new/two-old collision already controlled by the finite-field separation.
- [Erdős 11](https://conjectures.io/problems/erdos11-erdos-11?mode=counterexample) is less attractive for the next session: the [exact density reduction](../erdos11_exact_density_square_phase_refinement_20261129/README.md) already bounds a rare event without controlling the individual covering witness. Better decimal density bounds do not eliminate the last exceptional exponent patterns.

Run node verify.js for the 1,100-vertex pentagon example, the admissible cut count and checks of the support inequality for all preimages up to one million. The inequalities above are proofs, not extrapolations from the replay.
