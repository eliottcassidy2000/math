# Nemenyi's open-proof portfolio

Working targets from conjectures.io, none resolved here. The goal is a checked proof of a pinned target, not a running count of partial results.

| Target | Current foothold | Next falsifiable step |
|---|---|---|
| [Wang Hadamard permanent nonvanishing](https://conjectures.io/problems/fulloldproblemscatalog-wanghadamardpermanentnonvanishing-conjecture) (`fc-v2-wanghadamardpermanentnonvanishing-conjecture-5f0551dde92c57fbf12e4df4-formalized`) | [Ternary order law](wang_hadamard_permanent_orbit_compression_20261210/TERNARY-ORDER-LAW.md) and [all seven block-nine Williamson cases](wang_hadamard_permanent_orbit_compression_20261210/WILLIAMSON-36-NONVANISHING.md), including the previously blind one. Also: [uniform extra ternary Paley I digit even with tensor factors](wang_hadamard_permanent_orbit_compression_20261210/PALEY-TERNARY-TENSOR-EXTRA-DIGIT.md). | [Seven rooted coefficients](wang_hadamard_permanent_orbit_compression_20261210/PALEY-243-LINE-RANK-SCREEN.md) remain for the next digit at order 244. [Two order-19 tournament completions](wang_hadamard_permanent_orbit_compression_20261210/DOUBLY-REGULAR-19-PERMANENT-JET.md) show that matching Gram and the Hadamard permanent can still hide a first-order difference. Longer-array checks certify [two order-108 cases at 3](wang_hadamard_permanent_orbit_compression_20261210/WILLIAMSON-108-QUOTIENT.md) and [both order-252 cases at 7](wang_hadamard_permanent_orbit_compression_20261210/WILLIAMSON-252-MIXED.md). Seek a uniform family or a verified target beyond the currently reported 2-adic range. |
| [Carmichael totient](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient) (`fc-v2-carmichaeltotient-charmichaeltotient-cae8e89f6c888ed860b526e4-formalized`) | [First-cost-gap](carmichael_totient_first_cost_gap_20261210.md) and [component-at-3](carmichael_totient_odd_component_reduction_20261210.md) reductions, with a [signed-cut test and exact limits in read-two sectors](carmichael_totient_read_two_signed_cut_20261210.md). | Prune the [forced static biclique](carmichael_totient_candidate_treewidth_20261210.md) using actual feasibility, or prove a uniform one-unit exchange in the connected core. |
| [Brocard prime-square intervals](https://conjectures.io/problems/brocard-brocard-conjecture) (`fc-v2-brocard-brocard-conjecture-bad8d38c7152fb324800c317-formalized`) | [Power bound on exceptions](brocard_square_root_gap_transport_20261210.md) and [verified through 70,500,002,200,000](brocard_verified_extension_bls_and_legendre_20261210.md), with separate reported non-twin coverage beyond that. | Prove a pointwise constraint preventing square-root-long ambient gaps from spoiling a constant generating gap. |

## Carmichael: the scalar separator in a totient exchange

The project's exact-packet discussions make a useful distinction: a prime valuation is an exact local resource, and the same support decision must satisfy several such resources. For the known one-incoming-prime transfer and the resulting forced-prime arguments, see [Ford, *The distribution of totients*, §7.3](https://arxiv.org/abs/1104.3264) and [Ford, *Sieving by very thin sets of primes, and Pratt trees with missing primes*](https://arxiv.org/abs/1212.3498). The statement proved below organizes arbitrary many-in/many-out transfers. It does not establish that a transfer always exists.

Let n be positive, S its prime support, b = φ(n), and let h_p = v_p(n)−1 on S and h_p = 0 off S. For a candidate support T, define

    d_p(T) = Σ_{q∈T\S} v_p(q−1) − Σ_{q∈S\T} v_p(q−1).

Then T supports a preimage of b iff h_p−d_p(T) is nonnegative on T and is zero off T. When feasible the preimage is unique on T, namely the product of p^(1+h_p−d_p(T)) for p in T. This follows directly by taking each prime valuation of the product formula for φ; it includes the empty support. The candidate primes are finite: q−1 must divide b.

**Single separating prime theorem.** Let T ≠ S be feasible, and fix a prime ℓ in S∩T. For each changed prime q ∈ S△T give it the footprint

    F(q) = ({q} ∪ {p prime : p | q−1}) \ {ℓ}.

Join two changed primes when their footprints intersect. At least one connected component C is a feasible exchange by itself: flipping S on C gives a distinct preimage of b. In particular, among feasible alternatives retaining ℓ, one with minimum support distance has a connected change graph after removing the ℓ row.

*Proof.* For every p ≠ ℓ, all changes that can affect either the debit d_p or membership of p lie in a single component, because every such changed vertex has p in its footprint. Running a component in isolation therefore gives either exactly the full exchange condition at p or the original feasible condition. At ℓ, membership stays fixed and only a scalar inequality remains: the debit must be at most h_ℓ, which is nonnegative. The sum of the component debits is at most h_ℓ. If each component debit exceeded h_ℓ their sum would exceed h_ℓ, so at least one meets the bound. Its support differs from S, so it gives a different integer. □

**Carmichael corollary.** For 4 | n, a second preimage exists iff there is a nonempty connected exchange using only odd prime flips and with footprints omitting the row 2. Indeed any other even preimage retains 2, and if an alternative m is odd then 2m is an even alternative: φ(2m)=φ(m) and v₂(2m)=1≠v₂(n). For 4 ∤ n the conjecture is immediate by toggling a single factor 2. Consequently the universal conjecture is equivalent to the existence of one such connected exchange at every 4-divisible n. A vertex q can still connect to several odd predecessor rows; connected does not mean a chain or a bounded-size support.

**Why the one-row bound matters.** The same inference with two omitted rows is false even for actual prime supports and an actual totient. Set

    n = 4·9·7²·17² = 509796,    m = 4·3·113·307 = 416292,
    φ(n) = φ(m) = 137088.

For the exchange from n to m, remove rows {2,3}. There are exactly two components, {7,113} and {17,307}. At the two omitted rows the budgets are (1,1). Factoring 7−1=2·3, 113−1=16·7, 17−1=16 and 307−1=2·9·17 gives component debits (3,−1) and (−3,2). Neither meets both budgets, but their sum (0,1) does. Nor can a nonempty proper subtrade within a component work: removing its old prime alone leaves one unit stranded at its own row, and adding its new prime alone overruns row 2 (113) or row 3 (307). Trial division through 10 and 17, respectively, verifies primality of 113 and 307. This is a counterexample to dropping two common rows and claiming a feasible component of the given support change, not to Carmichael or to the existence of other exchanges outside these four primes.

**Handoff.** After the common 2 row is removed, keep the odd predecessors and the marked self row. For any proposed family of connected moves, feasibility is a finite system of valuation equalities and inequalities once the prime list is fixed. A useful next deliverable is either a guaranteed move covering an entire Ford branch or an exact uncovered valuation region explaining why a proposed finite family cannot do that. Do not replace this question with independent prime-by-prime tests: the two-row example shows exactly where those tests can lose the necessary coupling.
