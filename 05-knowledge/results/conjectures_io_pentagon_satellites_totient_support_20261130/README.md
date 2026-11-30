# Conjectures.io shortlist: a stronger pentagon absorption lemma and a totient support obstruction

November 30, 2026. Target pages checked in the [Conjectures.io catalog](https://conjectures.io/problems). These are restricted results, not resolutions or Lean submissions. This extends the [previous catalog pass](../conjectures_io_overnight_index_20261129/README.md).


**Later extension:** [Binary cut certificates and the first Fano obstruction](../erdos23_binary_cut_fano_certificates_20261130/README.md) handle a different class by fractional cut covers and give an explicit off-palette budget. See its cross-session atlas for square-sum applications.

## First choice: Erdős 23, absorb many sparsely connected satellites

[Target](https://conjectures.io/problems/erdos23-erdos-23): make every triangle-free graph on \(N=5n\) vertices bipartite with at most \(N^2/25\) edge deletions.

**Corrected and strengthened theorem.** Suppose five disjoint cyclic core classes have size at least \(a>2\Delta\) and each core vertex misses at most \(\Delta\) neighbors in each adjacent class. Let \(D\) be the maximum degree induced on satellites (all noncore vertices). The desired cut exists if
\[
  \frac{17D}{a}+\frac{59\Delta}{2(a-\Delta)}\le4,
\]
with no bound on the number of satellites. For equal augmented type sizes the bound improves further. See the [full proof and exact replay](SHARED_CLASSES.md): an optimal probability floor of \(4/25\) for the five cuts pays for incompatible contacts class by class. It replaces the earlier proof's incorrect weak-satellite inference; the old numerical range still follows. There is also a local flow test that does not cap compatible satellite degrees.

For the original \(a=20,\Delta=1,D=0\) example, mark one vertex per class, delete the five links between consecutive marks, and add 1,000 independent satellites adjacent to all five marks. The criterion applies. The example is triangle-free but not pentagon-homomorphic. The replay in the strengthened note includes two further examples at \(a=100,\Delta=1,D=21,30\).

For a quantitative Petersen stability bound, a necessary block concentration for a counterexample, and tests of the squared-detour inequality, see the [cross-session Erdős 23 results](../erdos23_session_synthesis_20261130/README.md).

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

- [Erdős 44](https://conjectures.io/problems/erdos44-erdos-44?mode=counterexample): **the full coefficient holds for prefixes of at most two anchors.** In a [Singer perfect difference set](https://doi.org/10.1090/S0002-9947-1938-1501951-4) in the cyclic group of order \(M=q^2+q+1>N\), the nonzero difference of the anchors picks an ordered pair. Translate that pair to the anchors and take integer representatives in \([1,M]\). The modular Sidon property implies the integer Sidon property. Delete any other points at most \(N\); the resulting set has size \(q+1-O(N)\sim\sqrt M\) as prime powers \(q\) tend to infinity. For one anchor translate any one point there, and for zero anchors no translation is needed. For three anchors the two prescribed differences must be realized from a common point; a perfect difference set only guarantees their separate realizations. The [integer Sidon-prefix proof](../conjectures_io_moment_curve_sidon_bottlenecks_20261129/README.md) retains its \(1/\sqrt2\) guarantee for general fixed prefixes.
- [Erdős 11](https://conjectures.io/problems/erdos11-erdos-11?mode=counterexample) is less attractive for the next session: the [exact density reduction](../erdos11_exact_density_square_phase_refinement_20261129/README.md) already bounds a rare event without controlling the individual covering witness. Better decimal density bounds do not eliminate the last exceptional exponent patterns.

Run node verify.js for the 1,100-vertex pentagon example, the admissible cut count and checks of the support inequality for all preimages up to one million. The inequalities above are proofs, not extrapolations from the replay.
