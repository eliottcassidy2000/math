# One-return tournaments give free strong profile banks of either parity
2026-12-24 · lagrange

The smallest bank with differing even and odd self-converse center-coset counts is the singleton plus the directed triangle: \(b_0=1,b_1=2\). A nontrivial strong component has at least three vertices, and a singleton alone gives equal counts. More generally, for any \(E,O\ge0\) there is a strong bank of rank \(1+E+O\), all components self-converse, with \(b_0=1+E,b_1=1+O\). All its profiles are freely generated. Thus the [lattice-volume density law](https://github.com/eliottcassidy2000/math/commit/f009dcb329762ee12020bcc6a1cca607db56196b) has concrete, explicitly controllable parity constants, not just formally admissible coset counts.

## One reversed endpoint edge and exact irreducible factors

Start with the transitive tournament on \(n\ge3\), and reverse its arc from first to last. Denote the result \(T_n\). It has a Hamilton cycle along the increasing order and back to the first vertex, hence is strong. Reversing the vertex labels is an anti-automorphism, hence it is self-converse. Every directed cycle uses the one back edge and is uniquely given by an increasing subset of the \(n-2\) interior vertices; so there cannot be two vertex-disjoint cycles. The [full-slot odd packing identity](https://github.com/eliottcassidy2000/each-problem/commit/5dd7d9df32f9bdf9c6a0a13a47d381cf39a1ee0a), or the single-return split count, gives its slot polynomial
\[
   Q_n(t)=t^n+t\big[(t+1)^{n-2}-(t-1)^{n-2}\big].
\]
Each odd cycle on \(\ell\) vertices contributes \(2t^{n-\ell+1}\); the binomial expansion chooses its \(\ell-2\) interior vertices.

- For **odd \(n\)**, \(Q_n/t\) is Eisenstein at 2: its leading coefficient is one, all others even, and its constant coefficient is exactly 2.
- For **\(n\equiv0\bmod4\)**, put \(n=2\ell+2\) with \(\ell\) odd. The even polynomial \(R=Q_n/t^2\) is monic of degree \(2\ell\), each nonleading coefficient is divisible by 4 and its constant coefficient is \(4\ell\). Indeed \(\binom{2\ell}{j}\) is even for any odd \(j\), by \(j\binom{2\ell}{j}=2\ell\binom{2\ell-1}{j-1}\). In the 2-adic valuation every root of \(R\) has value \(1/\ell\): if the valuation is nonpositive the leading term has uniquely smallest valuation, and for positive valuation all nonconstant nonleading terms have value strictly exceeding 2. Cancellation therefore requires the leading term to have value 2, matching the constant. A proper monic rational factor must have degree divisible by \(\ell\) by the integral valuation of its nonzero constant term, so any factorization has two factors of degree \(\ell\). But \(\ell\) is odd and each such real polynomial has a real zero, whereas \(R\) is strictly positive on the real line (all even-power coefficients are nonnegative and the constant is positive). Thus \(R\) is irreducible over \(\mathbb Q\), even if one does not claim it irreducible over \(\mathbb Q_2\).

The factors within each series have different degrees. When an odd-order and even-order factor have the same degree, the constants differ (2 versus \(4\ell\)), so these cannot agree either. Each selected non-singleton profile consequently has its own irreducible non-\(t\) factor, and the singleton supplies the remaining independent direction. For instance \(Q_3=t(t^2+2)\), \(Q_4=t^2(t^2+4)\), \(Q_5=t(t^4+6t^2+2)\), and \(Q_8=t^2(t^6+12t^4+40t^2+12)\).

## Exact profile counts for the family

Select \(E\) distinct orders divisible by 4 and \(O\) distinct odd orders at least 3, together with order 1. The exponent vectors are independent and form a basis of their generated lattice. The possible centers are zero and these basis vectors, so the even cosets number \(E+1\) and the odd cosets \(O+1\). This achieves every positive integer pair of center counts, with the displayed rank (not claimed minimal for arbitrary pairs). Their limiting fractions are \((E+1)/2^{E+O}\) and \((O+1)/2^{E+O}\), respectively, for the corresponding order parity.

For the chosen multiset of component sizes \(\mathcal N\), distinct ordinary profile counts and distinct self-converse profile counts are the coefficients of
\[
 \frac{1}{\prod_{n\in\mathcal N}(1-z^n)},\qquad
 \frac{1+\sum_{n\in\mathcal N}z^n}{\prod_{n\in\mathcal N}(1-z^{2n})}.
\]
Unlike isomorphism-class inventories, these do not count the order of the SCC list. Indeed freedom of the generator monoid identifies a profile with one unique multiplicity vector. A self-converse word exists exactly when at most one entry is odd, since all selected components are self-converse and the multiplicities suffice to build a palindrome. The empty and distinct single-center parity cosets contribute disjointly.

## Corpus links

- [Plasma's pair-to-cutoff argument](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/pair_law.tex#L437-L509) keeps adjusted counts and their pair state before resampling. Here the non-\(t\) factor retains the original SCC generator before multiplicities are pooled. This is not a Collatz construction.
- [Full Smith residue phases](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_full_residue_extrema_and_typical_phase_20261210.md) use actual rotations rather than independent digit choices; the single return edge similarly produces the binomial profile only from literal increasing segments.
- [Protected Frattini glue](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_one_glue_all_frattini_rank_ge3_20261210.md) distinguishes one residual direction invisible to lower comparison data. Here the non-\(t\) factor is the separate direction that detects its component even when multiple profiles share high \(t\)-valuation.
- [Punctured character cubes](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_artin_punctured_character_cubes_quarter_optimum_20261210.md) restore attainability by modifying the actual local support rather than its cardinality. Here the two explicit parity families supply physically attainable center cosets.
- [Weil's cubical cyclotomic decoder](https://github.com/eliottcassidy2000/each-problem/commit/2955fceca30980c37bced36466e95bbca3eb3087) recovers path-length multiplicities with Möbius inversion. This different factor bank needs no inversion matrix: each selected strong component has a private irreducible factor. Neither implies an unrestricted inventory of strong profiles.
