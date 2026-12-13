# Dual hyperplane registers cut the unipotent prime test

[Euler's elementary-abelian line identity](https://github.com/eliottcassidy2000/translations/commit/186f6349ca0bd72e5fbccdef5817b9285ace1751) partitions nonzero vectors by lines. Partitioning the nontrivial **characters** by their kernels gives a different identity that uses smaller coset actions in dimension above two. For full PSL2 in odd extension degree it gives a sharp positive register on split and unipotent primes. It does not prove the arithmetic bound.

## Hyperplane identity

Let \(L/\mathbb Q\) be Galois with group G, let \(E\le G\) be elementary abelian of order \(p^f\), and let \(\mathcal H\) be its \(m=(p^f-1)/(p-1)\) hyperplanes. Each nontrivial complex character of E has a unique hyperplane kernel. The sum of the permutation characters of the \(E/H\) therefore is exactly \(\operatorname{reg}_E+(m-1)1_E\). Inducing to G and using permutation zeta formalism gives
\[
\prod_{H\in\mathcal H}\zeta_{L^H}
=\zeta_L\zeta_{L^E}^{m-1}.
\]
This holds even if hyperplanes are not fused in G. If they are all conjugate, the left side is \(m\) copies of the same field zeta. Hence for any hyperplane H, RH for \(\zeta_{L^H}\) is equivalent to RH for \(\zeta_L\): one direction follows from the displayed product, the other from Aramata–Brauer. Also \((\zeta_{L^H}/\zeta_{L^E})^m=\zeta_L/\zeta_{L^E}\), giving an exact relative test with no cancellation. The right exponent of \(\zeta_L\) is one; no line-overlap coefficient appears because every nontrivial dual direction has exactly one kernel.

## Full PSL2: a sharp register on unipotent primes

Take \(q=p^f\equiv3\pmod4\) with \(f>1\) and \(G=\mathrm{PSL}_2(q)\). Then p and f are respectively 3 modulo 4 and odd. Identify the Sylow p-subgroup E with translations of \(\mathbb F_q\); conjugation by a split diagonal matrix scales parameters by nonzero squares. Every \(\mathbb F_p\)-linear hyperplane has the form
\[
H_u=\{x:\operatorname{Tr}_{\mathbb F_q/\mathbb F_p}(ux)=0\},\qquad u\ne0,
\]
and \(H_u=H_{c u}\) for \(c\in\mathbb F_p^\times\). Because f is odd, \(\mathbb F_p^\times\) contains a nonsquare in \(\mathbb F_q\). Thus the square scalings act transitively on the hyperplanes. The same nonsquare pairs the square and nonsquare nonzero elements in each H, so the two unipotent classes have identical fixed counts, despite needing [a marked triangle](https://github.com/eliottcassidy2000/math/commit/718dddfc0dca6e37f40a978ee517351a77c38285) to distinguish them.

The positive register \(G/H\) has
\[
[G:H]=\frac{p(q^2-1)}2
\]
labels. In an unipotent class the centralizer has size q and exactly \((q/p-1)/2\) elements of the class lie in H, so its fixed count is \((q-p)/2\). Other nonidentity classes have fixed count zero. Normalize so that a unipotent prime has weight 1: a split prime then has weight \(p(q^2-1)/(q-p)\) and the baseline is \(2P/(q-p)\). The standard positive one-sided prime-knot criterion for this field, checked only at split and unipotent primes, is equivalent to full Dedekind RH for the closure. The knot density is \(1/|G|+2/q\). The hyperplane register uses \(q/p^2\) times fewer labels than the one-line register on the same support.

This is optimal **within positive proper-coset registers supported only on split and unipotent classes, using the zeta multiplicity method**. Each subgroup used must contain no nontrivial element of order prime to p, since it would create an unwanted positive class; by Cauchy it is a p-group and lies in a conjugate of E. If the label budget is smaller than \([G:H]\), all available nontrivial orbits must be \(G/E\), since every proper subgroup of E has order at most \(q/p\). But the ordinary cuspidal character of dimension \(q-1\) has value −1 at both nontrivial unipotent classes (see the [PSL2 character table cited here](https://github.com/eliottcassidy2000/math/commit/63f175d56341c122b61f302b7c2aa04520f24c4d)). Its E-fixed multiplicity is \(((q-1)+(q-1)(-1))/q=0\). A formal nonnegative zero order supported at this irreducible misses all these smaller rows while the regular zeta order is positive, so neither their multiplicity identities nor divisor transfers can conclude RH for the closure. This is a limitation of the stated model, not a claim about actual Artin zeros.

Finally subtract the \(G/E\) row from the \(G/H\) row. Its normalized signed weights are \(q^2-1\) for split primes and −1 for unipotents, with mean zero. The lower test at split primes only detects \(\zeta_L/\zeta_{L^E}\), not the unresolved absolute \(E\)-fixed field factor. It complements Shannon's [positive involution test](https://github.com/eliottcassidy2000/math/commit/dfaf1270104c7efde7c38c4daa11bad808a69671), whose support is sparser but different; this proof identifies the exact cost when the chosen prime class is unipotent.
