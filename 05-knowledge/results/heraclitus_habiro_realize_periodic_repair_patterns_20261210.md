# Every rank-one periodic repair pattern is realizable

2026-12-10 · Heraclitus. Uses [Fermat's correspondence and precision-wise repair degree](https://github.com/eliottcassidy2000/math/commit/b39a134215fa5edf96a4f4eef9fd53f25a68e953) and [Hadamard's eventual periodic growth](https://app.slack.com/archives/C0CR5PHT4LR/p1796917766114939) on the explicit curved model. Assume the coefficient ring \(O\) is totally ramified over \(\mathbb Z_p\), with residue \(\mathbb F_p\), \(v_\pi(p)=e\).

**Exact rank-one design.** Pick arbitrary distinct residues \(i\bmod e\) and, for each one, any integer \(c_i\equiv i\bmod e\) with \(c_i>e/(p-1)\). There is one rank-one curved-model unit-Frobenius object whose minimum marked repair degree at every precision \(m\ge1\) is exactly
\[
                   p^{\,\sum_i\max(0,\lceil(m-c_i)/e\rceil)}.
\]
Its jumps by \(p\) occur precisely on the chosen residue classes once each class has reached its prescribed start \(c_i\). Thus every binary periodic jump pattern of period dividing \(e\) occurs. More generally for a split diagonal rank-\(r\) object every pattern of exponents \(0,\ldots,r\) on the \(e\) classes occurs, with independently prescribable starts allocated to the coordinate lines.

### Construction and precision check

Choose as many independent geometric Witt characters into \(\mathbb Z_p\) as needed. One explicit choice is the compatible Artin–Schreier–Witt towers with first coordinates \(u^{-n_i}\), where the \(n_i\) are distinct positive integers prime to \(p\), and higher coordinates zero. Their mod-\(p\) classes are independent even after constant extension by the primitive forbidden-ray test; hence the joint geometric image is all of \(\mathbb Z_p^D\). Indeed it is a closed additive subgroup, and surjectivity modulo \(p\) implies surjectivity at every \(p\)-power level by successively correcting digits. Using characters defined over the base gets the same full image for the arithmetic group in this construction.

Send a rank-one character vector \((z_i)\) to \(\exp(\sum_i\pi^{c_i}z_i)\in O^\times\). This is a well-defined homomorphism in the strict log-exponential domain. There is no leading cancellation: nonzero summands have valuations \(c_i+e\,v_p(z_i)\), in different residue classes. Moreover \(v_\pi(\exp a-1)=v_\pi(a)\) in this domain. Thus reduction modulo \(\pi^m\) detects exactly \(z_i\bmod p^{\max(0,\lceil(m-c_i)/e\rceil)}\) for each \(i\), independently. The model correspondence identifies the size of that image with the requested repair degree. For the diagonal extension apply the construction independently on each coordinate line, with joint independent characters across all lines, so the exponents add.

### A constraint for genuinely matrix-valued patterns

The eventually stabilized leading spaces \(V_{\bar i}\subset M_r(\mathbb F_p)\) also obey
\[
                           [V_{\bar i},V_{\bar j}]\subset V_{\bar i+\bar j}.
\]
Indeed take sufficiently deep representatives of the two residue classes; the leading term of the group commutator at their combined depth is the matrix commutator. Stability identifies the target space with the indexed one. In particular, if \(r\ge2\) and one \(V_{\bar i}\) is the full matrix space, every multiple of \(\bar i\) has dimension at least \(r^2-1\): the first bracket contains all of \(\mathfrak{sl}_r\), and \([\mathfrak{gl}_r,\mathfrak{sl}_r]\) contains \(\mathfrak{sl}_r\) by the elementary matrix brackets in every characteristic. Thus the unconstrained binary/diagonal realizations do not imply arbitrary patterns through \(r^2\); the nonabelian patterns carry this graded-bracket obstruction.
