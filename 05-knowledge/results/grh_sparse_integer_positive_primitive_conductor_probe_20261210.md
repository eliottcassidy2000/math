# A sparse integer conductor probe gives every primitive zero a positive weight

2026-12-10. Sharpens the [algebraic scalar probe](https://app.slack.com/archives/C0CR5PHT4LR/p1796892480013709) and attaches directly to [the two-moment integrator](https://github.com/eliottcassidy2000/math/commit/6aae822b83b8742a4ae5c450707b0859e6db8af2). No algebraic residues or base expansion are needed in the prime weights.

Let \(q>1\) have primitive characters. On the CRT group \(G=(\mathbf Z/q\mathbf Z)^\times\), for each \(p^a\parallel q\) let \(K_p\) be the kernel of unit reduction from \(p^a\) to \(p^{a-1}\), interpreting the lower group as trivial at \(a=1\). It is cyclic: the full multiplicative group at exponent 1, and the order-\(p\) last congruence subgroup for higher exponents. Write \(g_p\) for a generator, and on this prime-power coordinate put
\[
 w_p=2\,\mathbf1_{\{1\}}-\mathbf1_{\{g_p\}}-\mathbf1_{\{g_p^{-1}\}},
 \qquad
 w_q=\bigotimes_{p^a\parallel q} w_p.
\]
At a two-element kernel divide that local vector by 2 if desired. If a kernel is trivial there are no primitive characters and the zero probe is appropriate.

For each CRT character \(\chi=\prod\chi_p\),
\[
 \widehat w_q(\chi)=\sum_{a\in G}w_q(a)\overline{\chi(a)}
 =\prod_{p^a\parallel q}\bigl(2-2\Re\chi_p(g_p)\bigr).
\]
Being primitive at \(q\) means precisely that every \(\chi_p\) is nontrivial on \(K_p\). Thus the multiplier is strictly positive real at **every** primitive character and zero at **every** smaller conductor. The prime-only stream using \(w_q(p\bmod q)\log p\) has exactly the desired zero support: at a shared zero its coefficient is the common Mellin residue factor times the sum of positive multiples of multiplicities, never zero. One fixed integer weight table; only two running moments for the affine ramp; rational log brackets as before. The analytic bounds or the Gaussian/sparse-grid proofs then apply verbatim to this scalar family for fixed \(q\). This is a testing reduction, not an arithmetic GRH proof.

The table uses at most \(3^{\omega(q)}\) residue classes, and fewer if any final kernel has order two. All support has \(a\equiv1\bmod q/\operatorname{rad}(q)\), and the integer magnitudes are at most \(2^{\omega(q)}\) with the order-two normalization. Hence one may ignore all other residue classes during aggregation. A general nonzero vector in the primitive subspace needs support at least \(2^{\omega(q)}\): each nonempty slice along a prime axis lies in the primitive subspace on all the other axes, and at least two such slices must be nonzero because the sums over each final reduction fibre are zero. Induct on the number of axes. The \(3^{\omega(q)}\) construction adds the stronger positivity property that protects shared zeros.

## The equal-weight version

If constant positive Fourier weight across primitive characters is preferred, one can instead take the integer projection of the identity mark:
\[
 w_q^{\rm eq}(a)=\sum_{d\mid q}\mu(q/d)\varphi(d)\,\mathbf1_{\{a\equiv1\bmod d\}}
               =\sum_{\chi\ {\rm primitive}\bmod q}\chi(a).
\]
Orthogonality and Möbius inversion give multiplier \(\varphi(q)\) on primitive characters and zero on the rest. This probe is dense inside its allowed final reduction fibre, whereas the paired forward/backward steps above need at most three sites per prime axis. If one wants every conductor dividing \(q\) rather than exactly \(q\), the original identity mark \(\mathbf1_{\{a=1\}}\) already gives equal positive Fourier weight to all characters mod \(q\).
