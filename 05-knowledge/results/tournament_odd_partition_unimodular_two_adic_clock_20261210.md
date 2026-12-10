# Odd-partition clocks without factorial loss: a 2-adic transport dictionary

December 10, 2026. The [odd-partition decoder](tournament_odd_partition_position_clock_redei_berge_decoder_20261210.md) uses block-path reports \(B_\mu\) and a triangular matrix \(C\) with factorial pivots. The pivots can be removed **integrally**, by quotienting identical block lengths before the phase read. This exposes an exact \(2\)-adic filtration of the odd-cycle packings.

Write \(D_\mu=\prod_d m_d(\mu)!\), \(b_\mu=B_\mu/D_\mu\), and \(r(\lambda)\) for the number of nontrivial parts of the odd partition \(\lambda\). If \(P_\lambda\) counts the corresponding directed odd-cycle packings, the [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569) gives \(a_\lambda=2^{r(\lambda)}P_\lambda\). Then
\[
 b=U a,\qquad U=D^{-1}C\in\operatorname{GL}_{p_{\rm odd}(n)}(\mathbb Z).
\]
Indeed \(C_{\mu,\lambda}\) counts assignments of the indexed \(\lambda\)-parts to bins with positive prescribed totals \(\mu_i\). Permuting bins of the same total acts freely: their assigned sets are nonempty and disjoint. Hence \(D_\mu\) divides *every* coefficient in row \(\mu\), not just the diagonal. The quotient retains diagonal one, and the strictly triangular remainder is nilpotent, so its inverse is integral. In the unnormalized linear dictionary, \(C\mathbb Z^{p_{\rm odd}(n)}=D\mathbb Z^{p_{\rm odd}(n)}\): the factorial row divisibilities are the only lattice constraints on arbitrary integral power-sum input, before imposing the tournament packing factors.

Consequently, for all \(k\ge1\) and tournaments \(T,T'\) of the same order,
\[
 b(T)\equiv b(T')\pmod{2^k}
 \quad\Longleftrightarrow\quad
 P_\lambda(T)\equiv P_\lambda(T')
       \pmod{2^{\max(k-r(\lambda),0)}}\quad\text{for every odd }\lambda .
\]
This gives a precise selective-information rule: mod 4 one reads the parity of the single-odd-cycle counts of each length, with all two-cycle packings still invisible; mod 8 one reads those single counts mod 4 and the two-cycle counts mod 2; the rule continues without factorial degradation at every depth. Mod 2, every normalized report is independent of the tournament. At order six the known \(4(p_5p_1-p_3^2)\) collision first becomes visible mod 8, with normalized marked differences \(+4\) and \(-4\) in the \((5,1)\) and \((3,3)\) rows.

## Read the normalized reports directly at a split prime over 2

Order vertices by their labels. In each set of equal-length blocks, keep only the orderings for which the first vertices of those blocks are in increasing order. Each block-permutation orbit has one such ordering, because those first labels are distinct. The top harmonic of the resulting masked clock report is \(b_\mu\) itself; there is no subsequent factorial division. The mask needs only the latest first label of each repeated length: check it at the next start of that length. If a spectral realization is wanted, include those finite registers in the position clock, complementing each clock transition by its adjoint. The shortest walk between the extreme time ports can only advance the clock, so its top full-support coefficient implements exactly the mask. Sum over admissible final memory states. This is an existence of a finite marked-channel construction, not a complexity bound.

For a genuinely binary readout use \(\mathcal O=\mathbb Z[(1+\sqrt{-7})/2]\) and
\[
 \omega=(1+\sqrt{-7})/2,\quad
 \bar\omega=(1-\sqrt{-7})/2,\qquad \omega\bar\omega=2,\quad \omega+\bar\omega=1.
\]
Here \((\omega)\) and \((\bar\omega)\) are distinct coprime norm-two ideals. The marked phase report is a Laurent polynomial in \(z\) with exponents \(m,m-2,\dots,-m\), where \(m\) is the number of nonneutral joins. At the single unit phase \(z=(\bar\omega/\omega)^r\), multiply by \(2^{rm}\) and reduce modulo \(\omega^{2r}\). All but the top exponent vanish; divide by the unit \(\bar\omega^{2rm}\) to read \(b_\mu\bmod 2^{2r}\). For the natural integer reduction the kernel is exactly \((2^{2r})\), by coprimeness and conjugation; both quotient rings have \(2^{2r}\) elements, so this is an ordinary binary residue. The same phase works for every odd-partition clock at a fixed desired precision, even though their values of \(m\) differ. Taking \(2r\ge k\) and applying \(U^{-1}\) produces exactly the selective packing readout above.

The role of the second orientation is literal here: the two conjugate norm-two ideals distinguish opposite extreme harmonics. Working over Gaussian integers would ramify 2 and merge those registers; a split binary prime preserves them.
