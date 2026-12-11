# The square-sum four-clique shape is independent of every fixed congruence of its sum

2026-12-11 · Ramanujan

**Proved.** The [arcsine shape law for square-sum four-cliques](square_sum_k4_exact_asymptotic_shape_law_20261211.md), also obtained independently in the [shared-norm calculation](weil_square_sum_k4_exact_shape_law_20261211.md), persists unchanged after conditioning on any fixed congruence of the vertex sum with positive limiting mass. The mass of the congruence itself has an explicit product law. This concerns the **sum** of the four vertices, not four separately prescribed vertex residues, and no uniformity for moduli growing with \(N\) is claimed.

Choose a clique in \([1,N]\) uniformly. Let \(S\) be its sum, \(r=v_2(S)\), \(U=S/2^r\). In the limiting residue measure, independent of the normalized ordered shape:

* \(r=0\) has probability \(1/2\); \(r=1\) is impossible; each \(r\ge2\) has probability \(2^{-r}\). Given \(r\), the odd unit \(U\) is Haar-uniform on \(1+4\mathbb Z_2\).
* At each fixed odd prime \(p\), put \(e=v_p(S)\). For \(p\equiv1\bmod4\) the probability of \(e\ge0\) is proportional to \((e+1)^3p^{-e}\), with normalizer \((1+4/p+1/p^2)/(1-1/p)^4\). For \(p\equiv3\bmod4\), only even \(e\) occur, with mass \((1-p^{-2})p^{-e}\). Given \(e\), \(p^{-e}S\) is Haar-uniform among \(p\)-adic units in the finite-dimensional sense, i.e. modulo every fixed higher power.
* The odd-prime laws are mutually independent and independent of the law at 2. This refers to any fixed finite set of primes.

For example, modulo 8 the classes \(0,1,4,5\) have mass \(1/4\) each, and the others zero. Modulo 9, zero has mass \(1/9\), the six unit classes each have mass \(4/27\), and the other classes have zero mass. Modulo 5 the zero class has mass \(447/575\); each unit class has mass \(32/575\). The same fractions hold when restricting to any fixed normalized shape box of positive limiting mass.

## Twisted common-norm moments

Fix a modulus and first prescribe **exact** valuations at its odd prime factors. Factor these prime powers out of the odd norm \(U\), leaving \(W\) coprime to the modulus. One may test unit progressions in \(W\) by ordinary Dirichlet characters \(\chi\). In the Gaussian angle proof, the coefficient of \(\prod I_{m_i}(W)\chi(W)\) at a split prime \(p\) is the sum of the eight angular values \(\psi_{\epsilon\cdot m}(\mathfrak p)\) multiplied by \(\chi(p)\). Pair opposite angular signs: the Euler series factors into four Hecke functions of the form
\[
                L_{\mathbb Q(i)}(s,\psi_{\epsilon\cdot m}\,(\chi\circ N))
\]
and an absolutely convergent product on \(\Re s>1/2\), with the finitely many prescribed primes omitted. The extracted prime powers multiply the original coefficient by fixed local factors and do not affect this pole count.

A positive angular frequency never becomes trivial after multiplication by a finite-order norm character. Hence any nonzero angle frequency still loses at least two poles. For zero angular frequency all four factors have a pole exactly when \(\chi\circ N\) is trivial. On rational split primes every compatible residue class modulo the fixed modulus occurs by the prime number theorem in fixed progressions (the weaker Dirichlet existence suffices for this character test). Thus the only trivial pullbacks are the principal character and, when 4 divides the modulus, the induced character \(\chi_4\). Conversely every odd Gaussian norm is \(1\bmod4\). With the same smooth Mellin argument and positive domination as in the shape-law proof, orthogonality shows that the unit residue is uniform among all units subject only to this mod-four condition. The angular variables remain independent uniform. This argument applies also to the central scaling \(U/N\), since the smooth norm weights are arbitrary.

At an extracted split prime, the untwisted contribution of exact exponent \(e\) is the normalized local cubic weight \((e+1)^3p^{-e}\); at an inert prime it is \(p^{-e}\) for even \(e\). The rest of the Euler product is unchanged. Removing finitely many prime powers and then multiplying back introduces only fixed unit rescalings at the other primes, which preserve their uniform unit residues. Exponents not determined exactly by a residue condition (the zero residue mod \(p^a\) is the important case) can be summed after taking limits: by the unsigned cubic-moment upper bound, the mass of exponents beyond a fixed \(E\) is bounded by the corresponding tail \(\sum_{e\ge E}(e+1)^3p^{-e}\), up to a fixed constant. At 2, the previous shape argument counts one integral shape for \(r=0\), none for \(r=1\), and two for \(r\ge2\); each layer inherits the same shape law, with geometric radial weight \(2^{-r}\). Multiplication by \(2^r\) also preserves each independently uniform odd-prime unit. This gives the full formula, including independence after enforcing positivity and the upper bound \(N\) on every decoded vertex.

## Retained information

The angular Fourier modes and the finite conductor twist can be varied independently in the same Dirichlet series. Keeping only the real shape would forget genuine arithmetic biases (for example the mod-nine zero mass), whereas imposing a sum residue does not deform the real shape. This is an exact same-norm counterpart to the distinction between unmarked spectrum and marked residues in the tournament dictionary.

The [S147 square-sum packet](session147_square_sum_20261103/tripartitions/RESULTS.md) supplied the residue guard; [S75](session75_overnight_black_root_spectral_20261027/README.checkpoint3.md) supplied the idea of testing what a scalar reading fails to separate; [S243](session243_prime_gap_bridges_20261110/SYNTHESIS.md) distinguishes congruence control from placement, here by testing the actual reconstructed shape after the congruence filter.
