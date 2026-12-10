# One protected glue bit for every finite 2-group of Frattini rank at least three

December 10, 2026. This extends the [Frattini-quotient rank calculation](absolute_shtuka_artin_essential_descent_frattini_rank_20261210.md) and the seminar's [one-glue product calculation](https://github.com/eliottcassidy2000/math/commit/e052218fe047f60d9daa6948760feb22659ca00d). The device is an affine plane of four characters in one marked block. Its parity is invisible to every generator, but its character coordinates are outside the space of actual differences. This is a finite integral comparison theorem, not a construction of an absolute shtuka.

**Theorem.** Let \(G\) be a finite 2-group with \(\Phi=\Phi(G)\), \(r=\dim_{\mathbf F_2}G/\Phi\ge3\), and let \(\mu_\Phi(G)\) be the least dimension of a rational \(\mathbf Q_2[G]\)-representation faithful on \(\Phi\) (zero for \(\Phi=1\)). The minimum total rank of a finite free \(\mathbf Z_2[G]\)-lattice \(E\) with equivariant augmentation \(E\twoheadrightarrow\mathbf Z_2\) satisfying the following three conditions is
\[
2^r+r-1+\mu_\Phi(G).
\]
The conditions are: every proper subgroup fixes an integral augmentation-one vector; \(E/2E\) has no \(G\)-fixed augmentation-one vector; and the action on \(E/2E\) is faithful on \(\Phi\). For \(\Phi\ne1\) the minimum is achieved by an index-two enlargement of the sum of a quotient lattice and a rational detector lattice.

**Lower bound.** The saturated fixed lattice \(E^\Phi\) has augmentation onto by the proper-subgroup condition. Preimages of proper subgroups of \(G/\Phi\) provide its local frames. Saturation makes its reduction inject into \(E/2E\), hence it has no global residual frame. The [elementary first-dyadic rank theorem](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md) gives total rank at least \(2^r+r-1\). Rational averaging splits off \(E_{\mathbf Q_2}^{\Phi}\) as a \(G\)-summand. Its complement must be faithful on \(\Phi\), since otherwise a nonidentity element would already act identically on \(E\) and its reduction.

**A protected vector.** Write \(Q=G/\Phi\), choose ordered dual coordinates \(\chi_1,\ldots,\chi_r\), and assign each nonzero character \(\chi\) to its first nonzero coordinate, forming blocks \(B_j\). The quotient lattice \(E_0\) has coordinates \(v_j,x_\chi\); action by \(q\) sends \(x_\chi\) to \((-1)^{\chi(q)}x_\chi\) and adds \(\sum_{\chi\in B_j,\ \chi(q)=1}x_\chi\) to \(v_j\). The augmentation is \(2\sum v_j+\sum x_\chi\). Every proper quotient subgroup is killed by some nonzero character, so its \(x_\chi\) basis vector is a local frame. Modulo 2 invariance requires \(\sum_{\chi\in B_j}x_\chi\chi=0\) in each block. Evaluating on the \(j\)-th primal basis vector shows \(\sum_{\chi\in B_j}x_\chi=0\), so no invariant residue has augmentation one.

Use \(U_j,X_\chi\) for the coordinate basis vectors. In the first block take
\[
A=X_{\chi_1}+X_{\chi_1+\chi_2}+X_{\chi_1+\chi_3}
  +X_{\chi_1+\chi_2+\chi_3}-2U_1.
\]
It has augmentation zero and invariant residue, since the four characters sum to zero. But its residue has nonzero \(x\)-coordinates, whereas all differences \((q-1)e\) have zero \(x\)-coordinates mod 2. Thus a difference cannot spend this glue bit.

**A detector residue, even for noncentral Frattini subgroup.** Suppose \(\Phi\ne1\) and set \(Z_1=\Omega_1(Z(\Phi))\), the central elements of \(\Phi\) whose squares are one. This is characteristic in \(\Phi\) and normal in \(G\). Any representation faithful on \(Z_1\) is faithful on \(\Phi\): a nontrivial normal subgroup of \(\Phi\) meets \(Z(\Phi)\) nontrivially by the conjugation class equation, and that intersection contains an involution.

In a minimal rational detector \(V\) take the simultaneous sign spaces \(V_\eta\) for \(Z_1\). The group \(G\) permutes them. In each orbit of nonzero spaces choose a lattice stable under the stabilizer (sum its translates of an arbitrary lattice), and transport it to the other spaces. The sum is a \(G\)-stable lattice \(W\). Each stabilizer has a nonzero invariant vector in the corresponding lattice mod 2: its orbits on this even-sized vector set have sizes powers of two, so the zero vector cannot be its only fixed point. Transport each chosen nonzero fixed vector around its orbit and sum over the orbits. This gives a \(G\)-invariant residue on \(W/2W\) nonzero in every sign space present. Call any lift \(w\).

**Glue and check.** Put \(L=E_0\oplus W\) with augmentation zero on \(W\), and
\[
 E=L+\mathbf Z_2\,(A,w)/2 .
\]
It is stable and its augmentation is integral. Every proper subgroup of \(G\) has proper image in \(Q\), so the old local frames still work. In \(L/2L\), the new relation coming from \(2E\) is precisely \((\bar A,\bar w)\). For any \(1\ne z\in Z_1\), the difference of the half-vector under \(z\) is the negative of the projection of \(w\) to the sign spaces on which \(z\) acts by \(-1\). It is nonzero modulo \(2L\) because the rational detector sees \(z\) and \(w\) is nonzero in every space. A nonzero pure \(W\)-residue cannot be the new relation, whose \(E_0\)-component is nonzero. Consequently the residual action detects \(Z_1\) and thus \(\Phi\).

Each \(z\in Z_1\) acts trivially on the image of \(L\) in \(E/2E\), so the other coset, represented by the half-vector, contains no \(Z_1\)-fixed vector. A putative \(G\)-fixed augmentation-one vector therefore has a representative in \(L\). Each of its differences in \(L/2L\) would be a multiple of \((\bar A,\bar w)\). The \(x\)-coordinates force this multiple to be zero. Its \(E_0\)-component would then be a global frame in \(E_0/2E_0\), which was excluded. If \(\Phi=1\) simply use \(E_0\).

The four-character block removes the need for a silent generator, a central Frattini subgroup, or an extraspecial factorization. Rank two does not have such a block; this proof does not settle general rank two. The [cyclic index-two families](https://github.com/eliottcassidy2000/math/commit/24777c59ae9839290193813909478d295dabaa2c) use a detector-specific protection instead.
