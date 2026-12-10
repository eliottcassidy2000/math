# One gluing bit achieves the first-dyadic rank for every 2-group of generator rank at least three

December 10, 2026. Extends the [abelian one-bit theorem](https://github.com/eliottcassidy2000/math/commit/63b68cf56da29a874df3aae0fd4f0c532f1952a6), [Euler's extraspecial gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1796899382813119), and the [product argument](https://github.com/eliottcassidy2000/math/commit/e052218fe047f60d9daa6948760feb22659ca00d) beyond factorized detectors. The new ingredient is a quotient-block residue that is fixed but cannot occur in the displacement of *any* generator.

Let \(G\) be a finite 2-group, \(\Phi=\Phi(G)\), \(r=\dim_{\mathbf F_2}G/\Phi\ge3\). As in the [Frattini comparison](absolute_shtuka_artin_essential_descent_frattini_rank_20261210.md), require a free \(\mathbf Z_2\)-augmentation lattice \(E\to\mathbf Z_2\) to split integrally on all proper subgroups, have no augmentation-one fixed vector modulo 2, and act faithfully on \(\Phi\) modulo 2. Write \(\mu_\Phi(G)\) for the least rational detector dimension (faithful on \(\Phi\)). Then the least **total** rank is
\[
                    2^r+r-1+\mu_\Phi(G).
\]
If \(\Phi\ne1\), one gluing bit between the quotient and the detector always suffices. The formula does not compute \(\mu_\Phi\) for arbitrary groups, or assert sharpness for all two-generator groups.

## 1. An anchor invisible to every displacement

Use the sharp elementary-abelian block lattice \(F\), inflated from \(G/\Phi\). Partition the nonzero dual characters by first nonzero coordinate \(j\). In block \(j\) take generators \(U_j,X_\chi\) with augmentations 2 and 1 respectively, with \(U_j\) fixed and \(gX_\chi=X_\chi\) or \(-X_\chi+U_j\) as \(\chi(g)=0\) or 1. The \(X_\chi\)'s give proper-subgroup frames (the image of a proper subgroup in \(G/\Phi\) is proper). Testing the \(U_j\)-displacement under the \(j\)-th generator forces the entire \(j\)-th character sum to vanish modulo 2 if the vector is fixed. Thus \(F/2F\) has no fixed augmentation-one vector.

The four characters \(\epsilon_1,\epsilon_1+\epsilon_2,\epsilon_1+\epsilon_3,\epsilon_1+\epsilon_2+\epsilon_3\) all belong to block 1 and sum to zero over \(\mathbf F_2\). Set \(A=\sum_\chi X_\chi-2U_1\), with the sum over these four. It has augmentation zero. Its residue \(a\) is invariant because the characters sum to zero; it is nonzero and outside \(T=\langle \overline U_j\rangle\). Yet **every** displacement \((g-1)(F/2F)\) is in \(T\). This spare invariant is what eliminates the need for a silent detector generator or for product coordinates.

## 2. Detect the central involutions with a common half-vector

Every nontrivial normal subgroup \(N\) of a finite 2-group meets its center nontrivially: conjugation on \(N\) has even nonfixed orbit sizes, so its fixed subset has even cardinality. It therefore contains a central involution. In particular a representation is faithful on \(\Phi\) iff it detects \(S=\{z\in Z(G)\cap\Phi:z^2=1\}\), applying the observation to its kernel intersected with \(\Phi\).

Take any minimal rational detector and decompose it as \(\bigoplus_\chi V_\chi\) into sign spaces for \(S\). Each is \(G\)-stable by centrality. Choose stable lattices \(W_\chi\) on each, for instance by summing translates of a spanning lattice, and set \(W=\bigoplus W_\chi\). In every nonzero space with nontrivial \(\chi\) choose a nonzero invariant \(w_\chi\in W_\chi/2W_\chi\). Such an invariant exists because the 2-group acts on the nonzero residues, a set of odd size, so an orbit of size one exists. Let \(w=\sum w_\chi\), choose a lift \(\widetilde w\), and take
\[
          L=F\oplus W,\qquad
          E=L+\mathbf Z_2(A,\widetilde w)/2.
\]
The graph relation \((a,w)\) is invariant, making \(E\) stable. Augmentation extends integrally by zero on the half-vector. The original local frames remain.

For any nonidentity \(z\in S\), the displacement on the half-vector modulo \(2E\) is represented by \((0,\sum_{\chi(z)=-1}w_\chi)\) (using multiplicative signs for \(\chi\)). This is nonzero: the sum has a nonzero coordinate in its direct sum because the rational detector detects \(z\), and the only added relation in \(L/2L\) has nonzero \(F\)-component \(a\). On \(L\), \(z\) acts by signs, so has zero displacement modulo \(2E\). Thus each nonidentity \(z\in S\) moves rank one on \(E/2E\), which suffices for faithfulness on \(\Phi\).

Suppose \(\Phi\ne1\). A globally fixed residue must be represented by \((x,y)\in L\), since a half-vector coefficient of odd parity is moved by any nonidentity \(z\in S\). For any \(g\), its displacement in \(L/2L\) must be a multiple of \((a,w)\). Its \(F\)-coordinate is in \(T\), hence it cannot be \(a\). This forces the multiple to be zero and leaves \(x\) fixed modulo 2 in \(F\), so the augmentation is even. When \(\Phi=1\), simply use \(F\).

For the matching lower bound, \(E^\Phi\) is saturated and already supports all the pulled-back proper-subgroup frames of \(G/\Phi\), with the residual global obstruction. It therefore costs at least \(2^r+r-1\). Its rational complement, split by averaging over \(\Phi\), must be faithful on \(\Phi\) and so costs at least \(\mu_\Phi(G)\). The construction reaches both bounds simultaneously. This is a result for finite Artin comparisons, not an analytic absolute-shtuka construction.

## 3. Independent readout at the same optimal rank

The anchor space \((F/2F)^G\) in the span of the \(\overline X_\chi\)'s has dimension
\[
D=\sum_{j=1}^r\big(2^{r-j}-(r-j+1)\big)
 =2^r-1-r(r+1)/2.
\]
Indeed a block coefficient vector is fixed exactly when its weighted sum of characters vanishes, and the block characters span the dual coordinates \(j,\dots,r\). All these residues have even augmentation (take coordinate \(j\) of each character sum), so each admits an augmentation-zero lift by subtracting twice a suitable multiple of one \(X_\chi\). Their span is disjoint from \(T\).

Consequently choose \(d_\chi\) independent common invariant residues in each nontrivial sign block \(W_\chi/2W_\chi\), with total at most \(D\), and glue each to a different independent anchor from this space. If the signs used separate \(S\), this yields another optimal-rank lattice. For each \(z\in S\) the displacement rank is exactly \(\sum_{\chi(z)=-1}d_\chi\): its images are the selected detector residues in those blocks and cannot cancel against graph relations with independent anchors. Testing all \(z\) forces every half-vector coefficient in a global fixed frame to be even. The disjointness from \(T\) then proves nonsplitting just as before. For example this replaces the need for two silent axes in the [extraspecial displacement argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796899435887509): as soon as \(r\ge4\), there is room for both directions whenever the detector already has two common invariant residues of the nontrivial central sign.
