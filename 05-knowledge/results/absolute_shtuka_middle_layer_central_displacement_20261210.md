# A middle binomial layer of central displacements at sharp rank

December 10, 2026. Combines the seminar's [binary augmentation-ideal construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796899489812769) and the [protected character gluing](absolute_shtuka_one_glue_all_frattini_rank_ge3_20261210.md). We use neither a fixed-frame test for half-space sums nor one gluing direction per generator. This is a finite integral model.

Let \(G\) be the plus-type extraspecial group of order \(2^{1+2n}\), \(z\) its central involution, and \(n\ge2\). In the sharp total rank \(2^{2n}+2n-1+2^n\), there is an essential augmentation lattice whose residual operator \(z-1\) has rank
\[
 m_{n,k}=1+\binom{n}{k-1}\qquad(1\le k\le n-1).
\]
In particular we attain the middle binomial coefficient plus one for every \(n\ge3\), and attain two for \(n=2\). Here sharpness refers to the minimum total lattice rank, not to a claimed maximum displacement for all possible lattices.

Use the minimal signed-permutation detector \(D=\mathbf Z_2[\mathbf F_2^n]\); generators translate by basis vectors and multiply coordinates by coordinate signs, and \(z=-1\). Put \(R=D/2D=\mathbf F_2[t_1,\ldots,t_n]/(t_i^2)\), \(t_i=g_i-1\) for basis translations \(g_i\), and \(J=(t_i)\). Let \(W\) be the preimage of \(J^k\) in \(D\). It is stable because signs act trivially on \(R\), and translations preserve the ideal.

There is an exact residual sequence
\[
 0\longrightarrow R/J^k \xrightarrow{y\mapsto 2y} W/2W
 \longrightarrow J^k\longrightarrow 0.
\]
In the left term the fixed space is exactly \(J^{k-1}/J^k\): signs are silent, and the common kernel of multiplication by all \(t_i\) consists precisely of those top surviving monomials. Indeed any nonzero coefficient of degree \(<k-1\) can be hit by multiplication by a missing variable with no cancellation of that coefficient. The right term's common translation-fixed space is one-dimensional, spanned by the all-ones word. This word has an invariant lift in \(W/2W\): translation fixes the integral all-ones lift and a sign difference is twice a coordinate half-space indicator, whose reduction is a translated product of \(n-1\) distinct \(t_i\) and hence belongs to \(J^k\). Thus \(\dim (W/2W)^G=m_{n,k}\).

For the quotient lattice \(E_0\) with \(r=2n\) and blocks by first nonzero character, the kernel of the mod-2 character sum in the first block has dimension \(2^{r-1}-r\). Every member has even weight, since every character in the block takes value one on the first basis vector. In particular one can choose \(m_{n,k}\) independent kernel vectors and lift them to augmentation-zero invariant residues \(A_i\) by correcting only the first \(v\)-coordinate. The available dimension is at least \(2^n\) for \(n\ge2\), while \(m_{n,k}\le2^n\). Their span is independent in the \(x\)-coordinates, and every genuine difference in \(E_0/2E_0\) vanishes in those coordinates.

Choose lifts \(w_i\) of a basis of \((W/2W)^G\); enlarge \(L=E_0\oplus W\) by all \((A_i,w_i)/2\). These are independent cosets, and the mod-2 relations on \(L\) are exactly \((\bar A_i,\bar w_i)\). No pure \(W\)-residue can be absorbed by these relations. The central \(z-1\) is zero on the image of \(L\) and sends the independent added vectors to the independent pure detector residues \(-\bar w_i\); so its rank is exactly \(m_{n,k}\). A global fixed frame must lie in the image of \(L\). Its differences cannot use any relation because their quotient \(x\)-coordinates are zero. This would give a global fixed frame in \(E_0/2E_0\), a contradiction. All proper subgroup frames still come from \(E_0\). The enlargement changes index but not total rank.

The mechanism is thus a matched pair of subspaces: the middle graded detector supplies many invariant marks, and the kernel of the character sum protects them without imposing a one-mark-per-generator limit.
