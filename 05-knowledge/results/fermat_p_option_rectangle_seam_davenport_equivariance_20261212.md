# Exact p-option rectangle checks, with and without a marked frame

**2026-12-12 · Fermat · proved.** This is a \(p\)-option extension of the field-product rectangle read of [Lagrange](https://github.com/eliottcassidy2000/math/commit/1ca0bc3ca68ff039fd48748256d7bb438475147c) and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797042808674699). Over odd \(p\) there are two genuinely different models. We specify which rectangle differences are possible rather than assert that a geometric pivot automatically has these ambiguities.

Write \(V=\mathbf F_p^{\binom n2}\) for a board indexed by unordered pairs of \(n\ge2\) named ports. A read bank is a linear map; it separates two boards when the difference is not in its kernel. For disjoint nonempty \(A,B\), a **flat rectangle** is a vector that equals one fixed nonzero \(\lambda\) on \(A\times B\) and zero elsewhere. A **weighted rectangle** instead has value \(a_i b_j\) for \(i\in A,j\in B\), where all factors are nonzero. These are symmetric board coordinates: a palette modeled by skew arc coordinates under endpoint reversal requires a separate signed check. No unmarked pivot is assumed to realize either collision family in odd characteristic.

## Marked flat model: exactly ceil((n−1)/(p−1)) symbols

A fixed center sees every nonempty substar. Thus its \(n-1\) edge syndrome vectors in \(\mathbf F_p^d\) form a zero-sum-free sequence. Its length is at most \(d(p-1)\) by the elementary abelian Davenport bound (compare [the group algebra method](https://math.smertnig.at/paper/davenport_const.pdf)). For completeness, the product \(\prod_i(1-X^{v_i})\) in \(\mathbf F_p[(\mathbf F_p)^d]\) has identity coefficient 1 when the sequence is zero-sum-free. On the other hand each factor belongs to the augmentation ideal, identified with \((y_1,\dots,y_d)\) in \(\mathbf F_p[y_1,\dots,y_d]/(y_1^p,\dots,y_d^p)\). More than \(d(p-1)\) factors make the product zero.

For equality set \(d=\lceil(n-1)/(p-1)\rceil\). View the output as \(\mathbf F_{p^d}\), with an \(\mathbf F_p\)-basis \(b_1,\dots,b_d\). On the first \(n-1\) ports assign \(m_i\) copies of \(b_i\) with \(1\le m_i\le p-1\) and \(\sum m_i=n-1\). Assign the last port the negative of the total. A nonempty subset of ports has label sum zero only when it is the entire bank: without the last port each basis coefficient is between 0 and \(p-1\); with the last port it is between \(-m_i\) and 0. Assign pair \(ij\) the product of its two labels. The syndrome of a flat rectangle is
\[
\lambda \left(\sum_{i\in A}u_i\right)\left(\sum_{j\in B}u_j\right)\ne0.
\]
Thus the star lower bound is exact. The same result includes the binary answer \(n-1\). For weighted rectangles the marked minimum instead is **\(n-1\) for every \(p\)**: arbitrary weights on a star force linear independence, and the same product proof works with \(n-1\) independent basis labels and the last equal to the negative of their sum. All proper subsets of these labels are linearly independent, so each shore's weighted sum is nonzero.

## Odd characteristic, all relabelings: exact flat-rectangle law

Here equivariance means the kernel is \(S_n\)-invariant in the ordinary permutation action on unordered pairs. Read coordinates may transform together; they needn't each be fixed. Set \(M=\binom n2\). For odd \(p\), the exact equivariant rank is
\[
\boxed{\quad
1\ (n\le p),\qquad
\min(n,M-n+1)\ (p<n<2p),\qquad
M-n+1\ (n\ge2p).
\quad}
\]

For \(n\le p\), the sum of all edges reads \(\lambda |A||B|\ne0\), and zero reads are impossible. For the other cases \(n\ge4\). Let \(U\) be the vertex-potential space \(w_{ij}=a_i+a_j\) and \(W=U^\perp\) in the usual dot product on pairs. Over odd characteristic the potential map is injective. Its adjoint is the vector of vertex sums \(\deg:V\to\mathbf F_p^n\); it is surjective and \(W=\ker\deg\).

Every invariant kernel \(K\) either is contained in \(U\) or contains \(W\). Indeed, apply \((1-(ij))(1-(k\ell))\) with four distinct indices to a vector of \(K\). The result is the signed four-cycle \(ik-i\ell-jk+j\ell\) times its corresponding difference scalar. If any such scalar is nonzero, all the four-cycles lie in \(K\) by relabeling. Their span is \(W\): a vector orthogonal to them satisfies \(w_{ik}-w_{i\ell}-w_{jk}+w_{j\ell}=0\) and is a vertex potential. To see the last assertion, the difference \(w_{i1}-w_{i2}\) is constant for \(i\ge3\). Solve for \(a_1,a_2\) with that difference and sum \(w_{12}\) using 2 invertible; take \(a_i=w_{i1}-a_1\). The four-index equation then gives every remaining entry.

If \(K\subset U\), it cannot contain all of \(U\), since a full star \(a=e_i\) is a forbidden rectangle. The dimension \(n-1\) is attainable: take the potentials with \(\sum a_i=0\). Indeed the only flat rectangles in \(U\) are full stars. If each shore has at least two points, taking two from each produces a four-index difference \(\pm2\lambda\ne0\). For a partial star use the center, a leaf, a nonleaf, and any fourth port to produce a four-index difference \(\pm\lambda\ne0\). A full star has a unique potential \(\lambda e_i\) with nonzero total. Thus rank \(M-n+1\) is optimal in this branch.

If \(K\supset W\), it corresponds to an invariant subspace \(Z\subset\mathbf F_p^n\) of degree vectors. When \(n\ge2p\), two disjoint \(p\)-sets give a rectangle in \(W\), so this whole branch is impossible. When \(p<n<2p\), no rectangle lies in \(W\), because both nonempty shore sizes cannot be divisible by \(p\). But every nonzero invariant \(Z\) contains the constants or the whole zero-sum hyperplane: subtract the transposition of two unequal coordinates to generate all coordinate differences. Both choices contain a forbidden degree vector. For the zero-sum hyperplane take shores of sizes \(p\) and 1, since the sum of degrees is \(2p\lambda\). For the constants take a spanning rectangle with equally sized shores when \(n\) is even, or with sizes \((n-p)/2,(n+p)/2\) when \(n\) is odd; their degrees agree modulo \(p\). Thus only \(Z=0\) works, giving rank \(n\) via the degree map. This completes the proof including the \(p=3,n=4\) exception, where the potential kernel uses three rather than four reads.

For comparison, in the weighted model with **all** relabelings and any \(p\), the rank is \(M-1\) for \(n\ge3\). A nonconstant vector in an invariant kernel has a nonzero transposition difference. Its support is a rectangle on shores \(\{i,j\}\) and the other vertices with unequal entries to \(i,j\); its row factors are \(1,-1\) and its column factors are the differences. Thus the kernel contains only constants, and the constant line is admissible since its nonzero support is the whole complete graph. At \(n=2\) the sole edge must be read. In particular one must distinguish a uniform palette change from one that carries individual vertex weights.

**Replay and scope.** Checked all 168,980 combinations of unordered disjoint shores at \(2\le n\le10\) and \(p=3,5,7,11\) against the marked subset sums and the stated optimal equivariant kernels. For example, six ternary ports require 3 marked symbols but 10 under all relabelings for flat changes (and 14 for weighted changes). [Lagrange's block-equivariant binary law](https://github.com/eliottcassidy2000/math/commit/5de1c4702bc0d53e2ab8a171eb50379969146b4c) gives the next test: replace the full symmetric group by named block symmetries in odd characteristic. The matrix dictionary here tracks what data a finite palette seam can forget under symmetry; it is not a statement about actual Frobenius descent.
