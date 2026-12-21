# The Ferrers mask is characteristic in its own nonabelian normalizer

[Shannon's Ferrers selector](https://github.com/eliottcassidy2000/math/blob/bfed936f86c3c184e0419b01b8e1a8ba8975a216/research/shannon-automorphism-subgroup-ferrers-universal-counter-tower.md) chooses a square-zero subgroup \(U_k\le\operatorname{GL}_r(\mathbb F_p)\) of dimension \(r-2+k\). It cannot be a normal subgroup of the full general linear group. There is an exact intermediate carrier: \(U_k\) is a **characteristic** subgroup of its own normalizer, and both the old rank \(r\) and update label \(k\) can be recovered from that abstract normalizer without an embedded flag.

Let \(p\) be odd, \(n=r-2\), and \(1\le k<n\). The three update choices \(k=1,2,3\) are simultaneously in scope from \(r=6\). Use the flag \(L\subset A\subset \widetilde K\subset V\), where \(\dim L=1,\ \dim A=2\) and \(\widetilde K/A=K\) has codimension \(k\) in \(V/A\). Write \(P=N_{\operatorname{GL}(V)}(U_k)\), \(R=O_p(P)\). Then
\[
 P=\operatorname{Stab}(L\subset A\subset\widetilde K),\quad
 U_k=[R,R],\quad
 \dim_{\mathbb F_p} Z(R)=k,\quad
 r=\dim_{\mathbb F_p}[R,R]-\dim_{\mathbb F_p}Z(R)+2.
\]
Both readouts are characteristic elementary abelian groups. The normalized move can thus be remembered in an unmarked nonabelian type, even though choosing which such type to use is still external.

## Recovering the flag

Write \(U_k=I+\mathcal B\), with \(\mathcal B\subset\operatorname{Hom}(V/A,A)\). The sum of images of all its matrices and their common kernel in \(V\) are both \(A\): the first row is unrestricted and \(k>0\) supplies a nonzero second row. Thus a normalizer preserves \(A\). For \(0\ne a\in A\), the dimension of the functionals \(f\) with \(a\otimes f\in\mathcal B\) is \(n\) if \(a\in L\) and \(k\) otherwise. Since \(k<n\), this identifies \(L\). For any \(a\notin L\) the functional subspace is exactly \(K^\perp\), identifying \(K\) and its inverse image \(\widetilde K\). Conversely every flag-preserving map preserves the Ferrers condition and normalizes \(U_k\). At \(k=n\) the line test correctly fails: the mask is a full rectangle.

## The characteristic output inside the parabolic

In block sizes \(1,1,n-k,k\), the group \(P\) is block upper triangular. Its \(p\)-core \(R\) consists exactly of the block upper unitriangular matrices. Indeed the block diagonal quotient is a product of general linear groups over \(\mathbb F_p\), each with trivial normal \(p\)-core: a finite normal \(p\)-subgroup has a nonzero common fixed vector in characteristic \(p\), and the fixed space is invariant under the whole irreducible general linear group.

In \(R\), the homomorphism reading the three first-superdiagonal blocks kills every commutator. Every elementary transvection in a more distant block is a commutator through an intermediate block, which exists since all four blocks have positive size. The commutator group is therefore exactly the product of blocks \((1,3),(1,4),(2,4)\). These are the two Ferrers rows, with dimensions \(n-k,k,k\). The center of \(R\) is block \((1,4)\): commuting with the transvections in the adjacent blocks kills every other block, and the upper-right block plainly commutes with all of \(R\). This proves the stated dimensions and recovers the old rank as well as the selected update.

There is also a precise limitation for the relative operation. The common invariant subspaces of this parabolic on \(V\) are the initial block sums: odd characteristic lets opposite diagonal signs isolate each block component of an invariant subspace, the diagonal GL factors then fill any block with a nonzero component, and the upper off-diagonal blocks force all earlier blocks. Hence \(N_{\operatorname{GL}(V)}(P)=P\). Iterating the relative normalizer alone stops here. The useful new fact is the characteristic Ferrers read **inside** \(P\), not a new intrinsic choice of flag in the full GL group or a proof that ordinary Aut of \(P\) implements an instruction. A next test is to make an ordinary Aut step lead to a comparable nonabelian carrier while preserving this two-number receipt.

## Persistence in the marked ordinary tower

In this odd-characteristic parabolic, \(P/Z(P)\) is centerless and \(Z(P)\) is the scalar group. If \(g\) commutes modulo scalars with \(P\), commute it first with the blocker that is \(-I\) in one diagonal block and \(I\) in the others. The commutator has identity blocks on the diagonal, hence the scalar must be 1. All such blockers together force \(g\) to be block diagonal. Its commutators with elementary off-diagonal transvections again have identity diagonal, so it commutes with every such transvection. Arbitrary off-diagonal matrix entries force all diagonal blocks to be the same scalar. Thus the projective quotient is centerless as claimed.

As a result the image \(P/Z(P)\subseteq \operatorname{Aut}(P)\) embeds through every later canonical conjugation map: a centerless subgroup intersects the center of its ambient group trivially. In particular both characteristic \(p\)-receipts survive in the **marked** descendant copy (the first scalar kernel has order prime to \(p\)). This does not assert that the descendant copy can be located intrinsically in the whole new group.
