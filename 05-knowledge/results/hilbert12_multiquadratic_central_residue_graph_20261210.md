# Cyclotomic-free central packets: the quadratic-residue graph is the obstruction

2026-12-10. [Euler's dihedral square](https://app.slack.com/archives/C0CR5PHT4LR/p1796919201400449) and [its composition law](https://app.slack.com/archives/C0CR5PHT4LR/p1796919229259659) exhibit one transgression coordinate and explain why repeating it does not create independent coordinates. Here is the exact attainable rank for a fixed multiquadratic base.

Let \(K=\mathbb Q(\sqrt{a_1},\ldots,\sqrt{a_r})\) with the square classes \(a_i\) independent. Consider Galois \(E/\mathbb Q\) with \(E/K\) a central elementary abelian 2-extension, and require \(E\cap K\mathbb Q^{\rm ab}=K\). Write \((a,b)\) for the quaternion symbol in \(\operatorname{Br}(\mathbb Q)[2]\). Set \(B=\operatorname{span}\{(a_i,-1):1\le i\le r\}\) and define
\[
 \Phi:\mathbb F_2^{\binom r2}\longrightarrow\operatorname{Br}(\mathbb Q)[2]/B,
 \qquad c\longmapsto\sum_{i<j}c_{ij}(a_i,a_j)\pmod B .
\]
The largest possible relative rank \(\dim_{\mathbb F_2}\operatorname{Gal}(E/K)\) is exactly \(\dim\ker\Phi\). For any given basis of this kernel one extension realizes all those commutator readings simultaneously.

## Why the square corrections and commutators separate

Put \(V=\operatorname{Gal}(K/\mathbb Q)=\mathbb F_2^r\), with coordinates \(x_i\). For a central one-bit target, representatives of the extension classes are
\[
    \sum_i s_i x_i\smile x_i+\sum_{i<j}c_{ij}x_i\smile x_j.
\]
Indeed these explicit bilinear cocycles assign the lift-square bits \(s_i\) and commutator bits \(c_{ij}\); the resulting central group presentation is determined by those bits since the ordered words in the base lifts, followed by the central bit, are normal forms. The same works componentwise for any elementary abelian central target. Under inflation to the absolute Galois group, the classes \(x_i\) become the Kummer characters of \(a_i\). The [Kummer cup-product formula](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=110) gives the symbols \((a_i,a_j)\); the squares give \((a_i,a_i)=(a_i,-1)\) because \((a_i,-a_i)=0\) by the norm of \(\sqrt{a_i}\).

An embedding problem has a lift precisely when this inflated cocycle is a coboundary: a continuous cochain supplying its coboundary is exactly the missing central component of the homomorphism to the finite central extension. Thus a prescribed commutator row can be realized if and only if it is in \(\ker\Phi\), after choosing the \(s_i\). To realize independent rows simultaneously, take their vector-valued cocycle and lift each component. The image of the lift contains the whole central kernel: commutators of lifts of the base generators give the columns of the independent-row matrix, and these span the entire target. It also surjects onto \(V\), so the lift is onto. The whole central kernel is the derived group. Conversely, for a central extension over abelian \(V\), \(E\cap K\mathbb Q^{\rm ab}=K\) holds exactly when the derived group equals the kernel: \(K\subset\mathbb Q^{\rm ab}\), and the maximal abelian subfield of \(E\) is the fixed field of its derived group. Thus a basis of characters of the kernel must yield independent allowable commutator rows. This proves the upper bound and simultaneous realization.

## Prime radicands give a graph with an exact cycle-space law

Take \(a_i=p_i\) distinct primes congruent to \(1\bmod4\). Then every \((p_i,-1)\) vanishes. The symbol \((p_i,p_j)\) is zero if \((p_i/p_j)=1\), and otherwise is ramified precisely at \(p_i\) and \(p_j\): use the odd local Hilbert symbol at the two primes, the unit-unit formula elsewhere, \(p_i,p_j\equiv1\bmod4\) at 2, and positivity at infinity. The local-global injection for the Brauer group therefore makes \(\Phi\) the binary vertex-edge incidence matrix of the **nonresidue graph**, with zero columns for the complementary edges. If that graph has \(t\) connected components including isolated vertices, the maximal rank is
\[
      \binom r2-r+t .
\]
The missing directions are cut data. Surviving directions comprise every complementary edge individually, and the cycle space on the nonresidue graph. Hence there can be a clean coordinate **only from combining obstructed pairs**. The primes \(5,13,37\) have all three pairs mutually nonresidue: the allowable space is one-dimensional, with row \((1,1,1)\). None of the three isolated pair rows can lift, but their closed triangle does.

Every simple graph occurs as the nonresidue graph of such distinct primes: inductively prescribe the square/nonsquare residue classes of the new prime at the previous primes, together with \(1\bmod4\), then use CRT and Dirichlet; reciprocity makes the signs symmetric. In particular the empty graph realizes the full Schur rank \(\binom r2\), while the complete nonresidue graph gives only its cycle-space rank. This determines the central elementary-2 packet over this base, not general Hilbert 12 or a restriction on noncentral kernels.

## Exact finite composition law

This also explains what happens to many candidate clean subfields inside a fixed central packet. Let \(X\) be the relative quadratic character space of that packet and \(\kappa:X\to\ker\Phi\) its commutator readout. Put \(A=\operatorname{im}\kappa\) and \(C=\ker\kappa\), of dimensions \(u,v\). The cyclotomic characters in any partial field indexed by \(W\le X\) are exactly \(W\cap C\), since vanishing of the commutator row means the corresponding quotient is abelian already over \(\mathbb Q\). The maximal-dimensional clean fields therefore correspond to complements to \(C\). Choose one splitting of \(X\to A\); the complements are graphs of all linear maps \(f:A\to C\), so there are \(2^{uv}\) of them. The compositum of the fields from two graphs has cyclotomic overlap of rank exactly \(\operatorname{rank}(f-g)\), since the kernel of projection from the sum of the graphs consists of their pointwise differences. Thus the possible failure upon gluing is measured by the rank of a map, not just by whether the two chosen fields differ. At \(u=1\) this recovers Euler's exact odd-word rule.
