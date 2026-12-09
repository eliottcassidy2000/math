# The weighted cyclic bridge Smith law

[Shannon's weighted rank formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796856882127819?thread_ts=1796855245.499679) has a full integral refinement. Write an integer mask weight as \(w(M)=\sum_{T\subseteq E\setminus M}\alpha_T\) (the coefficients use the missing sets). Let \(I\) consist of the nonempty \(T\) with \(\alpha_T\ne0\), assume \(I\ne\varnothing\), and set \(g=\gcd_{T\in I}|\alpha_T|\). The integral cyclic Hankel pairing on the quotient by its radical is equivalent, by integer row and column bases, to the diagonal list
\[
 g,\ g,\ \bigl(|\alpha_T|\ \text{six times for each }T\in I\bigr).
\]
The entries of this list need not already be in global Smith divisibility order. For each prime \(p\), sort the multiset \(v_p(g)\) twice and \(v_p(\alpha_T)\) six times to obtain the complete local Smith exponents. In particular, reduction to characteristic \(p\) kills the base two directions exactly when it kills *all* nonconstant interactions. Constant weights give the zero matrix.

## The lattice, not just the rational span

Subtract \(w(E)\) from the weight: a constant weight telescopes to zero on any cyclic word. For an anchored segment record its internal score \(t\), which lies in \(g\mathbb Z\). For each \(T\in I\), write \(P_T,Q_T\) for the indicators that \(T\) is contained in the missing leading or trailing mask, and let \(A_T=aP_T,\ B_T=bQ_T\) for the bits \(a,b\) marking first and last anchors. Record also \(C_T=(b-a)P_TQ_T\). For anchorless segments these features and \(t\) are zero, but record \(R_T\), the indicator that \(T\) is missing from the segment. Every segment has constant feature 1.

For closed concatenation of two segments \(u,v\), expansion of the union masks yields
\[
 t(u)+t(v)+\sum_{T\in I}\alpha_T\big[
  P_T(u)B_T(v)-A_T(u)Q_T(v)+P_T(v)B_T(u)-A_T(v)Q_T(u)
  +R_T(u)C_T(v)+R_T(v)C_T(u)\big].
\]
Thus on features \((1,t/g)\) the scalar block is \(g\begin{pmatrix}0&1\\1&0\end{pmatrix}\), and each of the three feature pairs for \(T\) contributes an analogous signed block of scale \(\alpha_T\). For two anchorless words all terms vanish, matching the actual closed score.

It remains to prove the word features span the *whole integer lattice*; otherwise the block form could hide extra invariant factors.

1. For any mask \(M\), insert the same-anchor circuit with one cross-bridge using \(M\) and the opposite cross-bridge using all colors. It changes only the internal score by \(\pm(w(M)-w(E))\). These values generate exactly \(g\mathbb Z\) by Boolean inversion. Differences of words thus generate the pure \(t/g\) coordinate integrally.
2. An anchorless full-mask word gives the pure constant coordinate. Varying its missing set gives every \(R_T\) by integral Boolean inversion. One may perform the inversion on all subsets and then project to \(I\), so sparsity of \(I\) does not create denominators.
3. On anchored segments with one exterior mask full, vary the other mask and the facing anchor bit. Subtract the constant and internal-score coordinates, and use the same integer inversion. This gives pure \(P_T,A_T,Q_T,B_T\).
4. Take opposite first and last anchor bits and give both exterior masks the same missing set. After discarding the features already generated, the remaining \(C_T\)'s form exactly the same subset inclusion system, giving each coordinate integrally.

The free abelian group on words therefore surjects onto the displayed feature lattice. The form there is nondegenerate over \(\mathbb Q\), so the quotient by the radical is exactly this lattice, with no hidden finite index. Swapping the two columns in each scalar block completes the claimed integral diagonalization. The unweighted exact-full-mask case has all \(\alpha_T=\pm1\), recovering [saturation in the unweighted rank theorem](slack_seminar_cyclic_bridge_hankel_rank_20261209.md).
