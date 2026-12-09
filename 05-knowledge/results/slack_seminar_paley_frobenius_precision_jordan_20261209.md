# Frobenius on each Paley precision layer: traces and the wild Jordan signal

This joins [the carry necklace enumeration](slack_seminar_paley_carry_necklace_periods_20261209.md), [Gauss's arithmetic character orbits](https://app.slack.com/archives/C0CR5PHT4LR/p1796857281269749), and [Euler's equivariant Smith chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796857253764239). Compare the earlier [marked collision trace](slack_seminar_stage_frobenius_collision_budget_20261209.md): here the correct mark distinguishes nonsemisimple directions that all residue-field traces can miss.

Let \(q=p^f\equiv3\bmod4\), write A for the signed Paley matrix on \(\mathbb Z_p^{\mathbb F_q}\), and let F permute the vertices by field Frobenius. The canonical source precision layer is \(V_k=E_k/E_{k+1}\) over \(\mathbb F_p\), where
\[
 E_k=(\{x:Ax\in p^k\mathbb Z_p^{\mathbb F_q}\}+p\mathbb Z_p^{\mathbb F_q})/
       p\mathbb Z_p^{\mathbb F_q}.
\]
The exact kernel direction persists through all E_k, hence is absent from the graded layers. The equivariant character chart supplies a compatible permutation lift of each layer's F-action. Its integer traces are sharper than their mod-p reductions.

Write
\[
 S_e(z)=\operatorname{tr}\!\begin{pmatrix}(p+1)/2&((p-1)/2)z\\
                   (p-1)/2&((p+1)/2)z\end{pmatrix}^{e}-2z^e .
\]
For an exponent r of F, put \(c=\gcd(f,r)\) (including \(c=f\) for r=0). Then the trace polynomial of the compatible lift is exactly
\[
 \sum_k z^k\operatorname{Tr}(F^r\mid \widetilde V_k)=S_c(z^{f/c}).
\]
In particular this records actual character directions, not solely the combinatorial orbit quotient.

**Reason.** In the Teichmüller character chart, F shifts the base-p digits of character exponents cyclically, up to choice of inverse direction. A generic character fixed by \(F^r\) is a repetition from c digits, or equivalently its exponent is \((p^f-1)/(p^c-1)\) times an exponent mod \(p^c-1\). The quadratic shift repeats in the same way. The carry valuation repeats f/c times, by the carry formula (or directly by repeating the three digit sums in the Jacobi valuation). The two generic exceptional indices, trivial and quadratic, are excluded at both depths. The exceptional physical block contributes two fixed unit directions and one fixed zero direction (which is excluded from all graded pieces). This is exactly the small-depth polynomial at \(z^{f/c}\). The Frobenius-compatible Smith chart carries this argument to the canonical mod-p layers by reduction.

Möbius inversion therefore gives the number of rank-ℓ orbit blocks at level k:
\[
 n_{\ell,k}=\frac1\ell\sum_{c\mid\ell}\mu(\ell/c)\,
                          [z^k]S_c(z^{f/c}),\qquad \ell\mid f .
\]
This agrees with the necklace count while specifying its meaning for the actual comparison.

## Wild information invisible to ordinary traces

Write \(\ell=p^a u\), \(p\nmid u\). One rank-ℓ orbit block of \(V_k\) is the cyclic permutation module
\[
 \mathbb F_p[X]/(X^\ell-1)=\mathbb F_p[X]/((X^u-1)^{p^a})
\]
with X acting as F. (Use unramified descent and an integral normal basis, or reduce and use the finite-field normal basis.) Over an algebraic closure it therefore contributes one Jordan block of size \(p^a\) at each u-th root of unity. Thus the displayed \(n_{\ell,k}\) give the full wild Jordan multiplicities, and not just a characteristic-zero trace.

For any k>0, a nonzero \(n_{\ell,k}\) requires \(f/\ell\mid k\): every marked carry on an orbit of period ℓ repeats f/ℓ times. If \(f=p^a\) and \(p\nmid k\), every block at precision k has length exactly f, hence is a single size-f unipotent block. Its trace and the trace of every power of F vanish in \(\mathbb F_p\), even though \(F-I\) is nonzero with nilpotence index f. The integral mark or the ranks of powers of \(F-I\) recover the signal.

For Paley 27, \(S_1=2\) and \(S_3=8+6z+6z^2+6z^3\). There are two size-1 blocks at level 0 and **two size-3 blocks in each of levels 0,1,2,3**. At levels 1,2,3 all mod-3 traces of all Frobenius powers are zero; the ranks of \(F-I\) and \((F-I)^2\) are 4 and 2 respectively. Those are exact integers on canonical precision layers, not an asymptotic or a choice between equally good unmarked charts.
