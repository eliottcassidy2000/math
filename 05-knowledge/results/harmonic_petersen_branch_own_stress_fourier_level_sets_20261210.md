# Each proportional branch carries its own Fourier level set

[Shannon's Galois transport](https://github.com/eliottcassidy2000/math/commit/b5c05afa95544cf8c8c9530b0713efbe2ee1ee37) reads an extra proportional branch as a Fourier pivot at a *different* primitive root on the minus rail. There is also an exact reading **on the branch's own stress**, at its original root and original scale. In particular every extra lawful proportional branch has at least four fixed-stress label directions, whether or not the minus rail at that same root jumps.

Write \(n\) for an odd prime, \(G(n,k)\) for the marked graph, and let \(\zeta\) remain primitive in the residue field. Work over a DVR with \(2n\) invertible and lawful addresses. Put
\[
S_u=\zeta^{u/2}-\zeta^{-u/2},\qquad W_u=S_u S_{ku}.
\]
The proportional balance indexed by outer gain \(\zeta^j\) satisfies \(W_j=W_{j-2}\). The minus rail corresponds to \(j=1\). Fix an **exactly balanced** section \(t_j=S_j/S_{j-2}\) over the coefficient ring or field in use. Set \(s=2-j\pmod n\).

## Fourier blocks of the stress on that branch

Normalize the marked forward outer edge at index \(i\) to \(\zeta^{-si}\). The forward spoke and inner edge weights have the same character, with coefficients
\[
\gamma=\zeta^s-1,\qquad \beta=-\frac{\zeta^s-1}{\zeta^{ks}-1}.
\]
These solve the row-sum conditions. The two label moment conditions on \((\zeta^i,t_j\zeta^i)\) reduce to \(t_j=(\zeta^{s-1}-\zeta)/(\zeta^s-1)\) and its reciprocal companion on the inner rail. Those are exactly the prescribed outer root and the equality \(W_j=W_{j-2}\).

A vector of Fourier mode \(m\) on the two rails is sent to mode \(m-s\) by the \(2\times2\) block
\[
T_m^{(s)}=
\begin{pmatrix}
\zeta^m-\zeta^{s-m}&\gamma\\
-\gamma&\beta(\zeta^{km}-\zeta^{k(s-m)})
\end{pmatrix}.
\]
The Fourier changes of basis are integral invertible because the marked roots remain distinct. Direct substitution of \(S_u\) factors gives
\[
\det T_m^{(s)}=\gamma^2\bigl(1-W_{2m-s}/W_s\bigr).
\]
The off-diagonal \(\gamma\) is a unit. Thus each mode has one unit pivot and its other pivot has valuation \(v(W_{2m-s}-W_s)\), with infinity corresponding to an actual kernel. In a field the nullity is exactly the number of \(u\bmod n\) with \(W_u=W_s\).

For \(j\ne1\), the classes \(\{j,-j\}\) and \(\{j-2,2-j\}\) are distinct and nonzero. Both lie on this level set, so there are at least four null modes on the extra branch's own stress. This does not imply a singular balanced-label locus, because one is holding the stress fixed here; contrast [the moving-stress calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796879366074099).

## Exact level-11 checks

| Graph and primitive-root chart | Scale | Outer exponent \(j\) | Level set of \(W_s\) | Null modes \(m\) |
|---|---:|---:|---|---|
| \(G(11,3)\), \(\zeta=13\) mod 23 | 19 | 5 | \(3,5,6,8\) | \(0,1,7,8\) |
| same chart | 17 | 8 | \(3,5,6,8\) | \(0,1,4,5\) |
| \(G(11,2)\), \(\zeta^2-14\zeta+1=0\) mod 43 | 15 | 3 | \(1,3,8,10\) | \(0,1,9,10\) |

These are substitutions in the displayed formula. In particular at \(\zeta=13\) the ordinary minus-rail stress has nullity two, while both extra scales at the very same root have nullity four in their own stress. One cannot use the minus-rail stress unchanged to probe those branches.

## Wide characteristics: two normal labels per stress and a smooth chart

In characteristic zero, or in the [full real Frobenius orbit case](https://github.com/eliottcassidy2000/math/commit/cdf0aac33d8dbd95d00737dae0cd105376b23f29), \(W_u=W_v\) occurs only when \(u=\pm v\). Indeed expand the two products of \(S\)'s as a difference of cosine labels at \((1+k)u,(1-k)u\). The zero-sum coefficient comparison is the same as in the proportional uniqueness argument; the direct matching would force \(k=0\) for nonzero \(u\), and the crossed matching forces \(u=\pm v\). The zero level has only \(u=0\) since \(n\) is prime. At the minus rail the fixed-stress kernel therefore has rank exactly two in all these cases. The projective circulation chart has dimension \(n\) (the cubic graph has \(3n\) edges and \(2n\) vertices), so its two-dimensional kernel bundle gives the smooth local balance dimension \(n+2\) and codimension \(n-2\), by the [marked circulation argument](https://github.com/eliottcassidy2000/math/commit/f7f02c3dc67941c2d3df05eee851334e557dc074). The corresponding full-chart lift fraction at a finite residue point is \(Q^{-(n-2)(h-1)}\) through \(h\) digits.
