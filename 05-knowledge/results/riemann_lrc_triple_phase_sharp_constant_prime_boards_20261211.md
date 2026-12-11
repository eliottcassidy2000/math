# Sharp near-extreme Lonely Runner triple phases and a dyadic divisor test

December 11, 2026. The [first-atom phase study](riemann_lrc_first_atom_conditional_phase_and_triple_palm_20261210.md) found an upper endpoint \(1/8\) for the continuous three-hit fraction, and a deficit at least of order \(D^{-2/3}\) on the original dyadic boards. The sharp coefficient is
\[
 C_*=\frac{3}{16\,2^{1/3}}.
\]
It is attained along infinitely many **literal** boards with \(D=4p\), \(p\) prime. The dyadic question becomes an exact near-cube-root divisor test for \(2^{s+1}-3\); the argument does not establish infinitely many dyadic solutions.

## The literal board, including the non-dyadic baseline

Keep \(L=2D,\ Q=L+1,\ M=DL\), and the [same speeds and gate](riemann_lrc_linear_size_grid_ambiguity_classes_20261210.md):
\[
 V_m=\{D,2D,\ldots,(2D-2)D,m(2D-1)\},\qquad 1\le m<D,\quad (m,MQ)=1.
\]
The threshold is \(1/L\). The count of interest is the number of varying deleted isolated core points in an open phase window of address length \(L\), with the known baseline removed. For a core address \(x\) at denominator \(M\), being a unit modulo \(L\) is necessary to pass the core runners: if \(g=(x,L)>1\), the core speed with multiplier \(L/g\le D\) hits zero. A unit gives nonzero residues for all the core speeds. The isolated-core labels further exclude \(x\equiv\pm1\bmod L\), just as in the dyadic [Farey description](riemann_lrc_infinite_farey_phase_collisions_20261210.md). The positive-length core intervals are deleted or retained independently of \(m\), because \(m\) is a unit mod \(D\) and the same strict inequalities apply. Thus the varying isolated deletion train is obtained from the parity train
\[
      m x\equiv Qk\pmod M,\qquad k\ \text{odd},\quad |k|<D,\quad k\ne\pm m
\]
by imposing \((x,L)=1\), equivalently \((k,L)=1\). The parity train alone coincides with the literal train only on dyadic boards. This distinction matters if one merely tunes the size to make a modular solution convenient.

Put \(d=Mm^{-1}\bmod Q\) in \([1,Q-1]\), \(t=(M-md)/Q\). The [triple progression proof](riemann_lrc_coprime_triple_hit_classification_20261210.md) uses only even \(D\), the above congruence, and the omissions \(\pm m\). Every triple in the parity train has step \(d\), with \(d<D\) even. Its central index \(k\) satisfies \(|k|<D-t\), and its three indices are \(k-t,k,k+t\). Each surviving triple contributes \(L-2d\) starts, disjointly, and there cannot be a fourth hit. The parity-train fraction on an eligible row is
\[
 Y_{\rm par}=\frac{(L-2d)(D-t-2\mathbf1_{\{|m-t|<D-t\}})}{M}
       = uv(1-2v)+O(D^{-1}),\qquad u=m/D,\ v=d/(2D).
\]
If \(D=4p\), only the at most four odd indices \(\pm p,\pm3p\) are additionally banned. Each can belong to at most three triples, so the literal fraction \(Y\) differs from \(Y_{\rm par}\) by \(O(D^{-1})\), uniformly. For arbitrary even \(D\) the literal fraction is at most the parity fraction; an integer start rather than a real start costs another \(O(D^{-1})\).

## The constant and the transfer to prime-sized boards

Assume \(4\mid D\). Write \(a=D-m\) and \(b=d-D/2\). On a triple row \(a\) is odd and \(b\) even, and the modular inverse equation becomes
\[
      (2a+1)(4b-1)+4=j(2D+1) \tag{1}
\]
for an integer \(j\). Here \(j\) is nonzero, since \(2a+1\ge3\) is odd and cannot divide 4. Reduction mod 8 gives \(j\equiv1\) or \(5\bmod8\). In particular \(j=1\) is the sole possibility of absolute value one.

On any sequence with bounded scaled deficiency \(D^{2/3}(1/8-Y)\), the parity upper bound and the exact continuous loss \((1-u)/8+2u(v-1/4)^2\) imply \(a=O(D^{1/3})\) and \(b=O(D^{2/3})\). Thus \(j\) is bounded, and after passage to a subsequence of fixed \(j\), with \(\alpha=a/D^{1/3}\) and \(\beta=b/D^{2/3}\), (1) implies \(\alpha\beta=j/4+o(1)\). The limiting cost in the parity model has lower bound
\[
 \frac{\alpha}{8}+\frac{\beta^2}{2}
    =\frac{\alpha}{8}+\frac{j^2}{32\alpha^2}
    \ \ge\ \frac{3\,|j|^{2/3}}{16\,2^{1/3}} .
\]
The expression is minimized uniquely at \(\alpha^3=j^2/2\). This proves the universal liminf lower bound \(C_*\), even with the literal unit filter. If the scaled loss converges to \(C_*\), eventually \(j=1\), \(a/D^{1/3}\to2^{-1/3}\), and \(b/D^{2/3}\to2^{1/3}/4\).

For the matching literal construction choose \(a\equiv1\bmod4\) with \(3\nmid 2a+1\), and a prime \(p\sim a^3/2\) satisfying
\[
          8p\equiv3\bmod (2a+1).
\]
Then \(D=4p\), \(m=D-a\), \(4b-1=(8p-3)/(2a+1)\) give \(j=1\) exactly. Since \(2a+1\equiv3\bmod8\), the quotient is \(7\bmod8\), so \(b\) is even. Equation (1) gives \(md\equiv M\bmod Q\) with \(d=D/2+b\), ensuring both \(m,d\) are units modulo \(Q\). Also \(m\) is coprime to \(M\) since it is odd and \(0<a<p\). It is a literal row, and \(D\sim2a^3\) gives the minimizing shape. The ban on nonunit indices changes the answer by \(o(D^{-2/3})\).

Existence of these prime choices follows from [Bombieri–Vinogradov in its prime-counting form](https://terrytao.wordpress.com/wp-content/uploads/2011/07/egyptian-count13.pdf#page=39). For large \(A\), take \(a\) in \([A,(1+\epsilon)A]\) with the displayed residue restrictions, \(\epsilon=1/\log A\). Take \(p\) in \([A^3/2,(1+\epsilon)A^3/2]\). For each of the \(\gg\epsilon A\) distinct moduli \(2a+1\) this prescribes one reduced class. The sum of predicted prime counts is \(\gg \epsilon^2 A^3/\log A\), using \(1/\varphi(2a+1)\ge1/(2a+1)\). The sum of absolute errors at the two endpoints is \(O_B(A^3/\log^B A)\) for any fixed \(B\) because the moduli are \(O(A)\), below the square-root range. For \(B>3\) some pair exists, and their ratio \(2p/a^3\) tends to 1.

For exact finite checks, the following prime choices satisfy the prescribed congruence. Count central indices in the parity train and remove the distinct banned central candidates arising from \(k-t,k,k+t=\pm p,\pm3p\); each row here loses four triple intervals to the unit restriction.

| \(a\) | \(p\) | \(D^{2/3}(1/8-Y)\) |
|---:|---:|---:|
| 17 | 2411 | 0.274564 |
| 101 | 514783 | 0.170334 |
| 389 | 29430523 | 0.154423 |
| 1541 | 1829710787 | 0.150235 |

The target is \(C_*\approx0.148819\). In the parity-only model the simpler polynomial family \(D=(a^2-1)(2a-1)\), \(b=a(a-1)/2\), \(a\equiv1\bmod4\), also gives \(j=1\) and the same constant. It should not replace the prime construction: on that family the non-dyadic unit filter need not be negligible.

## Exact test for a sharp dyadic sequence

When \(D=2^s\), \((m,M)=1\) is automatic for odd \(m\). The previous shape statement gives a necessary and sufficient condition for the existence of a dyadic sequence attaining \(C_*\): there must be exponents \(s\to\infty\) for which
\[
       R\mid 2^{s+1}-3,\qquad R\equiv3\pmod8,\qquad
                      R/(4\cdot2^s)^{1/3}\longrightarrow 1 .
\]
Necessity is (1) with \(j=1\), \(R=2a+1\). Conversely such a divisor gives \(a=(R-1)/2\) and \(b=\bigl((2D-3)/R+1\bigr)/4\) in the proper ranges with the proper parities, and the inverse condition is automatic from (1). Moreover, on any sequence with no admissible \(j=1\) rows, the next possible value of \(|j|\) is at least 3, raising the scaled-deficit liminf to \(3^{2/3}C_*\). More generally every bounded-deficit dyadic sequence is controlled by bounded multipliers in (1), not by generic bulk modular-inverse equidistribution.

This is a prime-selection construction rather than an independence assertion, in the same spirit as [sampling literal Hamilton counts instead of simply positing Haar digits](https://github.com/eliottcassidy2000/math/commit/73d9dfaa5a4fc93cfdc757d469b37f4954408df3). It concerns a speed-one phase-count oracle in an explicit family with growing runner count. It does not prove the general Lonely Runner conjecture or settle LRC(14).
