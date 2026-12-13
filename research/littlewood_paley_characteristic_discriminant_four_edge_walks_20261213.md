# Four-edge walks are enough for the characteristic-scale Paley split read

The [bounded-offset obstruction](https://github.com/eliottcassidy2000/translations/blob/9dbc4aef455ce0e52754ca54c7dc9200299a2e61/dirichlet-grh/paley-orbit-polygons-split-blindness.md) is a bound on offsets, not a bound on the number of edge factors. Its characteristic-scale escape used a walk of length $p+1$. Here **two fixed four-edge walk templates, one nonzero read suffices**, work over every $\mathbb F_q$, $q\equiv3\bmod4$, of characteristic $p$. The largest step and orbit index are at most $p+1$, and the largest individual step is exactly $p$. The walks may revisit an opposite vertex, which is important over prime fields. Thus this is distinct from a simple-polygon requirement and from the [six-edge Frobenius-rescaled triangle test](https://github.com/eliottcassidy2000/math/commit/c32c7e10108e74f3fe50d13271b37dd858682b9f).

## Two templates and their signs

Let $G\in\mathrm{SL}_2(\mathbb F_q)$ have trace $t$, distinct eigenvalues, and a moving projective point $x$. Put $D=t^2-4$, $k=(p-1)/2$, and let $S$ be the Paley frame sign matrix, with $S_{aa}=0$. For any closed walk beginning at $x$ along exponents of $G$, multiply its directed frame signs and report zero if a step repeats a vertex. Use the signed-step lists
\[
 L_-: (p,-k,-k,-1),\qquad L_+: (p,-k-1,-k-1,1).
\]
Both close as integer walks. They give
\[
 L_-\in\{0,-\chi(D)\},\qquad
 L_+\in\{0,\chi(D)\},\qquad
 \chi(D)=\operatorname{sign}(L_+-L_-).
\]
The largest orbit index needed is $p$, with one index $-1$ in the second list (or translate its whole walk by 1 to use only indices 0 through $p+1$). Nonzero means split for $+1$ and nonsplit for $-1$ in the recovered discriminant sign.

For the proof choose the orbit representatives $v,Gv,G^2v,\ldots$ (negative indices also permitted). Signs arising from any other choice cancel at every vertex visit of the closed walk. Put $R_0=0,R_1=1,R_{n+1}=tR_n-R_{n-1}$, and $R_{-n}=-R_n$. Cayley–Hamilton gives
\[
 \det(G^iv,G^{i+d}v)=R_d(t)\det(v,Gv).
\]
Four factors remove the latter determinant's sign. Since $\lambda-\lambda^{-1}\ne0$, the characteristic-$p$ identity gives $R_p=(\lambda-\lambda^{-1})^{p-1}=D^k$ for an eigenvalue $\lambda$. The two equal steps contribute a square $R_k^2$ or $R_{k+1}^2$, and the unit step contributes $-1$ or $+1$ respectively. Now $R_k,R_{k+1}$ cannot both vanish by the two-term recurrence. As $p\equiv3\bmod4$ and $k$ is odd, the displayed formulas follow. A two-edge walk always gives $-1$ if nondegenerate, so four edges are minimal for a nondegenerate discriminatory even closed-walk read.

This is also optimal for the **largest individual step in the universal squareclass identity model**: for $0<|d|<p$, $R_d(2)=d$ and $R_d(-2)=(-1)^{d-1}d$ are nonzero. A product of such factors has even (indeed zero) branch divisor at trace $2,-2$ mod squares, whereas the discriminant does not. This is not a claim that a particular small field cannot be classified by some other finite lookup.

For a prime field the valid template always has an opposite repeat: split orders divide $k$ and nonsplit orders divide $k+1$. Thus in that setting the distinction can already be extracted from which template degenerates. The sign identity remains useful in odd extensions, where both walks can be nonzero. Direct recurrence checks covered all semisimple traces at $q=3,7,11,19,107$ and $q=27$; for the latter, both reads are nonzero at 24 of the 25 traces, and the remaining trace is still classified.
