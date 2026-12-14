# Long consecutive safe blocks can be inserted by zero-density edits

**Theorem.** Let \(C\) be a fixed positive integer with \(D=2C\) nonsquare. For any independent bank \(B\) of square-sum roots, there is an independent bank \(A\) containing arbitrarily long consecutive blocks and satisfying
\[
  |(A\triangle B)\cap[1,M]|=O_{C,\epsilon}(M^{1/2+\epsilon})
  \quad \text{for every }\epsilon>0.
\]
Thus \(A\) has upper Banach density one and precisely the same upper and lower asymptotic densities as \(B\). In particular it can have lower asymptotic density at least \(9573/10780\) at center 23 by applying the theorem to [the uniform infinite bank](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md). This does not assert an optimal lower density or control leaf heights.

## Many geometrically safe starts

Use the [diagonal-grid root windows](https://github.com/eliottcassidy2000/math/blob/2e646cc5d98234cecb84e2a249c2bc24a1c3a902/research/ramanujan_square_sum_consecutive_root_windows_and_infinite_limsup_20261214.md). For \(L=\lfloor X^{1/3}/4\rfloor\), a start \(a\) is safe if \(\{\sqrt2 a\}\) stays farther than \(1/(16L)\) from each of the \(2L-1\) phases \(-s/\sqrt2\bmod1\). At a convergent denominator \(q\asymp X\), \(q\le X/2\), the first \(q\) starts from \(\lceil X\rceil\) approximate a translated \(1/q\)-grid with pointwise error \(\le1/q\). Expand each forbidden interval by \(1/q\). At most \(q/4+O(L)\) grid points belong to the union, by summing the per-interval grid bound. Thus at least a fixed positive proportion of the \(O(X)\) starts give an internally independent interval of length \(L\), by the quadratic error estimate in the window proof.

## Most of those starts also have no far-back contacts

Put \(T=X^{2/3}/(\log X)^2\). The edge count between \(t\le T\) and \(b\le2X\) is \(O_C(T(1+\log(X/T)))\). This is the off-diagonal first moment from the uniform-infinite-bank proof, rather than an independence estimate. For clarity: on \(U<t\le2U\) with \(t^2>D\), any edge with sum square \(z^2\) gives a positive divisor \(d=z-b\mid t^2-D\), with \(c_C U^2/X\le d\le 2U\); its root \(t\) determines \(b\) uniquely. If \(\rho(d)\) counts square roots of \(D\bmod d\), the quadratic root-count mean \(\sum_{d\le Y}\rho(d)=O_C(Y)\) bounds the possible pairs by
\[
 \sum_{c_C U^2/X\le d\le2U}(U/d+1)\rho(d)
   \ll_C U(1+\log(X/U)).
\]
Summing the dyadic bands and including the finitely many small \(t\) with finite degree proves the cited bound.

Each edge to a root \(b\le2X\) rules out at most \(L\) starts containing \(b\). Hence all early contacts together rule out \(O_C(X/\log X)=o(X)\) starts. There is an internally safe interval of length \(L\) with **no** contacts below \(T\), in every sufficiently large \([X,2X]\).

## Edit count

Pick scales \(X_j\) growing at least geometrically, with \(T_j>2X_{j-1}\), and keep one such interval at each scale. Their union \(I\) is independent because no interval meets the neighborhood of any previous one. Put \(A=(B\setminus N(I))\cup I\). No choices depend on the number of neighbors of \(B\), and consistency holds at every cutoff.

An interval at scale \(X\) affects at most \(O_{C,\delta}(X^{1/3+\delta})\) positions overall: its length is \(O(X^{1/3})\), and each root \(a\) has \(O_{C,\delta}(X^\delta)\) neighbors by the ordinary divisor bound on \(|a^2-D|\). That interval affects no positions below \(T\), either by addition or deletion. Thus through \(M\) only scales with \(X^{2/3}/(\log X)^2\le M\) can contribute. Such scales satisfy \(X\le M^{3/2+o(1)}\); their contributions form a geometric majorant, giving the claimed \(O_{C,\epsilon}(M^{1/2+\epsilon})\).

**Dictionary.** The diagonal-grid phase test supplies many internally valid windows. The divisor rectangle does not need to find an independent set; it only prices the boundary of a candidate window. The strict separation of the two jobs makes the small edit budget possible. In contrast, making an overfull periodic palette independent by deletion is a different problem: it starts with a repeating set of genuine conflict pairs. This theorem inserts sparse long intervals into an already independent set.
