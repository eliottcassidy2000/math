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

## Refined edit budgets by averaging full degrees

In fact the cube-root blocks give the uniform bound \(O_C(M^{1/2}(\log M)^2)\), and if no rate of growth for the block length is prescribed, \(O_C((\log(2M))^2)\) edits suffice. To obtain these improvements, average the *full* degrees of the prospective block vertices, not just their backward contacts. For each \(a\in[X,2X]\), every edge corresponds to \(d=z-b\le2X\) dividing \(a^2-D\), even when the other endpoint \(b\) is arbitrarily large. Consequently total degree in this dyadic range is at most
\[
  \sum_{d\le2X}(X/d+1)\rho(d)=O_C(X\log X).
\]
Summing over starts charges each vertex at most \(L\) times, so the mean sum of full degrees within a candidate block is \(O_C(L\log X)\). By Markov, on taking the constant in this bound large enough the high-degree starts occupy less than half the positive proportion of geometrically safe starts. The far-back exclusions still remove only \(o(X)\). Choose an internally safe, low-degree block with no neighbor below \(T\).

For \(L=\lfloor X^{1/3}/4\rfloor\) and the same \(T\), each relevant scale contributes \(O_C(X^{1/3}\log X)\); \(T\le M\) implies \(X^{1/3}\le\sqrt M\log X\) and \(\log X=O(\log M)\). Geometric growth of \(X_j\) lets the last relevant scale dominate this sum, giving \(O_C(\sqrt M(\log M)^2)\). For \(L=\lfloor\log X\rfloor\) use \(T=X/(\log X)^3\) instead. The geometric-safe proof is unchanged, and the back-edge union bound costs \(O_C(LT(1+\log(X/T)))=o(X)\); each chosen block now contributes \(O_C((\log X)^2)\) full edits. Choose the scales with \(\log X_{j+1}\ge2\log X_j\) and \(T_{j+1}>2X_j\). Since \(T_j\le M\) implies \(\log X_j=O(\log(2M))\), the last relevant scale again dominates the total. This yields the logarithmic edit count without changing either asymptotic density.

## Every dyadic scale at the sharper edit budget

Add the previous-block avoidance test from the [independent all-scale construction](https://github.com/eliottcassidy2000/math/blob/87a85360d2099e1ac06b626e0d08c25def3d85ac/research/square_sum_block_every_dyadic_scale_density_preserving.md) to the full-degree averaging argument. Now work on *every* dyadic range \([X,2X)\). Previously inserted cube-root blocks give a combined full degree \(O_C(X^{1/3}\log X)\), by the small-degree selection at each earlier scale and a geometric sum. Their neighbors rule out only \(O_C(LX^{1/3}\log X)=O_C(X^{2/3}\log X)=o(X)\) starts at the current scale. This is an extra \(o(X)\) term alongside far-back contacts, so we can meet all three requirements (geometrically safe, low degree, avoiding every earlier block). The cutoff accounting already uses only geometric growth for cube-root blocks. Accordingly the same \(O_C(\sqrt M(\log M)^2)\) edit budget works with a consecutive \(\gg X^{1/3}\)-block in **every** sufficiently large dyadic \([X,2X)\). Applying this to the [density-one bank for nonsquare \(2C\)](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) yields natural density one and these uniform consecutive blocks in one bank. It does not change the error term in the fixed-center height problem.
