# Shortening transfers the skipped-layer bound to many missing branches

Assume a split common-congruence lattice on \(d\) rank-\(s\) branches has full projections after dropping any \(j\ge2\) branches. Let \(M\) be the hidden quotient, annihilated by \(\pi^c\), and \(V=M/\pi M\). Then any \(j\) marked branch images together span \(V\).

Fix any \(j-2\) branches and quotient \(V\) by the sum of their images. This costs at most \((j-2)s\) dimensions and leaves \(d-j+2\) marked images such that every two span. Thus the [two-branch partial-spread bound](https://github.com/eliottcassidy2000/math/commit/f83eaf137cd4c4ddcefec54772469dd9850d662d) applies after literal shortening:
\[
 d>q^s+j-1,\quad s-t>\frac{q^t-1}{q-1}
 \quad\Longrightarrow\quad
 \operatorname{len}_A M\le (js-t-1)c.
\]
Here \(0\le t<s\), and no field-extension linearity, free-quotient condition, or parity restriction is assumed. In particular at fixed \(q\) the first excess beyond the projective shortening bound costs at least \(\log_q s-O_q(1)\) entire \(c\)-layers, uniformly in \(j\).

This argument also describes the exact finite geometry: to attain free quotient rank \(r>s\), one needs a family of \(d\) \((r-s)\)-spaces in the dual of \(\mathbb F_q^r\), with every \(j\) having trivial joint intersection. Indeed one may enlarge each branch image to dimension \(s\) without destroying the span condition; annihilating turns sums into intersections. Conversely select branch maps onto the annihilators and lift to \(A/\pi^c\) using unit minors. For \(j=2\) the geometry is partial spreads. For \(j=3\) at full rank it gives the arc/hyperoval boundary, but shortening constrains nonfree and nonmaximal quotients as well.
