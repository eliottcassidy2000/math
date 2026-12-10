# Inverse length four: eliminate twins, then count even stretches

2026-12-10. This gives the entire one-flexible-layer Hamilton repair polynomial at the short inverse length \(\ell=4\). It is an explicit small rational series, rather than just an instance of the [general fixed-length transfer](https://github.com/eliottcassidy2000/math/commit/6912f6dc). It extends the [inverse-length-three guarded code](https://github.com/eliottcassidy2000/math/commit/21964e9f) and complements the [near-antipodal run transfer](https://github.com/eliottcassidy2000/math/commit/aaec9501).

Take odd \(q\ge9\) and a unit wrap whose inverse has circular length four. In the wrap's cyclic order the available adjacent physical swaps become chords \((i,i+4)\). A set of starts is legal when no two starts differ by four around the circle. Its chord-interlacement graph joins pairs at cyclic distance 1, 2 or 3. By [Cohn–Lempel](https://doi.org/10.1016/0097-3165(72)90010-6), Hamilton is equivalent to nonsingularity of its adjacency over \(\mathbf F_2\). The two allowed wrap orientations give the same polynomial by reflection.

## Local reduction

Read the gaps between successive occupied starts. A gap of exactly four is illegal. A gap of at least five separates the interlacement components (cutting at every such gap), so an open component has gaps in \(\{1,2,3\}\). Within it the only legality checks are that no consecutive subword of gaps sums to four. The same checks apply cyclically if there is no separating gap.

* A component with only gaps 1 is a consecutive clique of size at most four. Over \(\mathbf F_2\) the adjacency of \(K_s\) is nonsingular exactly when \(s\) is even. Thus it supplies the pair or the four-clique.
* If a component contains gaps other than 1, every gap 1 is isolated: at a transition, \(1,3\) is forbidden, and two successive gaps 1 beside a 2 are forbidden. The two vertices around the isolated 1 have the same external neighbors (only the vertices reached by the neighboring gaps 2, if present) and are adjacent to each other. They are **true twins**. Their exchange block \(\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\) is invertible; its Schur complement leaves the other entries unchanged because the two outside incidence rows coincide in characteristic two. Delete each such pair, with no determinant cost. The forbidden pattern \(1,2,1\) also shows that these deletions have disjoint vertex pairs.
* The remaining vertices form paths along gaps 2 and 3, with no consecutive gaps 2 (which would sum to four). There is no shortcut across a deleted pair: the shortest gap crossing an entire pair is \(2+1+2>3\). Each remaining path must have even vertex count, by removing its last adjacent pair recursively. In the no-separator circular case with no twins the remaining graph is a cycle and singular, since each vertex has even degree. Circular configurations with twins leave only paths, subject to the same even condition.

Consequently the pair is a local neutral block, but its presence cuts the surviving determinant into independently even stretches. This is a different mechanism from merely requiring an even total count. It is the same binary exchange-block operation as in the [two-layer time-port reduction](https://github.com/eliottcassidy2000/math/commit/0b79c940), with exact true twins here rather than new mediated edges.

## The exact series

Let \(x\) mark rail length, \(z\) mark starts, and put \(a=zx^2,\ b=zx^3\). All words of gaps 2 and 3 with no adjacent gaps 2 have weight
\[
 F(a,b)=\frac{1+a}{1-b-ab}.
\]
Among these words, let \(O,O_b,O_{bb}\) mark those of odd length, respectively unrestricted, ending with gap 3, and starting and ending with gap 3. Then
\[
 O=\tfrac12(F(a,b)-F(-a,-b)),\qquad
 O_b=\tfrac b2(F(a,b)+F(-a,-b)),\qquad O_{bb}=b+b^2O.
\]
An odd number of internal gaps makes an even number of vertices. Define
\[
 P=z^2x,\qquad E=1+zx^2O_b,\qquad
 M=zx^4O_{bb},\qquad
 D=zx^5O+\frac{x^5E^2P}{1-MP}+z^4x^8.
\]
Here \(P\) is one twin pair; \(E\) is a possible even surviving stretch at one end (adjacent gap 2 must meet a gap 3 inside a nonempty stretch); and \(M\) is the even stretch between two pairs with gap 2 on each end. The middle stretch is nonempty: consecutive pairs without surviving vertices require \(1,2,1\); one surviving vertex alone cannot meet the even test (and forces \(2,2\)). The construction includes the isolated pair. The first term of \(D\) is a nonempty even path without twins, and the last is the four-clique. The factor \(x^5\) accounts for the starting site and the four mandatory zeros after an open component. Any extra zeros put a factor \(1/(1-x)\) on each guarded component.

The exact polynomial is
\[
 \boxed{Z_q(z)=1+q[x^q]\left(
    \log\frac{1}{1-D/(1-x)}
       +\log\frac{1}{1-MP}\right)} .
\]
The first logarithm counts configurations with at least one large gap; the second counts the boundary-free circle of twin pairs and their even middle stretches. For a circle of \(k\) blocks, choose a marked block start and its labeled rail position, and then divide by \(k\); this count handles periodic words without treating them as free orbits. The second logarithm cannot be dropped: at \(q=13\) the six-domino coefficient comes entirely from boundary-free configurations. The empty configuration is added separately. Taking \(x\partial_x\) of the logarithms exhibits a rational series for the count.

At \(z=1\) the growth base is \(1/r=1.488821870046\ldots\), where \(r=0.671672024786\ldots\) is the unique positive solution \(D(r,1)/(1-r)=1\) before the auxiliary poles. The solution is simple by positivity. The guarded component series starts with a positive contribution at every length \(\ge6\), so triangle equality rules out further zeros of \(1-D/(1-x)\) on its convergence circle. The other rational terms are analytic on a larger neighborhood of that circle (in particular \(MP(r,1)<1\)); thus along the admissible odd rail sizes, \(Z_q(1)\sim r^{-q}\).

## Replay

Check each independent set in the distance-four conflict ring on odd \(9\le q\le27\), apply its disjoint swaps \((i,i+4)\) to the standard rotation, and count the orbit of zero. Independently expand the two component series by domino count. All **710,600** tested legal masks agree coefficient by coefficient. At \(q=23\),
\[
 Z_{23}(z)=1+69z^2+1219z^4+4761z^6+3082z^8+184z^{10},
\]
total 9,316. At \(q=27\) the total is 46,369. This is the one-layer short-winding model, not a general Hamilton count for the Cayley graph or an identification of short and near-antipodal codes.
