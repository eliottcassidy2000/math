# The regular five forces a packing defect and six cores at 189

**PROVED.** A tournament \(T\) containing an induced regular five
\(R\) cannot satisfy \(H_3=(3H_2-1)/2\) unless it consists of
\(R\) with transitive padding. In particular the companion equality
fails at every attainable [\(7\cdot3^j\) rung containing \(R\)](tournament-five-chan-pak-odd-cycles.md).

**PROVED with a finite-exact extension check.** For such \(T\) with
\(H_2=189\) the exact set of \(H_3\) is
\[
                         \{316,325,331\}.
\]
The minimal excess over 283 is 33. Up to removing transitive padding
there are exactly six isomorphism classes. They are rigid strong
tournaments of order eight. Each has a unique induced regular five.
Each ternary value selects one converse pair.

## Two disjoint triangles from the complementary pentagon

Use the [odd-cycle packing formula](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md).
For \(\alpha_k\) the number of packings of \(k\) disjoint directed
odd cycles of lengths at least three, let \(H_b=\sum_k\alpha_k b^k\).
Here \(H_2\) counts Hamiltonian paths. Write
\[
 D=H_3-(3H_2-1)/2
   =\sum_{k\ge2}(3^k-3\cdot 2^{k-1})\alpha_k
   \ \ge\ 3\alpha_2.
\]

For completeness, the packing identity here can also be derived
directly. Work with commuting variables \(x_i\) subject to \(x_i^2=0\)
over the rationals. Write \(X=\operatorname{diag}(x_i)\), \(A\)
for the adjacency matrix, \({\bf1}\) for the all-ones vector and
\(J={\bf1}{\bf1}^{\top}\). The generating function for all paths,
including the empty path, is
\[
  1+{\bf1}^{\top}X(I-AX)^{-1}{\bf1}
   =\frac{\det(I+(J-A)X)}{\det(I-AX)}
   =\prod_i(1+x_i)\frac{\det(I+A^{\top}X)}{\det(I-AX)} .
\]
The first equality is the rank-one determinant formula. The second
uses \(J-A=I+A^\top\) and \(X^2=0\). Taking the formal logarithm
of the last determinant ratio gives
\(2\sum_{k\ {\rm odd}}\operatorname{tr}((AX)^k)/k\), since
transposition and cyclic shifts preserve the traces. Equivalently,
differentiate the log determinant with a scalar variable multiplying
\(X\) and expand the inverse as a finite geometric series. Repeated
vertices vanish. Each directed cycle of odd length contributes its
support monomial twice, with the division by \(k\) removing the
choice of start. Exponentiating counts unordered disjoint packings
with weight two per cycle. The product in front fills unused names.
The coefficient of \(\prod_i x_i\) proves the identity.

Give \(R\) steps \(+1,+2\) modulo five. Removing the two endpoints
of a step-two arc leaves a directed triangle. Removing the endpoints
of a step-one arc leaves a transitive triple. For each outside
vertex \(x\), color \(i\in R\) by \([x\to i]\), and let \(\tau_x\)
count transitions from one to zero around the step-two pentagon.
Each gives a triangle \(x\to i\to i+2\to x\) disjoint from the
complementary triangle in \(R\). In particular any mixed vertex
has \(\tau_x\ge1\).

Call the vertices dominating all of \(R\) the upper side and
those dominated by it the lower side. Let \(P\) count arcs from
the lower to the upper side, and \(C\) the directed triangles
entirely outside \(R\). Then
\[
                  D\ge3\left(\sum_x\tau_x+10P+5C\right).
\]
Indeed each return arc forms a triangle with each \(i\in R\),
leaving two directed triangles in \(R-i\). Each outside triangle
pairs with all five in \(R\). These counts are disjoint because
one member of each pair is wholly in \(R\) and the other uses
respectively one, two or three outside vertices.

Consequently equality \(D=0\) requires no mixed vertices, no
return arcs and no outside directed triangle. This is exactly
a transitive block followed by \(R\) followed by a transitive
block, allowing either block to be empty. Conversely only \(R\)
can contribute cycles there, giving \((H_2,H_3)=(15,22)\).

## Bounded search with an all-order consequence

Start with the [strong extension argument](tournament-five-chan-pak-odd-cycles.md#the-ordinary-spectrum-with-an-induced-regular-five).
The strong component containing \(R\) has Hamiltonian count at
least 15 dividing 189. Its possible proper factors are 21, 27
and 63, all excluded by that argument. Hence it contributes
the entire 189. All other components are singletons, since a
nontrivial strong tournament contains a cyclic triangle and has
at least three Hamiltonian paths by insertion.

Grow a strong set \(S\) from \(R\) inside this component. Either
one can add a mixed vertex, or any proper such set can be extended
by a return pair \(S\to x\to y\to S\). For \(n=|S|\) a return
pair gives at least \((n+2)H_2(S)\) paths. Insert the consecutive
pair \(x,y\) at any of \(n+1\) cuts, or put \(y\) at the start
and \(x\) at the end. Thus after one mixed extension of \(R\)
the count is at least 33, and a subsequent return pair would
already give at least 264. The exceptional immediate return
pair at \(R\) gives 135, and every single mixed extension of
that seven-vertex set gives at least 255 by direct count. It
therefore cannot grow to 189 either.

For the first mixed vertex take the subset it beats in \(R\).
Rotation of the names, or taking the converse and negating
the names, reduces the 30 choices to
\(\{0\},\{0,1\},\{0,2\}\). Retain all subsequent mixed extensions
with \(H_2\le189\). These counts are ordered histories after just
that initial symmetry reduction.

| New order | Tried | Retained | Minimum | At 189 |
|---:|---:|---:|---:|---:|
|7|186|186|57|0|
|8|23,436|298|99|15|
|9|75,692|19|171|0|
|10|9,690|0|285|0|

For each of the fifteen successes count directed odd cycles up
to rotation and disjoint pairs by their vertex sets, retaining
multiplicity. No triple of cycles fits on eight vertices.
Outgoing masks use bit \(i\) for a win over name \(i\).

| \(\alpha_1\) | \(\alpha_2\) | \(H_3\) | Histories | Representative |
|---:|---:|---:|---:|:---|
|72|11|316|6|134,236,248,241,99,65,1,112|
|66|14|325|6|6,108,56,113,227,1,37,111|
|62|16|331|3|6,108,56,113,35,1,181,63|

Testing all five-subsets confirms uniqueness of \(R\). An isomorphism
must therefore rotate its five names and permute the remaining
three. All 30 relabelings are distinct on every success. For a
converse comparison negate the five names first. The two canonical
minima are unequal, and their unordered pair agrees within each
row. Restoring the converse suppressed at the first extension
gives the six ordinary classes asserted above.

## Reproduction

Run the [checker](../04-computation/experiments/tournament_five_chan_pak_packing_defect.py).

    python3 -B 04-computation/experiments/tournament_five_chan_pak_packing_defect.py
    python3 -OB 04-computation/experiments/tournament_five_chan_pak_packing_defect.py

To evaluate every possible mixed addition to the same board,
count paths on each subset by last vertex, and by first vertex
using the converse. Sum products for complementary nonempty
subsets at terminal and initial vertices that can flank the new
vertex. Include both end placements separately. Every retained
count is rechecked by direct subset recursion on the enlarged
board. The check also enumerates odd cycles and verifies
\(H_2=1+2\alpha_1+4\alpha_2\) at every 189 witness.
