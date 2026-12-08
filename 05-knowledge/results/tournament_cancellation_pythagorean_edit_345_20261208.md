# What cancels in a tournament is an observable, not necessarily an arrow

Follow-up to the [legal mixed-response test](marked_observer_moves_collatz_27_20261208.md). Three exact meanings of cancellation are: a relay's internal score cancels, a cycle has zero score everywhere, and a path count can stay the same while paths disappear and are replaced.

## The two Pythagorean legs

Record a flip of an old arc \(i\to j\) by an antisymmetric field \(f_{ij}=1,\ f_{ji}=-1\), and use zero on unflipped pairs. This is \((A_{\rm old}-A_{\rm new})/2\) for the skew sign matrix. Give edge fields the Euclidean norm summing one square per unordered pair. The divergence \(d_i=\sum_j f_{ij}\) is the vector of old minus new outdegrees. The gradient component is \(Pf_{ij}=(d_i-d_j)/n\), since \(\sum_i d_i=0\); its complement \(Cf=f-Pf\) has zero divergence and is orthogonal to every gradient by summation by parts. Thus
\[
 \|f\|^2=\underbrace{\frac1n\sum_i d_i^2}_{\text{score leg squared}}
          +\underbrace{\frac1n\sum_{i<j<k}(f_{ij}+f_{jk}+f_{ki})^2}_{\text{circulation leg squared}}.
\]
For the triangle expression, curl annihilates gradients. Expanding the curl squares gives \((n-2)\|f\|^2\) from squares and \(2\|f\|^2-\|d\|^2\) from cross terms; this proves the displayed formula directly. Polarize: for disjoint edit supports \(f,g\),
\[
 \langle Pf,Pg\rangle=-\langle Cf,Cg\rangle=\frac{d(f)\cdot d(g)}n.
\]
This is the cancellation law. **Whatever interaction is lost from one squared leg appears in the other**, with the same magnitude. It is an exact transfer only for disjoint support; shared edits contribute \(\langle f,g\rangle\) to the sum. This is the useful analogue of asking where the legal Collatz mixed term went, not an identification of Collatz with graph Hodge theory.

For two distinct one-arc flips there are three contact types. A through relay \(a\to b\to c\) gives score leg squared \(2/n\); disjoint arcs give \(4/n\); a same-head or same-tail fork gives \(6/n\). The circulation squares are respectively \(2-2/n,\ 2-4/n,\ 2-6/n\). The middle score is unchanged at a relay although both arrows change. Three edits close a pure circulation exactly when they reverse a directed triangle. No two distinct flips can do this for labeled scores.

On an actual tournament, the curl of its skew sign field is ±1 on a transitive face and ±3 on a cyclic face. On four vertices the signed face values satisfy
\[
 c_{123}-c_{124}+c_{134}-c_{234}=0.
\]
This is a genuine tetrahedral 3+1 rule: any three **signed** triangle curls give the fourth. Using only “cyclic?” drops the signs needed for the equation. Globally the analogous signed equations on all four-sets are precisely the linear compatibility conditions for real triangle-curl data: fix a vertex r, set incident edge values to zero, and use the faces containing r to define the other edges. The four-set identity then reproduces all remaining faces. This is a linear lift, not a guarantee that the lifted field can be made into ±1 tournament arrows.

## A literal primitive 3–4–5 on the 8×8 board

Start with the order \(1<\cdots<8\), arrows from earlier to later, except \(8\to2\). Flip every arc except \(1\to6,\ 1\to7,\ 1\to8\). There are 25 legal flips and the old-minus-new score vector is
\[
 (4,3,3,1,-1,-2,-4,-4).
\]
Its squared norm is 72, so the score leg is 3, the circulation leg is 4, and the edit norm is 5. This is the smallest vertex count for this normalized triple with unweighted flips: the hypotenuse requires 25 changed pairs, while seven vertices provide only 21. In the binary square matrix each of these 25 independent pairs is encoded by two off-diagonal cells, so 50 cells change; the norm used here counts each pair once.

Two sequential packets already exhibit the cancellation: first flip the four supported arcs leaving 1, then the other 21. Their divergences are \((4,-1,-1,-1,-1,0,0,0)\) and \((0,4,4,2,0,-2,-4,-4)\). Their dot product is −10. The mixed contribution to the score square is \(-5/2\) and the mixed contribution to the circulation square is \(+5/2\). Both packets are physically legal in either order. The final triangle is exact without requiring the two packets themselves to be legs.

## Lift a zero-score cancellation back to physical moves

Two tournaments with the same labeled outdegrees differ on a balanced directed subgraph of the old tournament: every vertex has the same number of changed incoming and outgoing arcs. Decompose it into directed simple cycles. Each directed \(k\)-cycle reversal can be done using exactly \(k-2\) **legal** directed-triangle reversals. For the chord \(v_1v_3\), reverse the triangle \(v_1,v_2,v_3\) first if the chord currently points to \(v_1\), and reverse the shortened cycle first otherwise. The other move then becomes legal, and their shared chord cancels. This gives a physical recursion, not just a formal splitting into faces.

The \(k-2\) cost is minimal for reversing just the prescribed cycle by triangle moves, even with auxiliary vertices. Reduce the used triangles modulo two. Group surviving triangles by edge-connected components; their mod-two boundaries have disjoint edge support, and each boundary is Eulerian. The simple target cycle cannot be partitioned into proper nonempty Eulerian edge sets, so one component accounts for the entire cycle. Its \(F\) remaining faces have \(k\) unpaired edges and at least \(F-1\) additional distinct shared edges to connect the dual graph. Thus \(3F\ge k+2(F-1)\), giving \(F\ge k-2\). Zero-boundary components or repeated moves cannot make the cost smaller.

## Score cancellation and path cancellation are independent

- **Count cancels, paths do not:** on \(1\to2\to3\to4\) start with only chord 13 reversed. Undo 13 and then reverse 24. The Hamiltonian totals go \(3\to1\to3\). Initially the paths are \(1234,2314,3124\); finally they are \(1234,1342,1423\). Two paths cancel in the count by being replaced, not by returning. The score vectors differ.
- **Scores cancel, count does not:** on the forward five-vertex order reverse just 14 and 15. The directed triangle \(1\to2\to4\to1\) can be reversed. It leaves all five outdegrees \((2,3,2,2,1)\) unchanged, but the Hamiltonian total changes from 11 to 13. Afterward the backwards pairs are 12,15,24. This is the usable small gadget for searching score-preserving signed path moves: the whole change lives in the circulation leg, where a score-only observable must miss it.
- **The count's own Pythagorean law:** for the four legal settings of two distinct flips, expand \(H_{xy}=\mu+\alpha x+\beta y+\gamma xy\), \(x,y\in\{\pm1\}\). Then \(\operatorname{Var}(H)=\alpha^2+\beta^2+\gamma^2\). The net change between opposite corners ignores \(\gamma\). Therefore a zero opposite-corner count difference need not mean even the mixed response vanishes.

The productive question is which path replacements survive when the gadget is glued into a bigger tournament. Keep the entering and leaving vertices of the changed paths, not just their total. That is the marked analogue of tracking which arrows were mutual cancellations on the shared chord.
