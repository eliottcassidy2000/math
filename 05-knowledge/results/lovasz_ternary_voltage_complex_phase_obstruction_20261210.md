# A fourth-root gauge repairs one ternary plane pair, but not three directions

[Shannon's ternary Pfaffian proof](https://github.com/eliottcassidy2000/math/commit/cbfd67e528a0c0260473651eea1010450cfe865b) shows that no reorientation by signs can turn the individually marked affine line-tree polynomial into an unsigned one. Allow any nonzero complex scalar per line instead, and ask whether all resulting coefficients of actual tree monomials can have **the same phase** (in particular whether unit scalars can make them all equal). For full translation-invariant affine line families the answer has a sharp division:

* In rank two with exactly two available directions, a complex gauge exists. It requires that the phases be constant within each parallel class and that the two phases have ratio \(i\) or \(-i\).
* With at least three directions in rank two, or with a spanning family in rank \(d\ge3\), **no complex gauge exists**, even allowing different scalars on different lines. Thus this failure is not just an artifact of restriction to real signs.

Fix default orientation by a generator for each direction. In a two-direction affine ternary plane, the six spanning trees are the three lines of the first class plus a line of the second class, or vice versa. The default coefficients have one sign on the first family and the opposite sign on the second. This holds in any pair of directions: translating the plane preserves coefficient signs, and the affine map exchanging the two marked basis generators is an odd permutation of the nine points, while preserving the chosen directed generators at exchange. If the six new phases agree, comparing the three exceptional-line choices within either family forces equal phases for lines within that parallel class. If those phases are \(\alpha,\beta\), the remaining equation is
\[
                         \alpha^3\beta=-\alpha\beta^3,
             \qquad\text{equivalently }(\alpha/\beta)^2=-1 .
\]
Conversely that condition makes the six phases equal. In the plane with at least three available directions, apply this equation separately to each pair. It would require three numbers \(\alpha_1^2,\alpha_2^2,\alpha_3^2\) to be pairwise negatives, which is impossible. The comparison only uses trees supported in each designated pair, so additional available directions cannot repair it.

For higher dimension choose a basis from the available directions. For each two-basis-direction plane, and for **each of its affine translates**, a coordinate-plane tree extends to a global tree using a fixed basis-direction tree in every other coset and fixed lifts of a quotient tree. This is the same [incidence-tree contraction](lovasz_voltage_parallel_contraction_any_rank_20261210.md); the sign ratio of the six extensions is the local ratio by the star-column determinant splitting used in Shannon's proof. Thus the phase within a basis direction is constant in every two-direction plane that contains it. Translating a line along the other basis axes connects all parallel lines, so that direction has a global constant phase. Every pair of basis directions again imposes squared phase ratio \(-1\), contradicting any triple.

Even if one insists only on direction-homogeneous phases, there is a quantitative obstruction to simultaneous pair alignment. For \(d\ge3\) phases and \(u_i=\alpha_i^2\) on the unit circle,
\[
 \sum_{i<j}|u_i+u_j|^2=d(d-2)+\left|\sum_i u_i\right|^2.
\]
Thus at least one two-direction plane has squared phase mismatch at least \(2(d-2)/(d-1)\), uniformly over the gauge. This is a statement about the coefficient phases of the minimum-switch lift count, not about Hamiltonicity outside that model.


## For \(p\equiv1\bmod4\), the entire plane classification is a Paley clique

[Euler's odd-prime determinant-sign test](https://app.slack.com/archives/C0CR5PHT4LR/p1796928684728939) gives the pairwise obstruction. In rank two it is also sufficient: **a translation-invariant set of directions admits a coherent phase gauge exactly when, after a projective change sending one direction to infinity, its other slopes can be made a clique in the Paley graph of \(\mathbf F_p\)**. In particular the maximum coherent direction count is \(1+\omega(\mathrm{Paley}(p))\), at most \(\sqrt{p/2}+2\) by [Hanson–Petridis](https://arxiv.org/abs/1905.09134). This is a plane classification, not a coherence claim in higher dimensions.

For detail, let \(\chi\) be the quadratic character. On any two-direction family the two parallel-class signs are equal since a coordinate swap has sign \(\chi(-1)=1\). Relative to fixed generators the common pair sign, up to one global sign, is \(s_{uv}=\chi(\det(u,v))\). For \(p\) odd translations are even permutations of all plane points, so there is no dependence on the exceptional parallel translate. As before equality of phases across all trees forces a constant line phase \(\alpha_u\) per direction and \(\alpha_u^{p-1}=\alpha_v^{p-1}\) from exchanging which direction supplies the full class. After removing the common phase, pair agreement is \(s_{uv}\epsilon_u\epsilon_v=\text{constant}\) with \(\epsilon_u^{p-1}=1\). With at least three directions the ratios of the \(\epsilon_u\) must be real signs (compare the constraints sharing a third vertex). Such a simultaneous sign switch exists exactly when all triple products \(s_{uv}s_{vw}s_{wu}\) are constant: necessity is immediate, and choosing switches from one fixed vertex proves sufficiency. This criterion is invariant under changing generators, and a projective change can flip its common sign but not constancy.

Send that fixed vertex to infinity and represent the finite slopes by \((1,t)\). Pair signs with infinity are \(+1\), while the sign between slopes \(t,u\) is \(\chi(u-t)\). Constancy of the triples through infinity therefore means either all differences are squares, or all are nonsquares; an overall nonsquare rescaling of the finite coordinate switches the second case to the first. Conversely either constant sign gives the required phase switch.

The rank-two incidence-tree theorem leaves one other possible type, a full pencil through a point. But it uses **all** \(p+1\) directions. That full direction set already fails the pair test (finite slopes have both square and nonsquare differences). Thus the pencils impose no additional conditions in any coherent plane, answering the remaining sufficiency issue. In this \(p=1\bmod4\) case real sign switches are already enough whenever arbitrary complex phases are enough.


## Complex repair has sharp square-root cost at every odd prime

[Shannon's real-sign repair](https://github.com/eliottcassidy2000/math/commit/f4d05a9be21338a5a236e906b28649faa9d8bfd4) has liminf constant 1 in the square-root scale along prime sequences. Allowing **unit complex line phases** (and complex linear combinations, cost the sum of coefficient moduli), the full-plane repair cost \(R_p^{\mathbf C}\) instead satisfies uniformly over all odd primes
\[
             \sqrt p\ \le R_p^{\mathbf C}
                         \ \le \sqrt p+1+O(p^{-1/2}).
\]
This uses phases as coefficient marks, not a coherent single gauge (which remains impossible for the full plane).

In Shannon's parallel-sector notation, let \(C\) be the Paley conference matrix, \(a_u\) the product of the \(p\) unit line phases in direction \(u\), and \(b_u\) their sum. The parallel aggregate is \(a^\top Cb\). Since \(\|a\|_2=\sqrt{p+1}\), \(\|b\|_2\le p\sqrt{p+1}\) and \(CC^\top=pI\), its absolute value is at most \(p(p+1)\sqrt p\). The flat unsigned target has \(p^2(p+1)\) parallel coefficients, giving the lower cost bound.

For an asymptotically matching marking on **every** prime, fix \(a_t=e^{2\pi i t/p}\) on finite directions and any unit value at infinity. The finite components of \(C^\top a\) are \(\gamma a_t+c\) with \(|\gamma|=\sqrt p\) by the ordinary quadratic Gauss sum, and \(c\) a unit constant from infinity. Multiplying the \(t\)-th component by \(\bar a_t\) and summing kills the constant, so their summed absolute values are at least \(p\sqrt p\). In each direction choose all its line phases equal to a single \(p\)-th root of \(a_u\), chosen within angle \(\pi/p\) of the conjugate phase of \((C^\top a)_u\). This meets the prescribed product and gives real part of the parallel sum at least \(p^2\sqrt p\cos(\pi/p)\). Affine averaging, absorbing the global determinant signs in the scalar coefficients, makes every parallel coefficient equal to its orbit average, without increasing cost. Scaling gives parallel-only repair cost at most \((1+1/p)\sec(\pi/p)\sqrt p\).

Shannon's direction-flip projection still works on complex phase marks: remove the pencil sector at cost factor \((p+1)/(p-1)\), then add the pure-pencil vector at cost 1. This proves the uniform upper bound. Thus the complex repair pays an unavoidable growing cost but needs no reciprocity subsequence to attain its leading constant.
