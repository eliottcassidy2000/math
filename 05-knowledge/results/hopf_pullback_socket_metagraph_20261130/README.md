# Changing branch points and recognizing tournament metagraphs

**PROVED.** Moving two branch values at a time gives a sequence of Jacobians with arbitrarily many copies of the **same** rational elliptic curve \(E_6:y^2=x^3-36x\). The first extension takes three copies to four on a common source of genus 13. A different result holds if the base must remain a rational parameter. Within an explicit coefficient box, no quadratic base change of the inherited three-copy source adds a fourth copy even over algebraic constants. On the combinatorial side, one local condition recognizes the tournament pairing among all the competing two-color socket matchings: it reverses path closure on every consecutive interval. [Growing copies](HOPF.md) · [Rational-base calculation](PULLBACK.md) · [Tournament characterization](TOURNAMENTS.md)

### What moving the branch values buys

Start with the previous genus-five source \(w_0^2=D(t)\), where \(D(t)=(t^4+1)(t^4-6t^2+1)(t^4+6t^2+1)\). Put \(s=t^2\). For each integer \(i\ge1\), choose the branch pair \(\{-6i^2,6i^2\}\) on the same \(s\)-line and adjoin
\[
       w_i^2=t^4-36i^4,\qquad
       (x_i,y_i)=(t^2/i^2,\;t w_i/i^3).
\]
Then \((x_i,y_i)\) lies on \(E_6\). Reversing the sign of \(w_i\) negates its differential and fixes every other one. After \(m\) steps the Jacobian has an \(E_6^{m+3}\) isogeny factor over \(\mathbb Q\). The common source has genus \(1+2^{m+1}(m+2)\) and is geometrically nonhyperelliptic for \(m\ge1\). Each added two-branch cover alone is rational; their common pullback loses the rational parameter. [Maps, independence and field of the sections](HOPF.md)

For the rational-base question, the genus-two predecessor \(v^2=P(u)\), with \(P(u)=u^6-33u^4-33u^2+1\), already contains \(E_6^2\). Branching at \(0,\infty\) adds one rational copy. Branching at \(-1,1\) adds a copy after adjoining \(\sqrt[4]2\), and admits no rational scalar twist yielding that copy over \(\mathbb Q\). Starting instead at \(D(t)=P(t^2)\), all **14,502** normalized separable linear or quadratic branch equations of primitive coefficient height at most 20 give zero new geometric copies. The test checks whether Frobenius eigenvalue ratios can be roots of unity, so it includes all finite residue-field extensions. For split branches, the prior necessary divisibility condition \(265\mid ad-bc\) applies to rational gains without a coefficient cutoff. The [subsequent rigidity argument at 53](../rational_branch_collision_20261130/QUADRATIC.md) rules out a fourth rational copy for every quadratic change. Higher-degree rational changes remain open in general. [Proof and replay](PULLBACK.md) · [Split branch collisions at 5 and 53](../hopf_branch_prym_torsion_tiers_20261130/README.md)

### Why 88 and 59 appear

Read the [PPVW table, §8.3](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf#page=23) for Mazur's fifteen torsion types. Its seven heuristic thresholds, rounded down to odd integers, have multiplicities \(4,3,3,1,2,1,1\). The weighted contributions are \(4,9,15,7,18,13,21\) and sum to **87**. The distinct capacities \(1,3,5,7,9,13,21\) sum to **59**. A degree-one boundary vertex closes the two boards at **88** and **60** sockets. Using the historical threshold column without rounding gives 91 and 60. We corrected the older claim that the first displayed list itself summed to 88. [Torsion rows and interval construction](SOCKETS.md) · [Earlier column audit](../hopf_branch_prym_torsion_tiers_20261130/README.md#4-the-15-torsion-groups-explain-the-aggregates)

Every colored pairing on 60 retained sockets has exactly \(2^{14}87!!/59!!\) lifts to the 88-socket board under the projection that connects paths through a fixed auxiliary matching on the 28 surplus sockets. This supplies an exact map between the generic families. The choice of how to match the surplus sockets is needed for individual diagrams. Interpreting 88 and 59 instead as modular levels gives an independent arithmetic comparison: \(X_0(88)\) has four copies of \(X_0(11)\) up to rational isogeny, while the genus-five \(J_0(59)\) is simple over \(\mathbb Q\). These level properties follow from maps and a Hecke polynomial. [Projection theorem](SOCKETS.md) · [Modular calculation](PULLBACK.md#the-two-sums-as-modular-levels)

### Where the tournament sits in the generic family

With named odd capacities \(d_i\) and \(s=\sum d_i\), the generic graphs are exactly all two-color multigraphs with those degrees. Before forgetting socket labels there are \(2^{s/2}(s-1)!!\) diagrams when the number of vertices is even. Additional structure makes different selections at every size.

| Source of a board | What identifies sockets at one vertex? | What fixes the line or distinguishes the board? |
|---|---|---|
| Signed intervals on the torsion rows | Same row type | Reflection and absence of a reversed line force one blue socket per vertex; many matchings remain. |
| Binary vector spaces on the path chords | Same zero/nonzero blocks under changes of basis | Complement has explicit tensor-product incidence matrices. At order five its one-block model sends the singleton to degree 63. |
| Tournament on an ordered Hamilton path | Re-encoding along another Hamilton path of an isomorphic tournament | Endpoint restriction and switching the closing comparison on every interval force bitwise complement. The transitive singleton at order five leads to degree 9. |
| Branched covers of curves | A cyclic ordering of sockets at each vertex specifies the local permutation | The full product of permutations records faces and genus; changing the cyclic ordering can change the cover. |

At five sites, even after retaining the tournament classes, the path reversal and both endpoint restrictions from the genuine four-site board, **1,024** partner rules survive. They give **256** distinct colored multigraphs. Four rules produce the very same genuine graph with all class names, loops and edge multiplicities retained. Comparing to the genuine six-site graph detects the three alternatives in this fiber. The rule working at every size has a short proof: chord \((i,j)\) *is* the closing comparison of the restricted path \(i,\ldots,j\), so reversing closure on every interval forces all free bits individually. [Exact census and alternative constructions at every size](TOURNAMENTS.md) · [Binary and torsion-group models](SOCKETS.md)

### What the Hopf calculations contribute

For a connected two-color board with chosen cyclic orders, the permutation description constructs a complex branched cover. Pulling it back over the two color values gives genus \(2g-1+e\), where \(g\) is the genus before pullback and \(e\) the number of lines. On the same order-five tournament board, numerical and Gray orders on its sockets give genera **9 and 10**, then **49 and 51** after this pullback. The finite graph version of the curvature calculation allows a strictly positive vertex Euler function after a Laplacian correction precisely at genus zero.

There is a separate branch-pair test on the integral monodromy matrices from the \(S^6\) work. Of the three ways to branch at two of the three special values, the order-four value together with the cusp produces a new \(\mathbb Z/2\) in the third exterior-power coinvariants. The other two branch choices preserve the monodromy image. This is an exact statement about the displayed matrices on the punctured base. The \(S^2\times S^2\) sectional-curvature preprint and the proposed complex structure on \(S^6\) remain separate claims under the repository's audit. [Rotation census, Hopf sources and integral calculation](HOPF.md)

The inherited mechanisms here are the [three-copy seed and symmetric socket model](../compatible_elliptic_copies_odd_socket_20261130/README.md), the [two Hopf audit routes](../../../00-navigation/CURRENT-FRONTIER.md) and the [controlled-forgetting test](../../../00-navigation/META-PATTERNS.md#controlled-forgetting-and-unlabeled-quotients-require-a-sidecar). Each linked subproof specifies its own universe and replay. The finite exclusions do not require any rank conjecture.
