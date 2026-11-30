# From presentation fibres to ordinary Hamiltonian counts: a sharp matching guard

2026-11-30. **PROVED:** exact matching guard, contextual division criterion, two local conversions, and failure of any single module-only universal division. **FINITE-EXACT plus Busch's all-order bound:** the two size-seven profiles have no two-run local conversion at any replacement order. **OPEN:** global conversion of arbitrary fibres or an all-atom exact selector.

## 1. The reduction and the missing implication

Let \(H(T)\) count Hamiltonian paths and \(\nu(T)=H(T)/|\operatorname{Aut}(T)|\) count unmerged presentations. A merged node reports either \(\nu\) for a self-converse tournament or \(2\nu\) for a distinct converse pair, not \(H\). Both \(H\) and \(\nu\) are multiplicative under ordered join: every spanning path traverses the strong components in order, and so must every automorphism. Both omit 7 and 21, by [THM-1370](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) and [THM-4812](../../../01-canon/theorems/THM-4812-presentation-fibres-7-and-21-are-absent-at-every-order-orbit-product-lemma-vertex-transitive-lemma-closed-window.md) respectively. This matches the exclusions, but not automatically the inclusions. For example \(C_3\) has one tiling and three paths. A rigid tournament reads out the same number in both coordinates, but not every height has a rigid witness: a height-3 tournament is a stack with one directed triangle and singletons, by the strong minimum and multiplication.

The positive part of [Chan–Pak](https://arxiv.org/abs/2308.10214) reduces to the remaining multiplicative atoms \(p\) and \(7p\), for primes \(p\ne7\) in the ordinary prime lane and \(p\ge5,\ p\ne7\) in the seven lane, after accounting for the known exceptional composite seeds. See [the atom reduction](../chanpak_two_holes_atoms_20261123/README.md) and [the existing fibre route](../chanpak_tiling_viewpoint_20261123/FIBERS.md). At these atoms it suffices to build a presentation witness and then *physically* remove the symmetry multiplier from its path count. In particular, exhibiting rigid witnesses is sufficient at both lanes where available; it is not logically necessary at \(7p\). A theorem lifting every presentation value to an ordinary height, together with positive coverage in the presentation spectrum, would prove Chan–Pak. The next sections identify when an exact lift can be made by changing just one module.

## 2. Maximum number of visits is a bipartite matching invariant

Let \(B\) be a nonempty homogeneous module of a tournament \(T\). Write \(O=\{v:B\to v\}\) and \(I=\{v:v\to B\}\) for its exterior. Form a bipartite graph with parts \(O,I\), putting an edge at each actual arrow \(o\to i\). If its matching number is \(\mu\), then
\[
\max_{\text{Hamiltonian paths of }T}\{\text{number of runs in }B\}
=\min\{|B|,1+\mu\}.
\]

For the upper bound each separation between successive runs is an exterior path starting in \(O\) and ending in \(I\). It must use an \(O\)-to-\(I\) arrow; distinct separations are vertex-disjoint and therefore supply a matching. For the lower bound choose \(r-1\) disjoint crossing arrows and \(r=\min(|B|,1+\mu)\) distinct module sites. Form the directed path
\[
 b_1\to o_1\to i_1\to b_2\to\cdots\to o_{r-1}\to i_{r-1}\to b_r.
\]
Insert unused vertices one at a time using the tournament path insertion lemma (prepend or append when possible, otherwise take the first switch between the two relations to the new site along the path). Insertion preserves the relative order of the displayed module sites and exterior separators, so those \(r\) runs survive, even if some split further. This proof works with arbitrary interior orientation, and can produce a path attaining the maximum from a matching certificate.

This refines the [one-ingress two-run wrapper](../two_run_ready_operator_20261117/README.md): the exact, polynomial-time guard is \(\mu\le1\), not literally one entering vertex. For example it also covers any size of either shore when all crossing arrows share one end, even if the other ingress arrows into \(B\) are numerous.

## 3. Exact division is equality of a finite cover prefix

Let \(c_r(B)\) count covers of all vertices of \(B\) by an ordered list of \(r\) nonempty directed paths, and set \(c_r(B)=0\) beyond \(|B|\). The external skeleton coefficients \(a_r\ge0\) depend only on the exterior and its contacts to the module, not on the module orientation or order: enumerate all external words with \(r\) nonadjacent run placeholders, allowing a placeholder at either end, and test their exterior arcs and contacts. Then
\[
H(T)=\sum_{r\ge1}a_rc_r(B).
\]
This is the [path-cover substitution interface, THM-3121](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md). Any group \(G\le\operatorname{Aut}(B)\) acts on the ordered covers freely (a cover fixes the ordered list and all positions), and extends by fixing the exterior. Thus the normalized coefficient \(c_r(B)/|G|\) is integral. It is a local division; if exterior automorphisms or other symmetries enlarge the group, any remaining multiplier must still be accounted for.

For fixed \(R\), a single replacement tournament \(B'\) realizes \(H(T)/|G|\) in **every** exterior with \(\mu\le R-1\) if and only if
\[
c_r(B')=c_r(B)/|G| \qquad (1\le r\le R).
\]
The forward direction of construction is substitution. For necessity, use the exteriors of the cyclic substitution \(C_3[B,\mathrm{Tr}_{j-1},\mathrm{Tr}_{j-1}]\) for \(j\le R\), with the \(j=1\) test the empty exterior. The crossing graph is complete bipartite with matching number \(j-1\) so there are no skeletons above \(j\); pairing all \(j-1\) sites in each exterior gives a legal \(j\)-run skeleton with positive coefficient. This forms a triangular test system with nonzero diagonal and forces equality of the first \(R\) coordinates. It is an all-context criterion, not a claim that a tailored replacement cannot work in a particular exterior.

There cannot be one universal module replacement dividing by a nontrivial group for *unbounded* \(R\). The largest nonzero support index is the module order \(n\). Thus universal equality forces equal orders, but the top cover coordinate would have to be \(n!/|G|\) rather than the mandatory \(n!\) for a tournament on \(n\) vertices. Universal contextual division fails even though an unrelated tournament might still realize the quotient.

## 4. What can actually be divided

The normalized cover profiles start as follows (the normalization here is the full automorphism group of the named module). The inherited [seven-site group and cover calculation](../chanpak_63_group_actions_20261129/GROUPS.md) supplies the group orders and seven-site controls.

| Module | Group order | First three quotiented covers | Replacement for all guarded exteriors, \(\mu\le1\) |
|---|---:|---|---|
| Directed \(C_3\) | 3 | \(1,2,2\) | Transitive pair, with profile \(1,2,0\) |
| Regular five-cycle tournament (\(+1,+2\bmod 5\)) | 5 | \(3,18,42\) | Directed triangle followed by singleton, with profile \(3,18,36\) |
| Paley7 | 21 | \(9,78,318\) | None |
| Seven-site carousel (\(+1,+2,+3\bmod7\)) | 7 | \(25,234,954\) | None |

Thus genuine ordinary-count constructions can replace a local symmetric block in a guarded presentation proof; deleting a vertex blindly is not the operation. The first two rows are sharp: \(H=1\) forces the replacement to be transitive and \(c_2=2\) forces two vertices. \(H=3\) forces one triangle and singleton padding, and then \(c_2=18\) forces exactly one singleton. Neither candidate matches the third coordinate. In the cyclic exterior with two transitive vertices on each side the quotients are 53 and 507, but the two replacements give 45 and 483. Conversely with one site per side they agree at 5 and 27.

For the two seven-site rows, put \(B_T(2)=2H(T)+c_2(T)\), the number of path covers using two named slots allowed to be empty. This is multiplicative under ordered join, since an occupied slot concatenates its paths on the separate components. We would need \((H,B_T(2))=(9,96)\) or \((25,284)\). By [Busch's strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) each nontrivial strong factor for either height has at most seven vertices. The exact strong catalogue records
\[
 (H,B_T(2))=(3,12),\ (5,32),\ (9,84),\ (25,304),\ (25,548)
\]
for the only relevant heights. Thus all possible base values at height 9 are \(84,144\), and at height 25 are \(304,548,1024\), before multiplying by a power of 2 for singleton padding. Neither 96 nor 284 is possible. This is an all-replacement-order obstruction with a finite catalogue for the strong cores. One-run conversion alone is of course possible for both (two ordered triangles have height 9, two ordered strong four-tournaments have height 25).

## Conclusion

The same two missing values are evidence for using presentations as a coordinate, but the mechanism that transfers positive hits is **exact removal of the symmetry multiplier**, not equality of the exceptional sets. Retaining the matching guard turns some nonrigid presentation witnesses into exact path-count witnesses. The seven-site example says where to look next: preserve rigidity from the start, use exteriors with only one guaranteed visit to the seven-block, or couple additional blocks so the desired integer is recovered without a universal local substitution. No arbitrary integer target or missing Chan–Pak atom is asserted here.

Run python3 replay.py and python3 -O replay.py. The verifier enumerates the relevant strong path-chart classes through seven vertices, computes all covers by labelled subset recurrences, and checks the matching guard and guarded divisions against literal paths on 300 small exterior instances.
