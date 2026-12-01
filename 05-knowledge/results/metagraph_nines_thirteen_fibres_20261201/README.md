# The two size-five nines, the thirteen, and their all-order fibres

**Status (2026-12-01):** finite-exact size-four/five/six profiles; exact generating functions given the existing certified strong-presentation catalogue; deletion identity at every order. No claim of resolving positive Chan–Pak coverage.

## Three numbers at a node

A fixed-path tiling is a directed tournament on the canonical path order, modulo the equivalence of obtaining the same matrix from different paths. The number of tilings of a single unlabelled class is \(\nu=H/|\operatorname{Aut}|\), because the automorphism group acts freely on ordered Hamiltonian paths. The converse involution reverses the path order and all arrows. A blue tiling here means one fixed by this reflection, equivalently a presentation lying on a blue complementary pair. A closed tiling means the end-to-start arc closes the prescribed path. An unmerged class can have \(\nu\) tilings while a merged node of a distinct converse pair has \(2\nu\).

At order four the entire ordinary path spectrum is \(\{1,3,5\}\); at order five it is \(\{1,3,5,9,11,13,15\}\). In particular 9 and 13 are odd node masses at size five, not just ordinary counts of some nonrigid tournament. Here every one of the three relevant nodes is rigid and self-converse, so \(H,\nu\), and the merged mass agree.

| Order-five type | \(H=\nu\) | Blue | Closed | Both blue and closed | Deletion deck of path counts | (directed triangles, pentagons) |
|---|---:|---:|---:|---:|---|---|
| One-blue nine | 9 | 1 | 5 | 1 | 1,1,5,5,5 | (3,1) |
| Three-blue nine | 9 | 3 | 5 | 1 | 1,3,3,5,5 | (3,1) |
| Thirteen | 13 | 3 | 10 | 2 | 3,3,5,5,5 | (4,2) |

Thus the extra blue presentations of the three-blue nine are **both open**. The two nines have the same cycle inventory and even the same number of closed blue presentations. The marked deletion deck distinguishes them, which is consistent with their different [one-vertex gains and torsion labels](../torsion_24_prime_graphs_20261129/README.md). Conversely the thirteen's deletion deck is *also* that of the order-five strong class with \(H=15,|\operatorname{Aut}|=3,\nu=5\); that class has one more pentagon. A deck of scalar path counts is not a universal inverse.

## What deletions can see

Let \(L_i(T)=\sum_{|S|=i}H(T-S)\), with \(H(\varnothing)=1\). The [Grinberg–Stanley odd-cycle collection identity](https://arxiv.org/abs/2307.05569) yields the exact deletion transform
\[
 L_i(T)=\sum_{\mathcal P} 2^{|\mathcal P|}
       \binom{n-|\bigcup_{C\in\mathcal P}V(C)|}{i}.
\]
Indeed a pack of disjoint directed odd cycles survives precisely when all deleted vertices are outside the support of the pack. Binomial inversion of these equations recovers the weighted packing totals by number of vertices covered, but not which vertices carry them. At order five, if \(c_3,c_5\) are the directed cycle counts, then \(H=1+2(c_3+c_5)\) and \(L_1=5+4c_3\); a spanning pentagon is invisible to deletion of any vertex. All deletion *sums* coincide for the two nines, not merely the first one, since their packing support profiles coincide. This explains why a recursive description using sums alone loses exactly the distinction that a marked vertex recovers.

The absence of 7 sits exactly at the transition: a strong order-four tournament has 5, whereas a strong order-five tournament has at least 9. The all-order gap at 21 has a different scope: order six has 19 and 23 but not 21, and [Busch's strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) starts at 25 at order seven and increases. The forced strong component argument lifts both exclusions: counts multiply over the unique ordered strong-component decomposition, and a product equal to 7 or 21 requires a strong factor equal to 7 or 21. The **presentation** exclusions are a separate theorem, [THM-4812](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4812-presentation-fibres-7-and-21-are-absent-at-every-order-orbit-product-lemma-vertex-transitive-lemma-closed-window.md). The shared holes are not a reason to substitute \(\nu\) for \(H\) elsewhere. In the [Platonic–torsion chart](../platonic_fermat_torsion_budgets_20261201/README.md), 7 and 21 are labels of a different observable (historical summand budgets and heuristic rank thresholds).

## All-order continuation: two different series for each number

First fix ordinary \(H\). The strong cores with \(H=9\) are the two rigid order-five nines; the only additional non-singleton component pattern is an ordered pair of directed triangles (each count 3). For \(H=13\) the only strong core is the rigid order-five thirteen. Busch excludes all larger strong cores at these heights. Padding by singleton components in the available ordered slots gives
\[
 A_{H=9}(z)=\frac{2z^5}{(1-z)^2}+\frac{z^6}{(1-z)^3},
 \qquad A_{H=13}(z)=\frac{z^5}{(1-z)^2}.
\]
The term \(z^6/(1-z)^3\) has presentation mass **one**, not nine, because the two triangles contribute symmetry multiplier nine.

Now fix presentation mass \(\nu\). Use the repository's [strong-presentation catalogue, part (g)](https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/tc_fibres_n12_20261027/strong_fibre_table.out). The five strong cores of \(\nu=9\) are the two rigid nines, a pair of nonself-converse order-six cores of \(H=27\), and the self-converse Paley7 of \(H=189\). The only strong \(\nu=13\) core is the rigid thirteen. Presentation-neutral components are the singleton and the directed triangle. There is one strong \(\nu=3\) core, the regular five-vertex tournament with \(H=15\), so two such cores also give \(\nu=9\).

For \(W(z)=1/(1-z-z^3)\), this gives the unmerged class counts
\[
 F_9=(2z^5+2z^6+z^7)W(z)^2+z^{10}W(z)^3,\qquad
 F_{13}=z^5W(z)^2.
\]
For a bivariate version, let \(a,b,c\) mark powers of \(3,5,7\) in the symmetry multiplier \(H/\nu\). Replace \(W(z)\) by \(1/(1-z-az^3)\) and the polynomial \(2z^5+2z^6+z^7\) by \(2z^5+2az^6+acz^7\); multiply the \(z^{10}\) term by \(b^2\). This yields an exact description of what a repeated tiling count can hide: at mass 13 the possible path counts are \(13\cdot3^j\); at mass 9 they are \(9\cdot3^j,\ 189\cdot3^j,\ 225\cdot3^j\), with \(j\ge0\).

A converse orbit of components is formed by reversing their list and conversing each component. Write \(U=W(z^2)\) and \(D=z^{10}(1+z+z^3)U^2\). The self-converse class series are
\[
 S_9=(2z^5+z^7)U+D,\qquad S_{13}=z^5 U.
\]
In the two-regular-five case, the outer neutral words must mirror and the middle must be a neutral palindrome (a word of paired blocks, with absent, singleton or triangle center). The merged node count at original mass \(v\) is \((F_v+S_v)/2\); the literal **odd** mass \(v\) is only on the \(S_v\) nodes, while the others have mass \(2v\). The series summing fixed/blue tilings, not merely counting self-converse classes, are
\[
 B_9=(4z^5+3z^7)U+3D,\qquad B_{13}=3z^5 U.
\]
Indeed a mirrored pair of components contributes the number of tilings of one side, the central component contributes its fixed tilings, and the neutral pieces each contribute one. Paley7 contributes three blue tilings, confirmed by normalizing all its ordered paths; each of the paired regular-five components has three presentations, with one free choice in the entire pair.

Run `node replay.js` for independent normalization through order six, the Paley7 profile, and comparisons of these series with literal strong-component words through order 18. The all-order claim uses the cited strong catalogue for completeness of the list of components, not the order-18 test.
