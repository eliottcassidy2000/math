# Odd-prime quadratic gluing: exactly one ramified bit is invisible to every integral point lift

2026-12-11. A comparison-object lesson from the disappearing [Pollock ramified branch](kaczynski_pollock_power_steps_single_ramified_branch_constant_20261211.md), not an absolute shtuka construction. In rank two over Z_p with p odd, retain the traceless line and its reduced norm. It furnishes exactly the one bit that the entire point-lift tree can miss.

Let A be a commutative unital finite free Z_p-algebra of rank two, with generically étale fiber. Its trace is the trace of regular multiplication. Since tr(1)=2 is a unit, A=Z_p·1 ⊕ A⁰, where A⁰=ker tr is a free line. If x generates A⁰, Cayley–Hamilton says x²=Δ·1 for Δ=−Nm(x) nonzero in Z_p. Thus A≅Z_p[X]/(X²−Δ). Changing the generator multiplies Δ by a square unit, and every isomorphism preserves the trace, so this discriminant square class and its valuation classify A integrally. Write Δ=p^m u with m≥0 and u a unit.

The integral point-lift tree consists of A→Z/p^e for e≥1, with reduction maps. In the chosen coordinate it is the tree of solutions y²≡p^m u mod p^e. Its cardinalities and addresses obey:

* For e≤m the solutions are precisely y∈p^ceil(e/2) Z/p^e, numbering p^floor(e/2), independently of u.
* For e>m, odd m has no solutions, since a square cannot have valuation m.
* For e>m and even m, a solution requires y=p^(m/2)z with z a unit, and z²≡u mod p^(e−m). Thus there are no solutions when the unit is nonsquare, and exactly 2p^(m/2) solutions at every such e when it is square.

The tree always determines m: if the branches die, the last nonzero sampled depth, including the unique root modulo p⁰, is m. If the branches persist, the eventual plateau 2p^(m/2) determines m. The parity of m therefore determines the ramified versus even branches, and the persistent/vanishing decision in the even case determines the unit square class. For odd m, in contrast, both choices of Legendre symbol for u give **the same literal address sets and reduction maps at every depth**, not merely equal root counts. They are distinct algebras and even distinct rational quadratic fields.

The minimal repair is the sign of the normalized norm on the marked traceless line:

    χ( p^(−m) (−Nm(x)) mod p ).

It is independent of a change of line generator, distinguishes precisely the two cases missed by the lift tree, and is redundant in the even cases. Thus the lift tree along with at most one binary read classifies all such quadratic orders over a fixed odd prime. Without that read the ramified branches are indistinguishable for arbitrarily many initial levels as m grows, even among orders whose geometric generic fiber has just two points. Marking the line is also compatible with operators on the ambient two-dimensional lattice; splitting into putative scalar point lifts is not.

At the Pollock prime 3803 the double residue root is exactly the m=1 ramified case in the quadratic component after the other simple root is separated: there is one residue point at depth one and none at depth two. That finite observation alone sees the local discriminant depth, but no ramified unit sign. The trace-line recipe supplies a small concrete test for an integral comparison object: a reduced point-only construction must retain such a norm mark when stitching local comparisons. It proves neither geometric descent nor an arithmetic height inequality.
