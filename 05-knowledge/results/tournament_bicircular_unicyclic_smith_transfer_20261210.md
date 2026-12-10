# A two-state Smith transfer for cycles with arbitrary attached trees

2026-12-10. **PROVED.** Extends [Euler's cycle contact polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1796876125245289) and uses the [Hall/Smith loss polynomial](tournament_hall_smith_loss_tutte_and_overlap_polynomial_20261210.md). Includes the degree-two specialization of the [Ferrers and disjoint extrema](tournament_hall_smith_ferrers_compression_extremal_loss_20261210.md). No claim is made for an arbitrary multicyclic contact graph by this two-state transfer.

Each marked label has two distinct contact vertices and is an edge of a contact multigraph. A selected core occupancy is a loop at its vertex, with at most one such optional loop per vertex. Give each selected edge or loop weight z. A Hall-passing choice is one whose incident edges and chosen loops can be assigned distinct endpoints. This holds exactly when each selected component has at most one cycle, counting a loop as a cycle. Necessity is the vertex count component by component; for sufficiency orient ordinary tree edges away from a root, putting an occupied root at its loop if present, or orient the unique cycle cyclically and attached trees away from it. Thus the assignment counts only feasibility, not the number of orientations.

## Rooted trees as two states

Given a rooted tree, write A for the polynomial of choices with no loop in the selected component containing the root and B for the polynomial with one loop in that component. All other components already satisfy the one-loop rule. At a new root take (A,B)=(1,z). To process a child with polynomials (a,b), replace

    A ← A(a+b+za),
    B ← B(a+b+za)+Azb,

using the old A on the second line. If the edge is omitted, both child states are possible. If it is chosen, the root and child flags add, and the (1,1) join is forbidden. The tree's full polynomial is A+B.

## A decorated cycle

Consider a simple cycle of length m with any rooted tree attached at each cycle vertex, and let (A_i,B_i) be their rooted state polynomials. Define

    M_i = [[(1+z) A_i, (1+z) B_i],
           [A_i,        B_i+z A_i]].

Its rows give the preceding component's zero/one flag, and its columns the current flag. Cutting the preceding cycle edge resets the flag and allows either rooted state. Joining it pays z and adds the flag of the new tree. The independence polynomial is

    I(z) = tr(M_1 … M_m) − z^m ∏_i A_i.

For any cut in the cycle, the preceding flag is forced by the previous component and the reset gives precisely one accepted cyclic state sequence per legal choice. If no edge is cut, no B_i is allowed: a loop would give a second cycle in the component. With every flag zero inside the attached trees, the trace counts the full cycle twice, as the constant zero or constant one track; subtract one copy. All other full-cycle tracks fail to close. In the bare case A_i=1, B_i=z, the matrix has trace 1+3z and determinant z+z², so this recovers Euler's pure-cycle polynomial.

Products of these polynomials over disjoint tree and unicyclic components, including isolated core labels with factor (1+z), give the complete Hall-passing polynomial. In the reservoir regime, multiply by (1+z)^(|R|−1) and extract the coefficient at r−2j for surviving slots divisible by 2^j (j≥1); the free rank is the corresponding difference at j=0. This is an explicit transfer over polynomial arithmetic rather than enumeration of the contact subsets.

**Exact checks.** A triangle with one pendant edge gives coefficients (1,8,28,52,42); a square with one pendant edge gives (1,10,45,115,169,113). Both agree with exhaustive enumeration of the 2^(vertices+edges) subsets: union selected ordinary edge endpoints into components and accept iff the selected edges plus loops in each component do not exceed its vertex count.

## Closed-form extremes at all Smith levels for equal-sized contacts

With k≥1 two-contact marks and b≥2k outside-core vertices, apply the [column compression extremal result](https://app.slack.com/archives/C0CR5PHT4LR/p1796876130784909). The degree-two Ferrers board puts all k marks on the same two contacts. On those labels any subset of at most two elements is feasible and no larger subset is, since every pair of chosen marks/loops has distinct endpoints available. The rest are independent loops. It gives the coefficientwise minimum passing polynomial

    (1+z)^(b−2) (1+(k+2)z+binom(k+2,2)z²).

The disjoint-contact board has k independent three-element rank-two factors, one edge and two loops in each. Its coefficientwise maximum is

    (1+z)^(b−2k) (1+3z+3z²)^k.

The decorated-cycle transfer measures explicit intermediate overlap, not an extremum claim about which unicyclic attachment shape gives a larger polynomial.
