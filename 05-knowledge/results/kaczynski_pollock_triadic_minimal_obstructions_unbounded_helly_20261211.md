# All minimal triadic Pollock obstructions are full ternary trees

[Hadamard's six-shift jump](hadamard_pollock_triadic_all_order_correlation_six_shift_obstruction_20261211.md) is only the smallest circuit of the local support test. The complete list of cardinalities of inclusion-minimal zero-correlation sets is

    6, 10, 14, 18, ...

and **there is no finite Helly number**: arbitrarily large families have zero joint support although every proper subfamily has positive joint support. This concerns the centered Pollock shell's 3-adic even-valuation support, not unrestricted tetrahedral representations.

## Structural classification

For a finite set H of distinct shifts, zero correlation means all three possible first digits of x fail. The corresponding class of H modulo 3 is called a branch. Each branch fails in exactly one of two ways:

1. It contains shifts in two distinct classes modulo 9. A minimal failing branch of this kind has exactly two shifts (one in each of two distinct second-digit classes); call this a terminal pair.
2. All its shifts share one second digit. Strip the first two digits by the affine 9-adic descent. The resulting shift set has zero correlation, and the branch is minimal if and only if that descended set is minimal.

There is no failure for an empty branch or a singleton. Were a splitting branch larger than two, one could retain just a split pair; if a homogeneous branch were nonminimal, one could delete in its descendant. The three branches impose independent necessities because deleting a shift changes only its own branch. Conversely, a minimal terminal or homogeneous failure in each branch makes the whole set minimal: deleting a shift opens its branch and supplies a positive Haar contribution. Distinct shifts have finite separation depths, so this gives a finite recursion.

Thus every minimal obstruction consists of a rooted full ternary tree of failure nodes, with **two shifts at every terminal leaf**. Each internal node has exactly three children, and each nonterminal branch picks one second-digit class before repeating. If there are I internal nodes, there are 2I+1 leaves and 4I+2 shifts, with I≥1. Every full ternary tree of this kind is realizable by choosing its residue classes successively (distinct terminal digits and distinct leaves guarantee the shifts are distinct). Taking larger trees proves the infinite Helly assertion. In particular the six-shift example is one ternary fork with three pairs; replacing one pair by a homogeneous copy of six produces a genuinely minimal ten-shift witness.

## Exact finite-level enumeration

Let M_D(z) enumerate the inclusion-minimal obstructions among the residue subsets of Z/9^D, weighting a set of cardinality n by z^n. Use arbitrary distinct lifts of the given residues; this property is independent of that choice because no unresolved branch can have two shifts once all D digit pairs have been read. Set M_0=0. Then

    M_D(z) = [3·9^(2(D−1)) z² + 3 M_(D−1)(z)]³.

Indeed at each of the three first-digit branches, a terminal pair selects two of its three second-digit classes and one of 9^(D−1) leaves under each. A homogeneous branch chooses its one second-digit class and any minimal obstruction on the remaining depth. The choices are labeled by the first digit, so cubing counts every set exactly once. At depth one this is 27 z⁶. At depth D the largest possible minimal size is 2·3^D, attained by using a full tree through the last digit pair.

Rescaling P_D(z)=M_D(z/9^D) gives the compact recursion

    P_D(z)=[z²/27 + 3 P_(D−1)(z/9)]³.

For any fixed size n its coefficient stabilizes once D≥(n−2)/4 if the size is feasible, since this bounds the internal depth of a tree with n shifts. The probability that n independent Haar shifts form a minimal obstruction is n! times that stabilized coefficient (ties have measure zero). For example the six-shift probability is 720/19683. Thus the full-cardinality obstructions are not captured by small-set Gram data, or even by any fixed maximum order of positive subfamily tests.
