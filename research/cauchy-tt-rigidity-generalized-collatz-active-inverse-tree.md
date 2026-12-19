# TT rigidity as a proof pattern: recovering generalized Collatz labels from the unmarked graph

The linked [TT rigidity proof](https://github.com/bjoernkjoshanssen/tt-auto/blob/968b04527849fc6e2e3b055f53733b6c06ae7fdb/TT_RIGIDITY.md) separates *reconstructing a coordinate from invariant tests* from *showing a process terminates*. Its masking lemma is unusually strong: it recovers the selector even for a mask chosen after the array is fixed. The useful transfer here is the same separation and the same burden on the observer: recover the mark from the unlabelled input rather than assuming an isomorphism preserves it. We use an exact finite observer rather than category or Borel selection. For the ordinary shortcut, inverse-tree rigidity is already reported in the [3-adic Collatz rigidity note](https://rstation.ai/problems/collatz/papers/363); the transfer below is a uniform theorem for other multipliers, with no assumption that 2 generates the unit group.

**Theorem.** Let m≥3 be odd, b∈{−1,1}, and d=ord_m(2). Suppose
```
gcd((2^d−1)/m, m)=1.
```
Then the directed graph of T(n)=n/2 for even n, T(n)=(mn+b)/2 for odd n, on the positive integers, has only the identity automorphism. More precisely, every active root's residue modulo m^k is recoverable from its unlabelled depth-D_k backward unfolding, where D₁=d and
```
D_(k+1) ≤ D_k + (m−d+1)d.
```
Here active means that its residue is in (b/2)⟨2⟩ modulo m. All other roots have the same infinite unary backward unfolding. The hypothesis holds for every odd prime multiplier p with 2^(p−1) not congruent to 1 mod p², whether or not 2 generates the units, and it also covers their prime powers. This statement is about graph symmetry, not forward descent, and does not exclude abstract nontrivial group automorphism towers.

## Exact, unlabelled predecessor observer

Put r=b/2 mod m. Every n has the predecessor 2n, and exactly when n≡r it has one further predecessor o(n)=(2n−b)/m. This integer is positive and odd when it exists, and therefore distinct from 2n. Use a tree unfolding, so that the same graph vertex may occur at different depths around a cycle. Until reaching the first branch, the only possible backward edge doubles the label. Consequently an active residue is read off from the first branch depth in {0,…,d−1}. If there is no branch at those depths the unfolding is unary forever. This proves the base assertion, with radius d to see the last potential branch's children.

Assume the observer already reads mod m^k at active roots. Bring an active n forward in its backward unfolding along its initial unary path of length at most d−1 until it reaches a branching root x≡r. If o(x) is active, both predecessor subtrees supply mod m^k residues. The even predecessor contributes the already known residue 2x mod m^k. Remove **one occurrence** of that number from the two-element multiset, retaining e=o(x) mod m^k, even if both readings coincide. The equation 2x=me+b now recovers x mod m^(k+1). This multiset step needs no claim that two subtrees with equal current readings are already distinguishable.

If o(x) is inactive, 2x is intrinsically the unique active predecessor. Follow it and the next consecutive unary steps to the next branching root 2^d x. Repeat only while the odd predecessor stays inactive. The odd-predecessor residues at the successive branch roots satisfy
```
o(2^d x)−o(x) ≡ 2x·((2^d−1)/m) mod m.
```
The right side is a unit and is unchanged at every visit, since x stays r mod m. The successive residues thus run through all m classes. The active set has d members, so at most m−d inactive visits precede an active odd predecessor. Apply the previous multiset decoder there and divide the known power of two back out mod m^(k+1). Including the initial at-most d−1 steps and the final predecessor read gives the displayed depth increment. This constructs a genuine observer on unlabeled trees, with no implicit choice of the even edge at an ambiguous branch.

A graph automorphism therefore fixes every active vertex, because its residues agree at every power of m. For an inactive positive n, its forward orbit reaches an active vertex: after enough divisions by two it reaches an odd number, and the next value has residue r. At the first active arrival, the preceding inactive vertex must be the unique inactive predecessor there (the doubling predecessor of an active vertex is active). Backwards within the inactive part each predecessor is unique. Thus the automorphism fixes n as well.

## What this rules out for the tower comparison

This is an explicit obstruction to a reduction that would read an unexplained permutation of Collatz vertices as the source of an automorphism-tower loop: there is no nontrivial permutation of the full directed graph even without assuming the Collatz conjecture. It does **not** obstruct a reduction using a different functor or marked carrier. In particular [the ordinary finite group tower comparison](https://github.com/eliottcassidy2000/math/blob/3e0623e56f136ff0f37728b4561f2cfc7c8fe65a/research/collatz-automorphism-loop-stable-retract-and-affine-obstructions.md) has a different loss of information at each canonical inner map; the fixed abstract D₈ phase is not a nontrivial automorphism of a Collatz graph.

In fact the same arithmetic family gives a positive-integer counterexample to any implication from rigidity to a single basin. At m=5,b=1 the condition holds (d=4 and quotient 3), so the whole directed graph is rigid. Yet both of the following are exact positive cycles:
```
1 → 3 → 8 → 4 → 2 → 1,
13 → 33 → 83 → 208 → 104 → 52 → 26 → 13.
```
This keeps the multiplier form, the positive domain, and an unmarked rigid graph fixed as hypotheses while the single-cycle conclusion fails.

A concrete new test case is m=7: d=3 and the quotient is 1. Only three of its six nonzero residues are initially recognizable by branch waits, yet every positive vertex is fixed. For m=9, d=6 and the quotient is 7, again a unit. In a Wieferich direction the translation on odd-parent residues can be trapped in a proper subgroup, so this observer's refinement step cannot be asserted there. Nothing here shows that trapped directions are flexible or that any positive orbit descends.
