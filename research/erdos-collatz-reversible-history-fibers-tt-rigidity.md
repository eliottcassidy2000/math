# Reversing a Collatz step restores an automorphism, but introduces every TT degree

**PROVED** for the natural extension of the positive shortcut map. This develops the [TT selector model](collatz-truth-table-masked-selectors-split-surjection.md) and the [finite marking obstruction](erdos-tt-rigidity-collatz-finite-marks-obstruction.md). It does not prove Collatz or realize a group automorphism tower.

Let C(n)=n/2 on even integers and C(n)=(3n+1)/2 on odd integers. A history over y is an infinite backward chain x_0=y, C(x_(−j−1))=x_(−j). Give it the topology of agreement on a finite initial history. The reversible extension shifts (y,x_−1,x_−2,…) to (C(y),y,x_−1,…), with inverse dropping the first entry. Its projection to y intertwines the shift and C.

* If 3 divides y, the history fiber is a singleton: repeatedly double.
* If 3 does not divide y, the fiber has countably many isolated histories, dense in the fiber. Its derived set is exactly the histories that never meet a multiple of three. This derived set is a Cantor space.
* Even with y fixed and known, the Cantor part contains histories of **every truth-table degree**. A degree-preserving encoding uses at most four additional backward steps per input bit.

## Proof and explicit binary mask

The predecessors of u are 2u and, when u≡2 mod 3, (2u−1)/3. For a unit modulo three, traverse the doubling cycle modulo nine:
```
1 → 2 → 4 → 8 → 7 → 5 → 1.
```
At residues 2 and 8, the odd predecessor is also prime to three, so a binary choice between odd and even predecessors stays in the unit part. Any unit residue reaches one of those two in at most three doublings. Reach residue 5 in at most five doublings instead, and its odd predecessor is divisible by three. All subsequent predecessors of a multiple of three are its successive doubles.

A finite prefix which has already reached a multiple of three therefore identifies one isolated history. There are countably many such prefixes, and each unfinished unit prefix has an extension reaching residue 5 and exiting. Unit prefixes also extend to at least two different unit histories by branching at 2 or 8, so the closed unit-history subset has no isolated point. The fiber is compact because each level has at most twice as many histories as the preceding level, and compatible histories form a closed subset of the product of the finite level sets. Its prefix topology is zero-dimensional and metrizable. The nonempty closed perfect unit subset is therefore homeomorphic to Cantor space.

For the stronger effective claim, start at y. Double deterministically until first hitting residue 2 or 8 modulo nine, then use the next input bit to select one of the two unit predecessors; repeat. Encode a history as its backward branch word (zero for doubling, one for an odd predecessor). The first n bits of the branch word require at most n input bits. Conversely the first n input bits require at most 4n bits of the branch word, since each decision takes at most four backward steps. Both are bounded, computable oracle reads and give the desired TT equivalence. This is an explicit dynamical counterpart of keeping named data in the [TT rigidity source's mask](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md); it is not an application of its global order theorem.

## What a reversible encoding still needs

There is no equivariant choice of one history over every positive state: if a section s obeyed s(C(y))=shift(s(y)), then injectivity of the shift and of the section would force C to be injective. But C(1)=C(4)=2. In particular the passage from a noninvertible orbit system to a genuine automorphism has introduced an essential choice, not removed it. Its forward attraction question still projects to exactly the original Collatz question: each fixed terminal history window eventually agrees with the alternating lifted orbit iff the base eventually enters 1 ↔ 2. This is attraction, not finite-time arrival upstairs. A bijection cannot send a point outside that lifted cycle into it in a finite number of steps. A tower proof would have to control that projection and its positive-height mark, not just exhibit an invertible model.
