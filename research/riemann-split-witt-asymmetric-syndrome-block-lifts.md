# Asymmetric syndrome lifts can erase selected contacts at full fiber size

The [uniform doubling lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dbc08a89b02e490ef7b2eed493cdb45c474de29d/sources/split-witt-doubling-lift-preserves-named-contact-matching.md) preserves the contact matching of a mixed open/closed cube packing. Allowing unequal block sizes yields a sharper distinction: **at maximum possible fiber size, a contact in a largest block is forced, while every contact in a strictly smaller block can independently be kept or erased.**

Let the base packing C lie in the n-cube, have no pair at distance two, and have its distance-one graph a matching; isolated centers are the marks. Replace coordinate i by a block of m_i binary positions, each m_i a power of two. Let d=sum m_i and m=max m_i. A fiber over v∈C consists of lifts with block parity vector v. Among legal lifts its size is at most
```
F = 2^(d−n)/m.
```
There is a single construction attaining F over every base center simultaneously and realizing any prescribed subset of smaller-block contacts, together with all the largest-block contacts.

## Bound and rigidity

Fix all coordinates outside one largest block. A slice in that block has a fixed parity and pairwise distance at least four. Its open neighborhoods on the opposite shore are disjoint, so its size is at most 2^(m−1)/m. Multiply by the number of assignments of the other blocks at fixed parity to obtain F. At equality every slice in that block is a full open-perfect code. If v and w are base neighbors in a largest block, fix the actual coordinates outside that block. The two full slices have opposite parity, so each member of one meets exactly one member of the other at distance one. This proves the forced matching for every maximum-fiber realization, not only for the algebraic construction.

## Constructive freedom

Let G=F₂^(log₂ m). Give the m_i positions in block i distinct labels S_i⊆G (use all of G for a largest block). A lifted word X has syndrome σ(X) equal to the XOR of labels at its 1-positions, over all blocks. For each base center v choose τ(v)∈G and keep lifts of parity v with σ(X)=τ(v). On every parity fiber σ is onto: in a largest block, a two-position change produces every nonzero syndrome difference. Hence the fiber size is exactly F. No distance-two transition is possible inside it: such a transition would have to flip two distinct positions in one block, changing the syndrome. Between different base parity vectors a distance-two transition is excluded by the base distance-two rule.

A distance-one transition between v and w can only flip a position in their unique differing block i. For each lift it exists exactly when τ(v)+τ(w)∈S_i, and then it flips the unique position with that label. Thus one chooses the physical lane of a preserved contact, or chooses a difference outside S_i to erase it when m_i<m. Since the base contacts are a matching, these choices are independent. An erased base edge turns both full fibers into marks.

## Eight-cube witness

In the [22-center, 16-mark witness](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md), the three contacts are 51–179, 60–188, and 255–127. All flip the highest bit. Make that one block size one and the other seven blocks size two. Choose the only label on the short block to be 0 and assign syndrome difference 1 to those three base pairs. In dimension 15 all 22 fibers of size 64 are then isolated: 1,408 centers, all marked. This is an illustration of exact contact deletion at full fiber size, **not** an optimum for the unrestricted 15-cube.

When all block sizes are equal the matching is forced and the result specializes to the known symmetric lift; at unequal sizes physical labels, not just parity, determine which contacts can disappear. No claim on higher-dimensional unrestricted frontiers or arithmetic gluing follows.
