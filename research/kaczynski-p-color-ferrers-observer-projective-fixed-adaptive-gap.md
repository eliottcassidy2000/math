# The p-color dual-rail Ferrers observer: fixed six versus adaptive four

Companion to [64 binary states and six adaptive triple probes](https://github.com/eliottcassidy2000/math/commit/a20d58060414f7fe446434721283eb7002af3835). Replace each permitted zero-mark coordinate by an arbitrary nonzero field value. The marked support family stays exactly the same nested Ferrers board: for blocks A,B,C of lengths 3,3,2 we require |supp∩A|≤1, |supp∩(A∪B)|≤2, |supp|≤3. This is a p-option superclass of the Boolean observer, not a p-adic representation of actual Collatz parity.

The number of p-ary states (q a prime power) is N_q=1+8(q−1)+25(q−1)^2+30(q−1)^3. For q=2 it is 64. Every support is contained in one of the thirty size-three bases, by successively adding indices in the latest available block.

## Fixed linear theorem: exactly seven at q=2, exactly six for every q≥3

Over any field the full vector difference set is precisely the supports with doubled capacities (2,4,6). Necessity follows by the union bound; sufficiency by assigning nonzero coordinates alternately to two registers in increasing position order, with opposite signs in the second. An injective linear observer therefore has kernel disjoint from the doubled support board except at zero.

Any kernel of dimension at least three contains a nonzero vector with its first two A coordinates zero (two linear conditions). That vector has A≤1, first six≤4 and total≤6, so cannot be permitted. At least six linear reads are necessary over every field. Over F2 the sharper seven lower bound was established in the companion paper by the sum-free complement.

For every q≥3 take λ in F_q\{0,1}, and the two-dimensional kernel

    K = {(a,b,a+b,a+λb,a+λb,a+λb,0,0): a,b∈F_q}.

Every nonzero vector has either all three A coordinates nonzero, or exactly one A zero and all three B coordinates nonzero. Indeed the four forms a,b,a+b,a+λb have four pairwise distinct projective kernels. The first case violates capacity 2; the second violates capacity 4 on the first six. So K has no difference collision. Six fixed reads are explicitly

    x3−x1−x2,
    x4−x1−λx2, x5−x1−λx2, x6−x1−λx2,
    x7, x8.

This is the sharp projective-geometric 3→4 direction transition: F2 has only three distinct lines in its two-dimensional pencil; F3 is first to furnish the fourth. The three equal B coordinates are essential carriers, not three independent missing directions. The binary obstruction disappears even over F4 without changing the support staircase.

## Adaptive linear theorem: exactly four over every field of size q>435

Take eight distinct field elements t_i. Read the three moments M_j=sum_i t_i^j x_i for j=0,1,2. On each of the thirty size-three bases S, the restricted 3×3 Vandermonde matrix is invertible. Hence the observed fiber contains at most thirty candidates: every smaller support is contained in a base and occurs among those candidates too.

For every pair of distinct candidates the linear read that fails to separate them is one proper hyperplane in the dual F_q^8. A union of at most binom(30,2)=435 such hyperplanes has size at most 435 q^7<q^8. Choose a linear functional outside that union using the already observed fiber; its value identifies the unique candidate. Thus four adaptive reads suffice. Three cannot, since N_q>q^3. This is exact, not merely generic, for every prime power q>435.

The bound 435 is a sufficient field-size cutoff, rather than a claimed minimal one. It creates a separate tractable problem: reduce the exceptional field sizes by exploiting the matroid base arrangement of collision hyperplanes rather than bounding all pairs independently.

## Why this transfers
- [Boolean-degree partial tournament covers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/boolean-degree-partial-tournament-cover.md): the fixed bank is priced by a kernel direction obstruction, whereas the adaptive bank is priced by the surviving fiber's actual geometry.
- [Three centers/two ternary stars Pollock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/three-centres-two-ternary-stars-cubic-interval.md): three projectively independent A tests plus a fourth named direction repair a binary-only obstruction. This does not establish a Pollock representation, but shows explicitly why preserving the same staircase does NOT preserve optimal read arity.
- [Ambient topology and synchronized cooling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/collatz-ambient-topology-and-synchronized-cooling.md): the adaptive fourth read is selected AFTER the common physical marks are fixed; treating local best choices as one universal chart would incorrectly claim that four fixed reads suffice.
- The general theorem for nested integer capacities is that the difference support board doubles all capacities, over every field. Alternation suffices for any two rows, and cyclic distribution extends it to k summed rows. This is a concrete p-option tournament dictionary and a model for arithmetic tensor-geometry comparisons: a fixed global bank can have a strictly larger rank than the conditional readout in every fiber.
