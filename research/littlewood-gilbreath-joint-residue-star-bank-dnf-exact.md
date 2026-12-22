# Joint residue-star phase banks are exactly complement DNF covers

**Proved finite structural dictionary.** Extend [Euclid's residue-tree phase bank law](https://github.com/eliottcassidy2000/math/blob/716804e28160e13951bbe86b7e63dad6c625429f/research/euclid-gilbreath-prime-shore-residue-tree-phase-bank.md).

There are m common physical binary slots. At each chosen prime, the residue tree is a star with center 0 and leaves 1,...,m (these are abstract vertex labels; the actual anchor residue is outside the star). All other residues are covered by loops regardless of slot choice. In the j-th chart, let w_j in {0,1}^m be the tape that chooses all leaves. Thus the omitted vertices on tape x are:
- center 0 if x=w_j;
- otherwise exactly the leaves i on which x_i != (w_j)_i.

Let W be the set of distinct chart words w_j. Define c(W) as the minimum number of coordinate subcubes of {0,1}^m contained in its complement that cover the complement (zero if empty). Equivalently c(W) is the minimum DNF term count of the indicator of the complement, with literals in the physical coordinates.

**The exact minimum number of joint phase tuples is |W|+c(W).**

Proof: any tuple using a center hits at most the one word of that chart. Each w in W requires its own such tuple, and a tuple is always available: use centers in exactly the charts equal to that word and any differing leaf at every other chart. No all-leaf tuple hits a word in W. An all-leaf tuple is a conjunction of literals x_i != (w_j)_i, one for each chart; its feasible set is a subcube disjoint from W (or empty). Conversely for any coordinate subcube disjoint from W, in each chart pick a fixed coordinate on which the subcube differs from its word. The resulting tuple covers the whole subcube (possibly more points, but never a word in W). This proves both inequalities. Repeated chart words do not matter. Signs of actual translations simply negate these residue labels.

## Consequences

1. One word: c=m, bank m+1, the original star law.
2. Two words at Hamming distance b>=1: aligned a=m-b coordinates each contribute one single-literal subcube; the residual b coordinates have reference words 0^b and 1^b. For b>=2, a subcube avoiding both must require a 1 and a 0. The minimum is b, by covering the b one-hot words, attained by a directed cyclic successor cut test. For b=1 the residual complement is empty. The aligned-coordinate lower charges are disjoint: fix all differing coordinates to the first reference word and change just one aligned bit. These a witnesses need distinct subcubes, none of which covers any tape with all aligned coordinates fixed. Thus the joint cost is m+2 for b>=2 and m+1 for b=1. The fully reversed-star example is recovered when b=m>=2.
3. If W is a coordinate subcube of dimension d, c=m-d, by one literal for each fixed coordinate, sharp by its distinct single-coordinate violations.
4. If W is the product of even-parity codes on disjoint nonempty blocks of sizes d1,...,ds and f fixed coordinates, with any additional free coordinates, then

    c(W) = f + sum_i 2^(di-1).

A subcube misses W iff it fixes a wrong value at a fixed coordinate or fully fixes one parity block to an odd word. Indeed if neither occurs, each incomplete block can be completed independently to even, yielding a reference word. These elementary forbidden subcubes cover the complement. For each fixed coordinate, use a tape violating only that coordinate; for every block and odd word, use a tape violating only that block with that exact word. No subcube missing W can contain two such witnesses: it must entirely enforce one specific violation, and the witnesses have different violations. This gives the lower bound. All fixed values and parity targets can also be reversed.

For two independent three-bit even registers there are 16 charts, each marginal star bank has size 7. The exact joint budget is 16+4+4=24, not 7^16. Here 24 is genuinely derived by the two named block constraints, not an identification with any other occurrence of 24.

## Integer residue realization

This is not merely a relabeling of abstract star graphs. For any finite W choose one distinct prime p_j>=m+2 for each word. At it put the anchor at residue 0 and star center at 1, leaves at 2,...,m+1. Assign the two choices of bit i to its leaf or center according to its chart word. Fill every exterior residue by invariant dummy loops (the anchor covers 0; one may reuse a dummy slot across primes and add redundant loops where fewer are needed). Choose the number of dummy slots as max_j(p_j-m-2). Impose residue zero on all slot alternatives modulo all other primes at most the total number of selected offsets. CRT realizes these finite residue prescriptions as distinct positive, increasingly ordered integer slot options by adding suitably large multiples of the common modulus. Offsets are locally admissible for **every tape**: chosen primes have a tree, all other small primes have a common missing residue, larger primes have more residues than selected offsets. The dummy choices do not change the covered residue sets. Actual simultaneous or consecutive-prime occurrence of all tapes is a different question and is not claimed.

## Archive connections

- [July HYP-3811 quarter-tiling complement correction](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/hypotheses/HYP-3811-quarter-tiling-complement-H-sc-cover-coordinate-artifact.md): distinguishes physical tile coordinates from half-address covers. Here the DNF terms must be coordinate subcubes of the actual shared bits, not arbitrary affine subspaces.
- [Read-once tournament depth normal forms](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/nemenyi_polynomial_hierarchy_read_once_tournament_normal_forms_and_parity_control_20261212.md): minimum terms can be certified by an incompatible witness family. Here the exact term count equals a residue-phase budget, not a PH separation.
- [Three-register transversal parity Smith law](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/project-zeros-transversal-hypergraph-parity-smith-simplex.md): disjoint named parity blocks give exact independent charge directions; here violation witnesses give additive DNF cost, rather than the multiplicative Smith factors.

A finite local admissibility dictionary, not a proof of Gilbreath or a claim about arbitrary residue graphs.
