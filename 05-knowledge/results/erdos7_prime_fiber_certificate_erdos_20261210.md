# Erdős #7: a sibling obstruction to eliminating prime powers

**Status:** PROVED finite reduction; OPEN for unrestricted odd distinct covers.
**Portfolio:** #25 remains the lead (arithmetic exposure after Haar approximation);
#7 is the second lane (exact full-fiber tests before distortion); #11 is a
wildcard (multiplicative-order obstructions to squarefree translates).

[Erdős #7 on Conjectures.io](https://conjectures.io/problems/erdos7-erdos-7)
asks for a cover by distinct odd moduli greater than one.
[Balister–Bollobás–Morris–Sahasrabudhe–Tiba](https://arxiv.org/abs/1901.11465)
exclude the squarefree case. The recent [Dai–Li–Li–Yi preprint](https://arxiv.org/abs/2611.15110)
reports that the period of any such cover is divisible by 45 and its minimum
modulus is at most 9. The reduction here is label-sensitive, not another
modulus-only bound. The wildcard #11 has a substantially different bottleneck:
see [Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf).

## Sibling obstruction

Take any finite set of rules a_i modulo m_i and write m_i=p^{e_i}q_i
with p not dividing q_i. Call a set of p rules a compatible sibling tuple at
depth d if all e_i=d, their p-components have the same residue modulo p^{d-1}
and are pairwise different modulo p^d, and their q_i-components are jointly
compatible. The last condition is equivalent to
gcd(q_i,q_j) dividing a_i-a_j for every pair (generalized CRT).

Fix a positive integer h. If there is no such tuple at any depth d>h,
deleting all rules with e_i>h preserves the Boolean predicate of covering
every integer.

**Proof.** Work modulo the lcm of the original moduli. One implication is
monotonicity. If the retained rules leave a point uncovered, freeze its entire
p-free coordinate and its p-coordinate modulo p^h (or modulo the full
p-power if smaller). Every retained rule misses this entire fiber. A deleted
rule surviving on the p-free coordinate marks one node of the rooted p-ary
tree below the fiber, namely its p-adic prefix. If the deleted rules fill the
fiber, its root is full but unmarked. Pick a deepest full unmarked node with
no marked ancestor, starting from that root. It is not a leaf: a leaf can only
be full by a mark on its path. Each of the node's p children must be marked,
for an unmarked child would be a deeper full unmarked node with no marked
ancestor. Those p marks are jointly active on the frozen p-free coordinate
and are precisely a compatible sibling tuple at depth greater than h. This is
a contradiction. ∎

In particular, apply h=1 for successive primes. If the remaining system
admits an elimination order through all non-squarefree primes, it cannot be
an odd distinct cover, by the squarefree theorem. Deleting rules only removes
possible tuples, so greedily eliminating any currently eligible prime cannot
hurt. Pairs across different child boxes define a p-partite compatibility
graph; a p-clique in a common parent is the obstruction to this simple step.
No orientation is needed. The exact per-fiber version recursively promotes
a parent for a p-free coordinate only when *all* its children are full for
that same coordinate. Promoted holes or branches must not be inferred from
separate marginal counts.

## Hostile probe and next proof obligation

At p=3 the distinct moduli 9, 45, 63 with labels 0, 30, 42 give 0, 3, 6
modulo 9. The latter two labels are 0 modulo 5 and 7, respectively, so all
three children of the base residue 0 modulo 3 fill on the p-free chart
0 modulo 35. Change the last modulus and label to 225 and 51; the top digit
remains 6 modulo 9, but the q-components 0 modulo 5 and 1 modulo 25 conflict.
Now no p-free chart fills those three children. The local digit pattern alone
cannot tell the two cases apart. A compatible tuple is a necessary obstruction
to this deletion test, not a certificate of a global cover.

The next proof obligation is to bound the set of *p-free charts* where
promotions survive, rather than to exclude all tuples. Start at p=3 with
the 3² and 5 core indicated by the recent preprint. For a chosen tuple its
activation is exactly one CRT cylinder with mass 1/lcm(q_i). Deduplicate
equivalent cylinders and remove contained ones before pricing their union.
The critical question is whether the surviving base charts of the
squarefree skeleton can all be filled by these promotions under global
distinctness, and whether a directional-convex distortion estimate can use
these simultaneous, label-sensitive constraints. This note does not give
that estimate.

**Cross-connection.** Transfer the marked local digit-trie coverage predicate
from [the p-adic shell sidecar](higher_critical_order_padic_exact_shell_and_finite_test_20261210.md)
to the ordinary CRT rule trie, taking the p-free residue as a mark.
It preserves Boolean fullness after fixing the other coordinates and
discards arithmetic activation order. Thus it speaks directly to #7,
but is only a geometric input for #25, whose late hits require separate
arithmetic estimates.
