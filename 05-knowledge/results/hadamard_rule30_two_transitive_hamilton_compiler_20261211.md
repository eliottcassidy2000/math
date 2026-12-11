# A Hamiltonian-path compiler for the Rule 30 two-wing tournament age

Apply [Weil's universal finite two-wing embedding](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019) to the Chan–Pak problem. A fixed narrow wing gives a finite, exact integer transfer. A two-vertex narrow wing by itself already reaches every odd total through 24,105 except 7 and 21, on at most twelve vertices. This coverage is finite; the transfer theorem is all-order.

## What must be remembered

Let \(A\) be a transitive spine in its order and \(B\) a transitive wing of \(m\ge1\) vertices. A mask at a spine vertex records which \(B\) vertices beat it. In each Hamiltonian path, read the \(B\)-vertices in a permutation \(\pi\) and partition the spine into \(m+1\) runs between or outside them. The order within each run is forced by transitivity. Every assignment of spine vertices to named runs gives exactly one candidate for this \(\pi\); checking the contacts is sufficient.

Scan the masks in spine order. For an interior run retain just three states: empty, occupied with valid exit, occupied with invalid exit. For its first allocated spine vertex, the incoming wing arc must be valid. Allocating a later vertex cannot alter that test, and overwrites the exit flag by the new contact. At the end, an empty interior run is accepted only when its consecutive wing vertices are directly joined in the path direction. The first run needs two states: empty and valid exit can be merged since neither requires an incoming test or prevents acceptance. The last run needs only empty versus occupied for its incoming test; either is accepted. Thus there are at most \(4m!3^{m-1}\) states in a block-diagonal integer matrix representation, with one block per \(\pi\). It computes the count in \(O(m\,m!3^{m-1}|A|)\) arithmetic operations with sparse transitions. In particular, the two-vertex wing uses at most 24 states, independent of spine length. A nonnegative transfer is essential here: premature pruning of an invalid exit would drop an entire valid class whose later contact repairs it.

## Exact repeated-mask fibers

For a fixed mask, the operator that allocates the current vertex to one particular run is an idempotent (it either rejects the first contact or sets the same flag on every repeat). These operators commute across runs, because their contact tests and writes use disjoint state slots. Their sum is the mask's transfer. For a run of \(r\ge1\) identical masks in an arbitrary fixed surrounding word, expand into the products of the individual idempotents and their complements. Each such product projects onto a simultaneous 0/1 eigenspace. The count is therefore exactly
\[
H(r)=\sum_{i=1}^{m+1}c_i i^r,\qquad c_i\in\mathbb Z.
\]
The top coefficient is nonnegative: the top spectral projector is the product of all individual nonnegative assignment maps. For a two-vertex wing the all-order possibilities for one repeated physical mask are consequently in the integer span of \(1,2^r,3^r\). This distinguishes repeatable radix behavior from a purely numerical fit and applies at any insertion site, not just as outer padding.

## The finite count and the remaining target

The [replay](../../03-artifacts/scripts/hadamard_rule30_two_transitive_hamilton_compiler_20261211.js) scans all four-mask words of lengths 0 through 10, and independently compares 2,077 cases with subset Hamilton DP across widths one, two and three. With width two it finds 19,876 distinct counts total, all odd counts up through 24,105 other than 7 and 21, and 24,107 is absent from this finite bank. At spine length at most 8, the corresponding initial coverage ends at 2,591. These bounds refer to the stated bank, not minimal tournament order in the full class.

Masks 0–3 use bit \(i\) for the arc \(B_i\to A\), with all other cross arcs pointing to \(B_i\). Literal spine words are:

- 49: \((1,0,2,1,2)\).
- 63: \((1,0,0,1,2,2)\).
- 343: \((1,0,1,2,0,0,0)\).
- 10,007: \((2,1,3,2,2,0,0,0,0)\).
- 10,009: \((1,3,3,2,0,1,1,0,0)\).

Under the two-wing universality theorem all these words have actual finite induced realizations in the same infinite Rule 30 board. Ordinal sums preserve the two-transitive partition and multiply Hamiltonian counts. Thus the usual prime/\(7p\) reduction stays entirely inside this age: \(49,63,343\) have just been supplied there, and realizing each required prime rail inside the age would prove Chan–Pak. The fixed two-vertex wing is a concrete candidate search language for those rails, but its finite prefix and repeated-mask eigenvalues do not prove arbitrary-height selection.
