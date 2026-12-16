# The Sudoku join idea gives a three-state tournament frontier

The [Sudoku offset guide](https://github.com/archie-mckenzie/subexponential-sudoku/blob/main/docs/offset-algorithm.md) retains exact column–digit requests instead of the fact that two separate bands each passed. In the [two-hub tournament archive](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/chanpak_two_hub_constructor_20261209.md), the analogous issue is which marked endpoints are still able to join the spine. Here is a general exact separator and a mod-nine obstruction on this restricted class.

Suppose \(T\) is an n-vertex tournament and a set of k named vertices is supplied whose deletion leaves a transitive tournament. Then the **exact number** of directed Hamiltonian paths can be computed in \(k!\,3^{k+1}\operatorname{poly}(n,k)\) bit operations, and in particular in \(2^{o(n)}\) time if \(k=o(n/\log n)\). This does not claim such a small set exists in arbitrary tournaments, nor that finding one is free.

## The exact join state

Fix one of the \(k!\) orders in which a path visits the exceptional vertices. This opens k+1 gaps along the path. List the transitive remainder in its unique increasing order, and assign its vertices one at a time to one of the gaps. Inside each gap the order is forced. For each gap keep:
1. empty;
2. nonempty with its current last vertex allowed to exit to the next exceptional vertex (or to the end of the path);
3. nonempty with its current last vertex not allowed to exit.

Appending a vertex to an empty gap must check the arc from its left exceptional vertex if one exists. Appending to a nonempty gap is always allowed internally by transitivity and simply overwrites the exit state using the new last vertex. At the end, require allowed exits on nonempty gaps. For an empty internal gap, check the arc from its preceding to its following exceptional vertex; the end gaps can be empty without any condition. Thus a transfer over \(3^{k+1}\) named states counts every allowed allocation exactly once. Every Hamiltonian path has exactly one exceptional order and one allocation, so summing the counts gives the result. Integer widths stay polynomial in n (even unrestricted allocation counts have \(O(n\log(k+1))\) bits, and the final value is at most n!). A consecutive run of transitive vertices with identical directions to the exceptional vertices repeats the same transfer and can be powered exactly.

The difference from a black-box marker is that **state names identify how a partial object can later be completed**. An undifferentiated count of the nonempty gaps is not a sufficient separator. When \(k=1,2\) this recovers the familiar one- and two-hub endpoint bookkeeping; it does not replace the constructive interval problem in Chan–Pak.

## A concrete modulo-nine failure, on identical vertex order and feedback size

On \(m\ge3\) vertices start with the transitive tournament \(1<\cdots<m\) and reverse just the arc between 1 and m. Its count is exactly
\[
 H=1+2^{m-2}.
\]
A path avoiding the reversed arc is the unbroken increasing order. A path using \(m\to1\) chooses which of the \(m-2\) ordinary vertices occur before m and which after 1, with each side increasing, and every such choice is valid. Removing the marked vertex m makes the remainder transitive.

Consequently \(m=3\) and \(m=9\) have counts 3 and 129, equal mod 9 because 2 has order six mod 9. Pad the first by six ordered singleton vertices, all with forward interblock arcs. This preserves its Hamiltonian count and gives both examples full order nine with a supplied one-vertex feedback set. Thus a mod-nine count read loses information even in a sharply tractable tournament family. This explains why the Sudoku solver does not use a single modulus to certify the final answer, and is separate from the [balanced six-defect collision in the exponent marker](https://github.com/eliottcassidy2000/math/blob/4d5712fc3233b0dfd333ade23fc54adcf170d3ee/research/sudoku-offset-digit-banks-and-mod-nine-ghosts.md).

The Collatz parallel is exact at the interface level: the [modular clock ledger](https://github.com/eliottcassidy2000/math/commit/79cbca0756f184c36863c5e96f665552529dd774) can certify an affine residue transition without fixing a first crossing. A modular count or a residue address is useful to filter states, but a certified descent still needs the marked integer height. No reduction of universal Collatz descent or the whole Chan–Pak realization problem follows.
