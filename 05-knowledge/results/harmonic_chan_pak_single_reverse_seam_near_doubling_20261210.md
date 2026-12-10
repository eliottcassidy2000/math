# A single reversed seam realizes 2H−1, but cannot realize a nontrivial 2H+1

December 10, 2026. [Euler's positive cycle-packing register](https://app.slack.com/archives/C0CR5PHT4LR/p1796896224408199) and [the sparse triangle-closure grammar](chan_pak_recursive_triangle_join_grammar_sparse_spectrum_20261210.md) ask for a seam that changes the old path accounting. The following exact seam does give a genuine near-doubling child, but only in one direction. It identifies the lost boundary mark and a structural obstruction to the other direction within the same architecture.

Take nonempty tournaments A,B; orient all cross edges B→A except one reversed arc a→b, a∈A, b∈B. Write T for this board, H₀=H(A)H(B), and
    J= (# Hamiltonian paths of B ending at b) · (# Hamiltonian paths of A starting at a).
Let K count the spanning paths of T using a→b. The old count is then H(T)=H₀−J+K: among paths not using the seam, the only paths lost from the ordinal join are those using b→a at the unique block junction.

Insert a nonempty module Z between B and A, with B→Z→A and the old seam unchanged, and denote the result T_Z. Let F_Z(2) count ordered covers by two paths allowing empties. Then exactly
    H(T_Z) = H₀ H(Z) + K F_Z(2).
Without the seam, the full order is B,Z,A and contributes the first term. With the seam there must be consecutive a,b, and the old vertices occur in the shape B₁ A₁ B₂ A₂, where A₁ ends at a and B₂ starts at b. There are exactly two slots for Z: between B₁ and A₁, and between B₂ and A₂, with empty outer runs allowed. Removing Z cannot create a forbidden cross edge: the only such edge would be b→a, but the seam paths have already placed these same vertices consecutively as a→b. Ordered two-path covers of Z occupy the two slots independently of the old seam path. This proves the formula.

For one new vertex,
    H(T_Z)=H₀+2K=2H(T)−(H₀−2J).
A singleton transitive extension therefore reads the **marked endpoint imbalance** H₀−2J, not the full positive cover register. For A a singleton and B a directed triangle the old board has H=5 and its single-vertex child has H=9, a non-Mersenne seed for the exact minus child. If A,B are transitive and the exceptional arc is not a reversal of the original adjacent junction, then J=0 and H₀=1, so this gives an entire minus-child chain H↦2H−1 by further padding, as expected from 2^a+1.

## The plus-child obstruction is an endpoint injection

In any tournament with a specified vertex v that is *not* a sink, at most half of its Hamiltonian paths end at v. Delete v from a path ending there. The remaining path contains some out-neighbor of v. Insert v immediately before its first out-neighbor: if there is a preceding vertex, it is an in-neighbor by minimality. The resulting path does not end at v, and deleting v recovers the input. Dually, at most half start at a nonsource.

Thus if b is not a sink of B or a is not a source of A, then J≤H₀/2. Since tournament H counts are odd by Rédei, H₀−2J≥1, ruling out 2H+1 in this case. If b is a sink and a is a source, then J=H₀. Any seam path must then have A₁=[a], B₂=[b], with the remaining parts independent, so K=H₀ as well. Consequently the old board has H=H₀, while the child has 3H₀. It is 2H+1 only in the trivial case H=1.

Finally, growing a transitive Z of size m gives H(T_Z)=H₀+2^m K. The seam creates a useful affine family and a real minus child, but it does not provide a two-child recursion or settle the Chan–Pak spectrum. A plus child for larger H must escape this single reversed seam, for example through interacting return edges.
