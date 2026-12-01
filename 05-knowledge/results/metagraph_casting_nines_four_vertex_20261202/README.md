# Casting out nines can erase an entire metagraph branch

In the [persistent Catalan bundle](../metagraph_catalan_persistent_bundles_20261201/README.md), stay and switch counts \(a,b\) give
\[
W(a,b)=\begin{pmatrix}a&b\\b&a\end{pmatrix}.
\]
The decimal digit sum is congruent to the number mod 9 because \(10\equiv1\pmod9\). Thus \(8+9\) has exactly the checksum of \(8+0\), entry by entry. Even the two walk eigenvalues \(17,-1\) reduce to the same residue \(8\). The important question is whether both alternatives occur in actual tournament data.

## Same source, same size, identical checksum, different reachability

Yes: **at every order \(n\ge22\)** there is a single source converse pair with one target of split \((8,9)\) and a different target of split \((8,0)\). Keep the wings, padding, and entire source unchanged from the persistent-bundle construction. Only the middle target core changes. Its require-both-ends counts are exactly:

| Width | Source core | Target with split \((2,1)\) | Target with split \((2,0)\) | Reflected target of latter |
|---:|---:|---:|---:|---:|
| 6 | 92 | 42 | 84 | 196 |
| 7 | 1336 | 188 | 2458 | 8604 |

The two doubly pinned complementary source masks for the new target are \(491,747\) at width six and \(10405,22730\) at width seven; the reflected target has none. The recognizable degree bands and the unique path seams from the preceding note make the products exact. Unequal splits with \(b=9\) and \(b=0\) also certify that the target converse pairs are distinct; an isomorphism, even after exchanging representatives, would have to preserve the unordered split \(\{a,b\}\). Both endpoints are still genuinely paired under converse because the outer cores are unchanged.

With \(r\) width-eight wings on each side, this gives
\[
(2^{2r+1},3^{2r})\quad\text{versus}\quad(2^{2r+1},0)
\qquad(n\ge16r+6).
\]
The first differing ternary digit of the switch entry is at place \(3^{2r}\): reduction mod \(3^k\) agrees exactly for \(k\le2r\). No composition of the marked transfer matrices mod \(3^{2r}\) can recover the missing entry. On the integer level, the corresponding two-step switched-return count changes from \(2ab\) to zero. This is a same-source, same-size counterexample to reading reachability from the checksum, not a counterexample to Chan–Pak. It complements the [earlier 9-versus-27 precision calculation](../chanpak_weierstrass_reduction_levels_20261118/README.md), which concerns a different observable, a Hamiltonian count polynomial.

## Four vertices supply the smallest endpoint-pinned deletion gate

The fixed path \(0\to1\to2\to3\) leaves the three tiling bits \(02,03,13\). Axis reflection swaps \(02\) and \(13\) and fixes \(03\). On at most three vertices the axis fixes every tiling, so the two reflected target counts cannot differ. With four vertices, pin the first and last vertices of the target and enumerate every pair of source and target masks. The complete set of local pairs is
\[
(0,0),\quad(1,0),\quad(0,1),\quad(1,1).
\]
Examples in the lexicographic mask convention:

| Source | Target | Reflected target | Local counts |
|---:|---:|---:|:---:|
| 0 | 7 | 7 | \((1,1)\) |
| 1 | 6 | 3 | \((1,0)\) |
| 1 | 3 | 6 | \((0,1)\) |
| 2 | 1 | 4 | \((1,1)\), via different witness masks \(6,3\) |

Here mask 1 is a directed triangle feeding a sink; mask 4 is its converse, a source feeding a triangle. The reflected targets in the selector row have rooted complements from those opposite classes. One route accepts the triangle/sink class and the other does not. Inserting two identical copies of a four-vertex core symmetrically at the internal seams keeps the palindromic target and its recognizable boundaries. The \((1,0)\) copies delete the switch channel exactly while leaving the stay channel unchanged; \((1,1)\) copies pass both. This is a literal four-vertex realization of the two alternatives, at every order from 30 in the \(8+9\) example. Unlike the changed-middle-target proof, the four-vertex selector changes the source as well. The operations here are rooted concatenation (coordinatewise multiplication), not the addition law of the digit-sum checksum.

One related Hamiltonian-count fact has a separate meaning. The strong four-vertex class (mask 2) has five tilings and is rigid, hence has five Hamiltonian paths. (Automorphisms act freely on Hamiltonian paths, and their order divides \(4!\), so it must divide \(\gcd(5,24)=1\).) This is the factor-five block in the [prior Chan–Pak reduction](../chanpak_weierstrass_reduction_levels_20261118/README.md). In an ordered join it multiplies the Hamiltonian count by 5. Modulo 9, \(5\equiv 2^{-1}\), so joining this block reverses one factor of 2 **on the checksum of an integer**, not on the actual number of paths. More generally its powers run through every unit modulo \(3^k\): \(5\equiv-1\bmod3\) and \(v_3(5^{2m}-1)=1+v_3(m)\) by the binomial expansion (cubing adds exactly one to \(v_3(z-1)\) when \(z\equiv1\bmod3\), and raising to an exponent prime to 3 leaves it unchanged). Thus four vertices can calibrate any invertible checksum, but cannot recover the branch erased by casting out nines.
