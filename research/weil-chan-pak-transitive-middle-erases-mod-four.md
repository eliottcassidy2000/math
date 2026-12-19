# A transitive middle block erases the 3 mod 4 lane

Take a tournament Q, an ordered transitive block M on m vertices, and Q's converse in that order. Reverse any prescribed subset of arcs between a shore vertex and its twin; do not change other arcs. The mirror reverses M. For every m≥2, the **full Hamiltonian-path count is 1 mod 4**, regardless of the marked arcs. A single central vertex is genuinely different. This does not contradict [nontransitive or nested middle blocks](https://github.com/eliottcassidy2000/math/blob/0ee081c7ef4b4422f69e6e6de1435973f5ea08eb/research/chan-pak-strong-mirror-lifts-all-odd-residues.md), which have other internal path covers.

## Exact insertion law

Use the [return-word decomposition](https://github.com/eliottcassidy2000/math/blob/55ca10bdaf62c2aee8ec38b3ef1c817193f70941/research/weil-chan-pak-two-reversed-mirror-pairs.md). Choose a word of k distinct backward returns and its two ordered shore covers. There are d=k+1 intervening forward slots, of which b require a repair (their direct twin arc was reversed). A path is obtained by assigning each of the m central vertices to a slot. The vertices assigned to each slot must appear in their unique increasing order and every blocked slot must be nonempty. Thus the exact contribution is

    W(d,b;m) = sum_{i=0}^b (-1)^i binom(b,i) (d-i)^m.

In particular, for fixed shores and marks, H(m) is an integer linear combination of powers 1^m, 2^m, …, (k_max+1)^m. It has a constant residue mod 8 on each parity of m once m≥3: even bases vanish and odd powers depend only on the exponent's parity. More generally mod 2^s, for m≥s the sequence is periodic in m with period dividing 2^(s−2) for s≥3.

For the shore and two marks that gave 2,591 at m=1, the expression is exactly

    H(m)= −35 + 725·2^m + 392·3^m.

So m=3 gives 16,349 and m=5 gives 118,421, both 5 mod 8. These agree with a full Hamilton-path subset enumeration. The 7 mod 8 witness does not persist under transitive padding.

## Why 3 mod 4 vanishes

By [Grinberg–Stanley, §7](https://arxiv.org/html/2307.05569#S7), the path count is 1 plus twice the number of odd directed cycles, modulo 4. Mirror-paired cycles cancel, so it suffices to pair the odd cycles fixed by the mirror followed by reversal. If m is even no such odd cycle exists, since a reversing symmetry of an odd cycle fixes one vertex. If m is odd, let c be its unique fixed vertex. An individually fixed cycle uses c. It cannot stay inside the transitive middle, so it uses a backward return. Every backward return arc is itself mirror-fixed as a directed edge under reversal plus mirror, and an odd cycle reflection fixes exactly one edge. Thus this cycle uses exactly one backward return. It has one ordered run through M, going from the first shore toward the second and passing through c. Toggle both vertices of any one symmetric pair in M in this run. Insertion and deletion preserve all arcs by transitivity and the uniform shore attachments. The toggle is well-defined and fixed-point-free for m≥3. Hence the fixed odd cycles also cancel.

This separates the number of vertices in the middle from their internal order: size alone does not remove the residue obstruction. It gives no exclusion for the general Chan–Pak spectrum.
