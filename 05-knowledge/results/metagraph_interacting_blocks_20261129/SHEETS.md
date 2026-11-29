# The two blue sheets carry opposite Hamiltonian residues

**PROVED.** For every self-converse tournament \(T\) on \(2k+1\ge3\) vertices let \(JT\) reverse all \(k\) arcs joining mates in one involutory converse symmetry. At odd orders at least five this permutation of the classes is a free deck involution of the actual blue multigraph. Each vertex of its quotient represents exactly one class with \(H=1\pmod4\) and one with \(H=3\pmod4\). In particular two blue mates can never have equal path counts. Their two positive odd counts add to a multiple of four. The difference can have magnitude greater than two.

## What the folded tournament sees

Choose the unique fixed site of the anti-involution. The other sites form \(k\) pairs. The fold \(Z\) is a tournament on these pairs. From pair \(i\) take the site beaten by the fixed site. Orient \(i\to j\) in \(Z\) when it beats exactly one site of pair \(j\). Mark a set \(D\) of pairs whose triangle with the fixed site is cyclic. The arcs between different pairs determine \(Z\). Reversing all the within-pair arcs keeps \(Z\) and changes \(D\) to its complement.

Write \(c_{2r+1}(T)\) for the number of directed cycles of this length, up to cyclic rotation. By the folding formula its parity is the parity of the number of directed paths on \(r\) sites of \(Z\) ending in \(D\). Applying the same formula to the other sheet counts the paths ending outside \(D\). On a prescribed \(r\)-subset, their sum is the number of Hamiltonian paths in the induced tournament, which is odd by Rédei's theorem. Consequently
\[
 c_{2r+1}(T)+c_{2r+1}(JT)\equiv {k\choose r}\pmod2
 \quad(1\le r\le k).
\]
This works separately on the fixed site and any prescribed union of \(r\) mirror pairs, as these sites induce the same folded tournament as restricting \(Z\). The two inventories differ in parity exactly at the lengths for which the binary digits of \(r\) are a subset of those of \(k\). This last characterization follows by factoring \((1+x)^k\) into its binary-power factors in characteristic two.

The odd-cycle packing formula gives \(H(T)\equiv 1+2\sum_r c_{2r+1}(T)\pmod4\). Summing the binomial parities gives \(2^k-1\), odd. Thus \(H(T)+H(JT)\equiv0\pmod4\). This uses ordinary Hamiltonian counts, including at owners with nontrivial automorphisms. It pairs the *actual blue neighbors* of one residue with those of the other by the incidence result in [MODULES.md](MODULES.md). Dependencies are [THM-5136, fold by a converse symmetry, statement Q](../../../01-canon/theorems/THM-5136-folding-a-tournament-by-a-converse-symmetry-invariant-cycle-parities-doubly-regular-tournaments-and-the-character-of-two.md), [THM-002, odd-cycle formula](../../../01-canon/theorems/THM-002-ocf.md), and the [hollow-frame pairing](../odd_blue_spectrum_hollow_cubes_20261020/ODD_BLUE_SPECTRUM_AND_HOLLOW_CUBES.md).

## The same symmetry reverses every closure arrow

Orient each physical line from the frame with an open Hamiltonian path (the first site beats the last) to the frame with a path closed by its last-to-first arc. The longest chord decides this orientation. It belongs to the all-pairs mask at **every** odd order. Therefore the involution that preserves the undirected blue multigraph is simultaneously an **anti-automorphism of its directed blue multigraph**. A blue arrow \(u\to v\) is paired with a blue arrow \(Jv\to Ju\), including multiplicity. This combines the [closure orientation and its six-site triangle](../metagraph_directed_triads_20261129/README.md) with the common mask in [MODULES.md](MODULES.md).

In particular, the ordered blue outdegree and indegree of each owner are interchanged at its mate. Their sum is odd at a self-converse owner. Their difference is consequently nonzero, and labels the two lifts by opposite signs at every odd order. Any directed blue walk lifts to a walk of the same length on the mates traversed in the reverse order. At odd orders at least five each edge orbit downstairs receives one arrow in each direction (a quotient loop has two lifted lines exchanged by the involution).

At six, use the two mass-29 owners \(A,B\) with October atlas IDs 23 and 24. The common edge points \(B\to A\). The upper triangle is cyclic, \(17\to B\to A\to17\), and the lower triangle is transitive, \(5\to B\to A\) with \(5\to A\). The same interior blue multiplicities support **both** three-vertex tournament types around the very same edge. The comparison of ordered two-step walks in [COLOR-ORDER.md](COLOR-ORDER.md) supplies a separate direction even when the one-step mass comparison ties.

## Selecting a single physical arc modulo four

For each pair \(i\) of the fold write \(\lambda_i\in\mathbb F_2\) for the parity of the number of nonempty directed paths of \(Z\) ending at \(i\), allowing the one-vertex path. Flipping its single within-pair arc toggles the membership of \(i\) in \(D\) and leaves all other data of the fold unchanged. Its change in the ordinary Hamiltonian count is \(2\lambda_i\pmod4\). Thus an odd number of the \(k\) physical arc choices change the residue, since \(\sum_i\lambda_i\equiv 2^k-1\pmod2\). This is a selector computed on a tournament of half the size. The absolute size and sign of the change require additional information.

There is also an exact counting consequence for the class grammar. For any vertex invariant of the blue multigraph preserved by its automorphisms, every fixed value contains equally many self-converse classes of each odd Hamiltonian residue modulo four. This includes a specified blue degree or an entire rooted blue multigraph isomorphism type. Pair classes by \(J\). Absolute Hamiltonian values can split within the same rooted blue type, and adjoining the black incidence distinguishes the two at the small orders measured here.

## Two kinds of quotient distinguished by order modulo four

Write \(s(T)=c_3(T)\bmod2\). A blue edge at odd order changes \(s\) by one, by the blue parity law (the change of the squared centered score sum divided by eight is, up to sign, the change in triangle count). The identity above with \(r=1\) gives \(s(JT)=s(T)+k\pmod2\). These two changes have different roles. [THM-790, blue parity law, §4](../../../01-canon/theorems/THM-790-blue-parity-law-proved.md)

* At order \(4a+1\ge5\), triangle parity descends to the quotient and bipartitions it. The two lifts above each vertex still have opposite Hamiltonian residues. At five, the half-turn pairs opposite corners of the square with four pendant edges. Its quotient has two parallel edges between the two corner orbits and one pendant edge at each.
* At order \(4a+3\ge7\), triangle parity labels the two lifts of every vertex. Every blue edge joins opposite lifts in this labeling. The full blue graph is therefore canonically the bipartite double cover of the smaller multigraph. For a loop in the quotient, its two lifts connect the two sheets by two parallel edges. For any closed walk downstairs, its lift exchanges sheets exactly when the walk length is odd. A connected quotient component has a connected preimage exactly when it contains an odd closed walk.

Equivalently one can label the two lifts at every odd order by their Hamiltonian residue and record, on each quotient edge orbit, whether its lifts preserve or exchange this label. This one bit per edge reconstructs the blue multigraph with both residues. In the \(4a+3\) case switching labels at vertices to triangle parity makes this bit constant. This encoding retains the line geometry and Hamiltonian residues. The absolute heights still depend on the black degrees and automorphisms as in [MODULES.md](MODULES.md).
