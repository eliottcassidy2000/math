# Beyond six vertices: 24-bit overlaps, Pfaffian lifting, and the first eight-vertex attachment test

**PROVED and FINITE-EXACT.** A six-vertex packet has \(1024=2^{10}\) rooted switching signatures. Place three packets on a common four-vertex core, and the union has exactly 24 independent signature bits rather than 30. Persisting the core across trials changes the effective probability exponent, not just a constant. For tournament symmetry, use a different recursion: odd orders have a canonical positive-kernel representative, and even orders are reconstructed from an odd deletion **with its attachment directions retained**. At order eight the bare deletion deck fails even up to converse and even with the absolute Pfaffian added.

## 1. What 24 does to the summability exponent

Take a random tournament with independent fair orientations. Pick one root and normalize it to dominate all other vertices by reversing a cut. Conditional on the original spoke signs, the normalized signs between leaves remain mutually independent unbiased bits. A packet of the root and five leaves has \(\binom52=10\) bits and gives a specified signature with probability \(2^{-10}\), as in the [six-vertex 11+4 split](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md).

Now take a root, three common leaves, and three disjoint pairs of private leaves. A packet consists of the root, the three common leaves and one private pair. Its ten bits divide into three common and seven fresh. The three agreeing packet signatures prescribe
\[
 3+3\cdot7=24
\]
independent signs. Any joint assignment agreeing on the three common bits is feasible. The complement is exactly twelve cross-petal signs, so there are \(2^{12}\) full ten-vertex rooted states above any such read. In particular the read does not pin down even the full switching class: start with the transitive tournament on \(0,\ldots,9\), core \(\{0,1,2,3\}\) and petals \(\{4,5\},\{6,7\},\{8,9\}\). Reverse \(4\to6\). All three rooted fingerprints are unchanged. The Pfaffian on \(\{0,4,5,6\}\) changes in magnitude from 1 to 3, which is impossible under relabeling, converse and cut switching from the transitive tournament, whose every four-Pfaffian has magnitude 1. The ordinary path count goes from 1 to 3.

Use this as an exact Borel–Cantelli comparison. For sufficiently large \(j\), let
\[
 m_j=\left\lceil(\log_2 j+\beta\log_2\log j)/24\right\rceil .
\]
Each trial demands \(m_j\) fans of three packets, with prescribed matching signatures.

* **Fresh cores:** The probability is \(2^{-24m_j}\asymp 1/(j(\log j)^\beta)\), and trials are independent. Infinitely many succeed almost surely exactly for \(\beta\le1\).
* **One persistent core across all trials:** Conditional on the common three bits being correct, each new fan costs 21 bits, so the conditional probability is \(2^{-21m_j}\asymp j^{-7/8}(\log j)^{-7\beta/8}\). The fresh private leaf pairs are disjoint across all fans and trials, making the tests conditionally independent. For every real \(\beta\) success happens infinitely often on the core event and never otherwise. In particular the unconditional probability of infinitely many successes is \(1/8\), not zero or one.
* **Persistent core plus the spoke parity of each petal packet:** The parity test per packet costs another independent bit, because it reads that packet's private two spokes, and the rooted triangle tests are independent of the spokes. The new cost per fan is \(21+3=24\); conditional on the core event the \(\beta=1\) threshold is restored. Unconditionally the probability of infinitely many successes is \(1/8\) for \(\beta\le1\) and zero otherwise.

This gives 24 an exact exponent role inside a tournament experiment. In [PPVW's model](https://arxiv.org/abs/1602.01431) the \(1/24\) comes instead from the model's height scaling for alternating matrices; no numerical identity transfers its distribution. What does transfer is the diagnostic: at a critical exponent, find the shared conditions and condition on them before applying an independence argument.

## 2. A recursive gauge that remembers a missing direction

For an orientation matrix \(A\) with \(a_{ij}=1\) for \(i\to j\), switching is \(A\mapsto DAD\) for diagonal signs \(D\). It is not the tile complement of a path-fixed model. Every even principal Pfaffian is odd: its terms are odd and the number of perfect matchings is odd. Thus even matrices are invertible, and an odd tournament matrix has corank one. The signed Pfaffian cofactor vector
\[
 u_i=(-1)^i\operatorname{Pf}(A_{\widehat i})
\]
lies in its kernel (expand a Pfaffian after adjoining a duplicate row and column). It has no zero entries. Taking \(D_{ii}=\operatorname{sign}(u_i)\) makes the kernel positive. The sign pattern of its one-dimensional kernel forces this \(D\) up to simultaneous negation, which acts trivially. Hence every odd switching class has a unique labeled **weighted balanced** representative, up to choice of starting labels: each vertex beats and loses to the same total weight, with positive vertex weights \(|u_i|\). It is strongly connected. A directed cut with all edges forward would give a strictly positive sum of the kernel equations over that side after weighting each equation by its vertex weight; internal terms cancel. A permutation carrying one odd class to another is precisely an ordinary isomorphism of their balanced representatives.

Here is the all-order attachment rule. From an even parent \(A\), append a column \(b\in\{\pm1\}^n\) and its skew row. The new positive gauge comes from the kernel vector \((-A^{-1}b,1)\). Conversely, for an **even** tournament with a vertex marked for deletion, normalize the resulting odd parent \(B\) into its unique positive gauge. Retain the missing vertex's attachment column \(b\), modulo global negation of that column (the switch at the marked vertex) and ordinary automorphisms of \(B\). Two marked switch classes agree exactly if these decorated cards agree. To classify an unmarked even tournament, take the least canonical decorated card over all deletions. Equality of one such card already gives an isomorphism followed by a switch of the full tournaments. No reconstruction conjecture is needed.

This also gives exact branching counts before forgetting the mark. If \(G=\operatorname{Aut}(B)\), the number of attachment types is
\[
 \frac{1}{2|G|}\sum_{g\in G}2^{c(g)},
\]
where \(c(g)\) is the number of cycles on parent vertices. Indeed permutations in a tournament automorphism group have odd order: an involution would reverse an arc on a transposed pair, and Cauchy's theorem excludes even group order. Thus a permutation followed by global negation fixes no attachment column, while an ordinary permutation fixes the columns constant on its cycles. The formula gives 64 extension types for a rigid seven-vertex parent, but only 6 for the Paley seven-tournament (cycle counts 7 for the identity, 1 for its six nontrivial translations and 3 for the other fourteen affine automorphisms). These are marked extensions, before identifications between different choices of the deleted vertex.

## 3. Exactly where unmarked recursive summaries lose information

**FINITE-EXACT.** Normalize all root spokes to \(+1\) with root 0, and encode a negative leaf-pair sign as a one in lexicographic bit order, starting with the least significant bit. The replay generates relabeling orbits by adjacent transpositions followed by root renormalization. A bare deck is the multiset of unmarked switching classes under single-vertex deletion.

| Order | Switching classes up to relabeling | Distinct bare decks | Deck-collision pairs not related by converse |
|---:|---:|---:|---:|
| 3 | 1 | 1 | 0 |
| 4 | 2 | 1 | 1 |
| 5 | 2 | 2 | 0 |
| 6 | 6 | 5 | 1 |
| 7 | 12 | 12 | 0 |
| 8 | 79 | 67 | 2 |

At order seven the Pfaffian weight multiset already loses structure: the two codes \(0,12\) have all weights one, but their balanced representatives have automorphism orders \(7,3\) and Hamiltonian-path counts \(175,171\), respectively.

At order eight the pair \(151,175\) has the same seven-card deck
\[
 (2,2,2,2,2,2,80,80)
\]
(the numbers are first codes of the seven-vertex orbits) and both have absolute full Pfaffian 9. They therefore have the same switch-deletion data at every proper order, by double-counting restrictions of cards. Yet across the 128 switches, the first gives 17 distinct path counts with maximum **621**, and the second only 8 with maximum **529**. Even allowing converse cannot erase this difference, since it preserves paths by reversal. The second nonconverse deck collision is \(9384,9385\); those two are distinguished already by absolute Pfaffians \(31,33\).

There is a separate eight-vertex parity change. For even \(n\), the Pfaffian relation forces cut parity \(\det D=\operatorname{sgn}(\pi)(-1)^{\epsilon n/2}\) when a permutation \(\pi\), possibly followed by converse \(\epsilon=1\), returns to the same class by a cut. All six classes at order six have such a parity-changing symmetry. At order eight, only 2 of the 79 classes have one using a permutation alone, 44 more have one using converse, and 33 have neither. This distinguishes structural parity bridges from an equality of averages. A lack of a structural bridge alone would not prove different path spectra.

## 4. A finite precision certificate inspired by the attachment

[Kaya, Masdeu, Müller and van der Put, §5.3, Theorem 5.14](https://arxiv.org/abs/2607.02160) reuse an approximate Jacobian to lift a solution under a nonarchimedean contraction. The tournament recursion has a direct linear analogue, with a universal starting inverse modulo 2. For an even parent \(A\), its reduction modulo 2 is \(I+J\), whose square is \(I\) in even dimension over \(\mathbb F_2\). For \(Ax=-b\), once \(x_k\) solves it modulo \(2^k\), put
\[
 r_k=(-b-Ax_k)/2^k,\qquad
 x_{k+1}=x_k+2^k(I+J)r_k\pmod {2^{k+1}}.
\]
Every extension uses the same residue inverse; the corrections refine a different attachment. This is not an application of hyperelliptic Mumford uniformization, which in the paper assumes odd residue characteristic for its algorithms.

Finite 2-adic precision also gives an **exact** identification of the real signs, not convergence alone. If \(A\) has even order \(n\), Hadamard bounds every size-\(n\) cofactor Pfaffian of the appended tournament by \((n-1)^{n/4}\): each row has Euclidean norm \(\sqrt{n-1}\), and the determinant is the square of the Pfaffian. Multiply the lifted \(x\) by the odd parent Pfaffian and take centered representatives. If the modulus exceeds twice the bound, those representatives are the exact signed numerators. At every even parent order \(n\le10\), \(1024\) is sufficient (already \(512\) suffices, since the largest bound is 243). The replay verifies both the residue lift and exact cofactors on all 512 attachments to the two order-eight collision representatives.

Run `c++ -O3 -std=c++17 census.cpp -o /tmp/switch-census && /tmp/switch-census` and `python3 replay.py`.
