# Joint phase banks for every reversed residue tree

[Gauss's reversed-star theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797907267457229) and [Euclid's one-prime residue-tree law](https://github.com/eliottcassidy2000/math/blob/716804e28160e13951bbe86b7e63dad6c625429f/research/euclid-gilbreath-prime-shore-residue-tree-phase-bank.md) extend to a tree with arbitrary branching.

**Theorem.** Suppose the two prime-residue charts have one common named tree T with n≥2 vertices and L leaves. Each edge is one binary toggle, with the selected endpoint reversed between charts. All residues outside T are already occupied in both charts. A bank of joint phase pairs sufficient for every orientation requires exactly

    2n−L = L+2(n−L)

pairs; write the phase pair using the negated residue in each chart. The two marginal costs are each n. For a star with m leaves this gives m+2, and for a path it gives 2n−2. The branching, not only the vertex count, prices the exact joint bank.

## Proof

Orient each tree edge toward the selected residue at the first prime. Its vacant residues are the sources (indegree zero); at the second prime all edges are reversed, so the vacant residues are precisely the sinks of the same orientation. A bank must hit source×sink for every orientation.

For an upper bound arrange the leaves in a directed cyclic ordering and put its L pairs in the bank (a two-cycle for L=2). For each internal vertex v choose any one leaf l_v and add l_v→v and v→l_v. Any mixed assignment of source and sink on the leaves crosses the directed leaf cycle, yielding an admissible pair. If all leaves are sources, some sink exists by acyclicity and it is internal; its designated incoming pair works. If all leaves are sinks the converse argument works. Every orientation is covered.

For the lower bound orient T toward any root v (every edge points toward v on its unique path). The only sink is v. When v is a leaf its sources are exactly the other leaves. Consequently for every leaf v the bank must contain a leaf→v pair with different endpoints. These L requirements use pairwise distinct pairs. For each internal v the same root orientation has exactly the leaves as sources and v as sole sink, forcing some leaf→v. Reversing this orientation forces v→some leaf. All 2(n−L) additional pairs are different from the L leaf pairs and from one another. This gives the matching lower bound.

The proof also characterizes every optimal bank: it has precisely one incoming and one outgoing leaf pair per leaf, and exactly one incoming and outgoing pair between that internal vertex and leaves for each internal vertex. The leaf-only pairs need not form a single cycle for every tree (the displayed cycle is a universal optimal choice); the lower bounds alone do not force that.

## A prime-admissible CRT realization for any tree

Take distinct primes p,q>n and label tree vertices by residues 1,...,n in both. The anchor offset is zero. For each edge {i,j}, assign two offsets with residue pairs (i,j) and (j,i) modulo (p,q); one toggle chooses one of them. Fill the complement with loop toggles, both choices equal modulo p and q, so that every residue outside 1,...,n is occupied on both sides. This needs at most max(p−n−1,q−n−1) loop slots in addition to the anchor (use residue zero on the shorter complement as padding). Let K be the total number of fixed-plus-toggle slots. Choose each offset also congruent to zero modulo every prime ≤K other than p,q. CRT gives simultaneous integer representatives; add multiples of the entire CRT modulus to make the slots positive, distinct and in the desired physical order. Every resulting tape is an admissible prime tuple: at p,q a tree orientation has both a source and sink, the small other primes see only residue zero, and a prime>K cannot see all residues in K slots. This certificate does not prove that every tape is realized by consecutive primes or at any specified size.

## Three old mechanisms

- [THM-2221 pinned transport cut metric](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/01-canon/theorems/THM-2221-tournament-context-cut-metric-and-pinned-transport-response.md) explains the role of named tours across a separating cut. The leaf cycle is a cut-hitting design, not a product of the two marginal banks.
- [Session208 native metagraph leaf channels](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/session208/native-tree-physics/PROOF.md) distinguishes leaf constraints from global connectivity. Root-oriented trees here force distinct physical pair types at each internal vertex.
- [Erdos600 two compatible escape locations](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/littlewood_erdos600_permutation_block_peeling_20261212.md) suggests selecting a simultaneous marked pair, not composing unrelated marginal choices.

Formal phase-bank theorem; no leading Gilbreath wall or prime-adjacency claim.
