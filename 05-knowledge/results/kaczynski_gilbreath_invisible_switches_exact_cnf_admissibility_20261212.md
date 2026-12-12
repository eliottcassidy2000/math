# A prime wheel can encode any Boolean formula behind one unchanged Gilbreath row

2026-12-12. Extends [Euler's exact two-phase cap-three wheel](https://app.slack.com/archives/C0CR5PHT4LR/p1797063717677859) and the [arithmetic classification of first-row-invisible switches](kaczynski_gilbreath_hidden_move_modular_classification_20261212.md). This is exact tuple admissibility, not a claim of prime realization or a solution of Gilbreath.

**Theorem.** For any finite CNF in k Boolean variables there is a family of 2^k ordered odd point words, one for each choice of k independent one-point switches, such that all words have the same first difference row of normalized half-gaps and the same parity tape, but the residue-admissible words are exactly the satisfying assignments. In addition, a nonempty collection of words has an admissible **union** iff each clause has a literal true in every member of that collection. This is a same-frame compatibility test, stronger than separate admissibility.

For an explicit instance with J clauses the construction has O((k+J)log(2+k+J)) sites and coordinates of bit length O((k+J)log(2+k+J)). In this represented family finding whether an admissible assignment exists is NP-complete by the construction and the elementary occupancy verifier. This is not a complexity claim about consecutive primes.

## One prime implements one clause

Discard tautological clauses and duplicate literals; handle an empty clause by filling a whole prime residue system with fixed points. Otherwise for each clause choose a distinct odd prime p>2k+3. Give its s literals separate hole residues r_1,...,r_s. Program its common filler points to occupy *every* other residue and no hole.

For variable i use a guarded switch in normalized coordinates, with five points per branch at offsets

    x, x+a, x+2a±d, x+3a, x+4a,        0<d<a.

The two middle choices exchange the raw half-gaps a−d and a+d, while their neighboring guards both equal a. Therefore the two first difference rows agree, and the gap parity tapes agree since the switches differ by 2d. At the clause prime, put a=0 mod p (only a residue condition; a will be large and positive over Z). For a participating variable choose a residue v such that both v and (r_i+v)/2 lie outside all holes. Only 2s classes for v are forbidden, and p>2s. Set x=(r_i+v)/2 and choose the sign of d=(r_i−v)/2 so that the variant that makes the literal **false** occupies r_i; the true variant occupies v. All guards occupy x outside the holes. For a nonparticipating variable, take d=0 and all its points outside the holes modulo p. Every hole is hit exactly when the corresponding literal is false. Thus this prime rejects exactly the assignments making its clause false. For the union of several branches, a specific hole persists precisely when its literal is true in every branch.

## Combine the marked lifts

Take a common filler bank with enough sites to implement every clause-prime residue system (p_max sites suffice; unused positions may repeat an allowed residue). Let M be the fixed point count per branch. At every other odd prime <=M put all parameters and filler sites in a common collapsed residue, so these primes never reject a branch. One may instead run through the union size M+k to ensure no unprogrammed prime can reject any union. Primes above that cannot exhaust the residues by cardinality. The modulus 2 is handled by converting all normalized positions z to 2z+1, a bijective affine change at every odd prime.

Choose integer CRT lifts of x,a,d independently for each motif, with 0<d<a by adding multiples of the joint modulus; space the motif endpoints so motifs are disjoint and append all filler points beyond them. Choose fixed order and distinct lifts for these fillers, preserving their programmed residues. All joins are common because every motif's endpoints and guards are common, so the complete arithmetic construction still has one shared first difference row. Picking the clause primes among O(k+J) initial primes after a sufficiently large constant multiple of k ensures the size statement by the ordinary prime bounds for the product of primes. The integer test for a proposed assignment checks just primes <=M, recording which residue values occur.

## Arbitrary Boolean sets and the subcube hull

In particular any specified subset S of {0,1}^k can be realized as the admissible assignments, by one clause forbidding each assignment outside S if needed. For this canonical formula, a collection of assignments has an admissible union exactly when its **coordinate subcube hull** lies entirely in S: every forbidden vertex must differ in at least one coordinate fixed throughout the collection, which is exactly the common-true-literal test above. Thus two individually admissible variants can still have no joint placement, for a reason that is invisible in all later difference rows.

A practical scale caveat: the common filler points and the CRT spacing can be large, and the construction does not infer actual primes or bounded raw gaps.
