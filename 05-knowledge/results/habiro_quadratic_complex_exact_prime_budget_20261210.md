# Exact witness-prime budgets for quadratic Habiro complexes over Q

[Gauss's simplicial realization](https://github.com/eliottcassidy2000/math/commit/e7221aae38dd373d70424dd86460541e45aece67) realizes every downward-closed exponent-three pattern by independent positive rational quadratic labels. Over \(\mathbf Q\) the **minimum number of rational primes that actually witness any exponent-three subfamily** has an exact combinatorial characterization. It is not just the number of maximal faces: an odd prime can carry two disjoint faces, but Hilbert reciprocity adds a parity budget at 2.

For a prescribed complex on \(r\) labels, make a schedule with the following rules.

1. Each odd slot contains one or two **pairwise disjoint nonempty faces**. A single optional dyadic slot contains at most four pairwise disjoint nonempty faces.
2. Every maximal face appears as a block in some slot (repetition across slots is allowed).
3. For each label, the parity of its number of odd-slot appearances equals its membership bit in the union of the dyadic blocks (zero if there is no dyadic slot).

Then the minimum number of nonempty slots is exactly the minimum witness-prime count over all independent positive rational realizations. The statement counts primes with an actual nonzero self-cup reading, not every conductor prime. It does not say that the same scheduling problem governs arbitrary number fields with invisible residue-degree places.

## Necessity from local squareclasses

For odd rational primes a nonzero self-cup \((a,-1)\) occurs only when \(p\equiv3\bmod4\) and the valuation of \(a\) is odd. There are two such ramified squareclasses, distinguished by the residue-unit sign. Partition the labels with nonzero self-cup into these two (disjoint) blocks. At 2 there are exactly four eligible squareclasses: the odd unit part must be \(3\bmod4\), with two possible residues mod 8 and two choices of valuation parity. Thus the blocks are as in rule 1. The local–global exponent test for independent labels says a subset has exponent three precisely if it is contained in one such block; this forces rule 2. Positivity removes real contributions, so Hilbert reciprocity for each \((a_i,-1)\) is exactly rule 3.

## Sufficiency by rational labels with private non-witness primes

Assign any distinct primes \(p\equiv3\bmod4\) to the odd slots. For label \(i\), let \(P_i\) be the product of its assigned odd-slot primes. Choose the valuation parity at 2 and the target odd residue modulo 8 from the assigned dyadic squareclass, or choose the trivial squareclass if it has none. The parity rule ensures that the target odd residue has the same mod-4 sign as \(P_i\). Choose a distinct private prime \(q_i\equiv1\bmod4\), with mod-8 residue adjusting that odd unit part to the target. At each assigned odd prime, prescribe also the unit residue of \(a_i=2^{\epsilon_i}P_iq_i\) after its factor \(p\) is removed so as to realize the designated one of the two ramified classes. All prescriptions concern invertible residues at pairwise coprime moduli, so CRT and Dirichlet produce the \(q_i\), avoiding the designated primes. The private primes enforce independence but do not witness any exponent-three singleton, since \(-1\) is square there. Elsewhere no new witness occurs. The local–global criterion gives precisely the desired complex and exactly its scheduled witness primes.

## Example: all singletons, no pairs

For \(r\ge4\), the complex consisting of \(r\) isolated vertices needs exactly **\(r-1\)** witness primes. Without the dyadic slot every singleton needs at least two odd appearances, so at least \(r\) odd slots. With the dyadic slot at most four singleton blocks use odd parity; the others need at least two appearances. Thus there are at least \(2r-4\) odd appearances, hence at least \(r-2\) odd slots plus the dyadic one. This bound is attained: assign four distinct singleton blocks to the dyadic slot, and make them the endpoints of two disjoint paths of odd-slot pairings whose interior vertices are the other \(r-4\) labels. Each path edge gives one odd slot containing its two singleton blocks. Endpoints occur once and interior labels twice, and the total number of edges is \(r-2\). No pair of labels ever lies in one squareclass block. This also illustrates why a plain cover of the maximal faces can underestimate the arithmetic budget.
