# Two parity-register residue-star bank: a sharp two-tier fault budget

Use the [joint residue-star DNF dictionary](https://github.com/eliottcassidy2000/math/blob/68787ebfacafa2ef67835fd77d719ac41f619b52/research/littlewood-gilbreath-joint-residue-star-bank-dnf-exact.md). There are six common bits in two named 3-bit blocks. Use the 16 words with both blocks even as chart references, one chart per word. Each chart has a seven-vertex residue star; other residues are always covered. A phase tuple is eligible for a tape when it chooses an omitted residue in every chart. Distinct tuples only. Require at least lambda=e+1 eligible tuples per tape so that deletion of any e tuples leaves one.

**Theorem.** The exact minimum bank size for 1<=lambda<=27486 is

    B(lambda) = 16 lambda + 8 max(lambda, 2 lambda - 81).

In particular the 24-tuple bank scales exactly up to 80 erasures; at 81 erasures the minimum is 1976, rather than 1968. At 27485 erasures it is 878904. The full tuple inventory admits protection up to exactly 7381124 erasures; the optimal size beyond the displayed two-tier range is not determined here.

## Lower bound

Any tuple with a center serves a single reference word, requiring 16 lambda distinct such tuples.

Each leaf-only tuple is a coordinate conjunction whose subcube avoids the 16 reference words. As in the DNF dictionary, it must fully fix at least one block to an odd word. Focus on the 8 named single-violation families: choose one of the two blocks and its one of four odd patterns, while the other block varies over its four even words. These families are disjoint. No leaf-only tuple can serve points in two different families, since it fixes a specific odd block. So each needs at least lambda tuples.

A tuple serving all four points of a given family cannot fix any coordinate of the other block, since its even words take both bit values in each position. It must choose all its leaves in the fixed odd block. In the 16 charts the Hamming distance to that block's odd pattern is 1 in twelve charts and 3 in four charts. Thus precisely 3^4=81 distinct tuples cover all four points. All others cover at most two, because they fix at least one coordinate of the other block. Counting the 4 lambda required incidences, the number L assigned to this family satisfies 4 lambda<=4 min(81,L)+2 max(0,L-81), i.e. L>=max(lambda,2 lambda-81). Sum over all 8 families and add the separate center obligations.

## Matching construction

Reference words have 2^24 distinct eligible tuples each (distances 2 in six other references, 4 in nine); choose lambda of them.

For each odd block pattern, choose lambda of its 81 universal tuples if lambda<=81. Otherwise take all 81. For each outside bit i and value v, count the distinct tuples that use leaves only in the odd block and i, using i at least once and enforcing x_i=v. To be valid on the specified block+bit subcube, the available number of inner leaves is d_j=1 or 3, plus one outer leaf in charts whose outside bit differs from v. These eight charts comprise six with d_j=1 and two with d_j=3. The number of such tuples is therefore

    81 * 2^6 * (4/3)^2 - 81 = 9135.

Every tuple counted fixes the entire odd block, because otherwise the remaining incomplete inner and outer parity blocks could both be completed to even, impossible for a conjunction picking a mismatch at every chart. The sets for distinct outside bits and values are disjoint: they use exactly that outside coordinate and sign. Pair each tuple enforcing x_i=0 with a different one enforcing x_i=1, for 9135 pairs per outside bit and 27405 across the three outside bits. Each pair guarantees one extra eligible phase for **every** tape with the fixed odd block, regardless of the other parity. Select lambda-81 of these pairs to reach the lower bound for lambda<=27486. Tuples assigned to different odd block patterns are distinct because they completely fix that block and at most one bit elsewhere. In particular they cannot also be assigned to a different violated block. Tapes with both blocks odd get at least lambda from either of the two families. This establishes the full claimed range.

## Absolute capacity

The total eligible phase counts are constant in the three tape types. At a reference (even/even), there are 2^24 choices. At a single violation, the distance multiplicities across the 16 chart words are 1 three times, 3 ten times, 5 three times, giving 3^10*5^3=7,381,125. At double violation they are 2 nine times, 4 six times, 6 once, giving 2^9*4^6*6=12,582,912. Thus the complete bank can survive precisely 7,381,124 erased tuples. These are local phase choices, not a claim that all phase/tape pairs occur among consecutive primes.

## Archive transfers

- [Project03 robust complete-packet digit budgets](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/erdos-project03-one-two-erasure-raw-phase-budget.md): erasures concentrate in a named class, so each class needs its own robustness threshold; here the 8 odd-block families must each meet the incidence budget.
- [Berggren paired parity delay overlap](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/ramanujan_berggren_rank_one_parity_delay_overlap_law.md): two overlapping named intervals differ from a sum of individual waiting costs. Here each outer literal covers half of the witness family; complementary literals recover the whole family, not two independent redundant universal choices.
- [Physical Fermat phase cut gap](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/fermat_phase_physical_multipartite_cut_gap_20261214.md): distinguish distinct physical inventory from arbitrary abstract cut multiplicity; here exactly 81 universal tuples and 9135 per signed outer bit determine the two slopes.

This complements the erasure-protected reversed-tree banks (with leaf cut multiplicity) by showing an exact change of slope in a multi-chart parity code.
