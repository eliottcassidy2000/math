# The general adaptive lower bound and when repeat windows attain it

Use the indexed odd-coefficient [cyclic Lucas observer](https://github.com/eliottcassidy2000/math/blob/f2885beb1ee1dddbd2cd84c66b9ac58f9f4f1de3/research/ramanujan-gilbreath-cyclic-lucas-sharp-adaptive-slab.md). The carrier has N=2^m sites, each report gives the entire indexed tape on a translate of the submask set A, s=|A|, and q=N/s. Distinct physical starts only. Allow e whole-report errors and f flagged erasures in total. Assume s≥2e+f+1; below that, even reading every start fails.

**Every adaptive strategy needs at least (e+1)q+e+f reports.** Let h be the number of consecutive 1 bits of the depth mask starting at the most significant bit in the m-bit representation.
- If 2^h≥2e+f+1, the lower bound is sharp.
- When e≥1, already **2^h≥2e+f** suffices under the standing s bound.
- Thus for N=16 and depth 13, two wrong reports cost exactly eight adaptive queries, versus ten fixed. This mask has four physical aliases for each indexed window, not five, and uses the second case.

## Lower bound: spend the faults in order, not at the same physical report

Return an erasure on the first f queries, then clean zero reports on the zero tape. At termination every site must have e+1 nonerased reads, since otherwise a tape with a different value only there can fake the zeros with at most e lies. Let t be the query at which the last site first reaches that threshold, so t≥f+(e+1)q. Choose a site x newly reaching the threshold. Replay through t−1; from t onward always return the tape with a single mark at x. On this branch the marked tape spent e lies in its earlier hits; the zero tape stays admissible until it has received e+1 marked reports from t onward. Even if every later query hits x, the first certain answer cannot be before t+e. The first f erasures are shared on both tapes. This proof does not assume a tiled strategy.

## Upper bound when enough distinct starts read the same indexed window

The translate stabilizer H={u:A+u=A} has size 2^h. Indeed every subgroup of the cyclic dyadic group is the multiples of a power of two. To stabilize A it must be contained in A (which contains 0), forcing all the high bit positions spanning that subgroup into the mask. Conversely those high bits being present makes membership in A depend only on the lower bits, so this subgroup stabilizes A.

Choose one of the clean tilings from the complementary-bit partition. Each of its q blocks has 2^h distinct physical starts yielding the **same indexed window**; the sets of these starts are disjoint across blocks. On each block read until one whole reported word appears e+1 times. This word is right, and every read beyond the e+1 agreeing reports is a wrong word or a flagged erasure. Across all blocks this costs at most (e+1)q+e+f, and no single block needs more than 2e+f+1 slots.

If 2^h=2e+f and a block exhausts its slots without a word appearing e+1 times, that block must contain all f erasures and all e errors, and its true word has exactly e votes. Because e≥1, there are at most two distinct candidates for that block. All other blocks are now clean and can be read once if unread. Even if we budget e+1 reads for each other block, the count with one final query is
```
(2e+f)+(q−1)(e+1)+1 = (e+1)q+e+f.
```
If there are two candidates, a site where their words differ has s≥2e+f+1 available starts. Exactly 2e+f already used starts through that site arose from the exhausted block; the other tiling blocks were disjoint from it. A spare query through this one site is clean and selects the entire word. This is the mixed-fault analogue of using one disputed incidence rather than rereading a whole overlap.

This is a theorem for distinct physical starts with a specified symmetry group, not a claim about the prime-2 wall or actual higher polynomial apices beyond their indexed odd support.
