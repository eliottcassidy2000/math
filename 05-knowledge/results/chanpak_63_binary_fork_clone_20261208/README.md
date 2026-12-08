# The 63 fork: an all-order obstruction, a marked repair, and a reusable minus branch

The [binary pentagon selector criterion](../chanpak_pentagon_run_factorial_20261208/README.md) asks for both children 2m−1 and 2m+1 with retained continuation. At m=63 these are 125 and 127. The sources are not interchangeable. We combine the [earlier one-parent obstruction and alternate 45-base lift](../chanpak_waves_20261113/README.md), the [old persistent 125/127 window](../center_126_new_interface_20261116/README.md), and the [signed apex cut ledger](../marked_move_cut_calculus_20261208/README.md). The new tests allow *all* apex contact sets, and the finite reductions cover arbitrary order in the statements below.

## 1. The role of six

\[
63=2^6-1=(2^3-1)(2^3+1)=7\cdot9,\qquad
2\cdot63+1=127=2^7-1,\qquad
2\cdot63-1=125=5^3.
\]
At exponent six, both primes of the Mersenne term were already present (3 at exponent 2, 7 at exponent 3); this is the exceptional [Zsigmondy](https://arxiv.org/abs/math/0409540) rung for the base-2 difference sequence. Numerically it is also the first legal height on the tripling row 7→21→63. Neither fact by itself causes the tournament obstruction. The physical mechanism below is a contact cut with a single shared departure.

Use the integer address a=(H−1)/2. A minus move appends 0 to a in binary, and a plus move appends 1. At H=63, a=31=11111 in binary. The induced step to H=127 gives a=63=111111, and the continuation we found can append arbitrarily many zeros. It cannot append another 1 while keeping the whole current source. In this construction six ones are a literal finite-lived seed for a change of rule, not a repeating plus state.

## 2. The original induced substrate cannot reach 125 at all

**Result.** No H=125 tournament contains an induced H=63 tournament. The H=127 tournaments containing an induced H=63 tournament have, after leading/trailing transitive singleton padding is stripped, the following form: one of two converse H=63 strong cores, plus one apex with a unique cut on each labelled core. Neither resulting H=127 strong core is contained induced in an H=255 tournament. Thus the plus branch cannot be repeated even by adding several vertices and keeping that original 127 induced.

Here are the reductions and finite receipts:
1. Strong components are totally ordered and their H counts multiply. The known absence of 7 and 21 leaves 63 as the only nontrivial component of an H=63 tournament: if split into proper factors, one of those two absent factors would be required. The [Busch lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) H≥5^((n−1)/3) for a strong order-n tournament bounds the strong 63 core by order 8. The pinned [complete order-eight atlas](https://github.com/eliottcassidy2000/math/blob/e42efb712986613af94481e9f57253f1f6bef4b7/05-knowledge/results/actual_hamilton_multiplicities_20261021/session24-multiplicities/n8_classes.csv) has exactly two entries with H=63, both strong, so a smaller one cannot exist (pad by sources to order eight).
2. An induced strong 63 core must stay in a single strong component of a bigger tournament. If the full count is 125, all its proper factors are at most 25, below 63; if the full count is 127 this follows from primality. Induced monotonicity forces the component containing the core to have the full count. By Busch it then has at most ten vertices. Therefore at most two added vertices need checking, and any smaller case can be padded to order ten for the test.
3. In row-outmask notation the two H=63 cores are (16,5,17,7,74,31,175,63) and (2,16,3,23,165,79,31,111). Call them A and its converse up to relabelling. Per base, ten first-vertex cuts pass the monotonic test H≤125, and each has 512 possible second cuts. None gives 125. At 127 the allowable two-addition hits are just the unique actual cut (outmask 23 on A, outmask 15 on the converse) padded by source/sink singleton. The counts are exact: with the 127 cutoff there are eleven first cuts per base, and four two-step receipts per base, all padded versions of the same strong core.
4. Every proper factor of 255 is at most 85. A strong 127 core in an H=255 witness must be in a component with the full count, whose order is at most eleven. From each of the two strong order-nine 127 children this again allows at most two added vertices. The entire search gives no 255. The code directly checks the input row masks against exact Hamiltonian DP. Completeness of the fundamental 63-core list is supplied by the pinned atlas, not by a scan over one-parent trees.

The cutoff searches exploit the nonnegative apex-cut expansion: deleting the last-added vertex cannot raise H. Consequently a prefix already above target cannot recover after another induced append. Leading or trailing singleton padding of the original source does not evade any obstruction, because preserving the whole source preserves its strong core.

## 3. A physical marked plus move with a reusable minus *after* it

Let A be the first 63 core above. The successful apex x beats U={0,1,2,4} and loses to B={3,5,6,7}. The only U→B arcs are 4→3 and 4→6. **They share tail 4.** An old path can cross from U to B at most once. An old path has one legal slot for x plus the number of such crossings (by the endpoint and cut-transition count). Among the 63 old paths, 59 cross and four do not. They give 118+4 paths by legal insertion. There are five additional paths where deleting x leaves an illegal consecutive pair, namely
\[
384675120,\quad538467120,\quad675384120,\quad738465120,\quad753846120
\]
with x=8. This gives a literal bijection for the plus seed: two positions for each old bridge path; the unique legal position and a different one of the first four listed orphans for the four bridge-free old paths (pair the lists in lexicographic order); the last orphan is the extra distinguished path. The enumeration is not the reason the first 122 are counted: those are distinguished by a physical slot and invert by deleting x. The finite orphan table completes the seed.

Now replace x by t>=1 identical external contacts in a transitive block X_t. Appending a copy after the older copies keeps those contacts fixed. Between consecutive visits to X_t a path must go X→U, cross U→B, and then go B→X. The shared tail 4 forbids more than two visits. One-visit schedules number 127; the two-visit schedules number 63, since H at t=2 is 253 and exactly two nonempty ordered two-run fillings exist for a two-site transitive block. For general t the two-visit fillings are the 2^t−2 proper nonempty subsets of X_t used in the first run, with both lists in increasing order. Therefore
\[
H_t=127+63(2^t-2)=1+63\,2^t,\quad t\ge1.
\]
This is a genuine all-order physical **2H−1** continuation: 127→253→505→1009→⋯, with the same named cut. It works on the converse as well after reversing paths. To give an explicit set bijection, pair all 127 one-run schedules by a fixed table with two copies of the 63 two-run schedules and one extra star. Use the two copies as the empty and full subset labels, with proper subsets read directly from the path. The path set is then star plus 63 copies of the t-bit cube, so adding the next clone duplicates the cube but keeps a single star. This is a bijection of physical path sets with a fixed finite table for the boundary cases; it is not claimed that deleting the newest vertex implements that same bijection on every boundary path.

More generally for any fixed contacts allowing only one or two visits to a transitive clone block, if the schedule coefficients are A_1,A_2, then
\[
H_{t+1}=2H_t-(A_1-2A_2).
\]
The exact signed digit that can be reused on an unchanged interface is controlled by that intercept, not by the first jump alone. Here the first jump was +1 but every further clone is −1.

## 4. Two binary children by changing a port, and a quantified failure of reuse

Instead of keeping A fully induced, keep the seven-site card obtained by removing vertex 5. It has H=37. With the other vertices in their original order, vertex 5 has outmask 31 on this card. Change only its contacts to old vertices 2 and 4. These four cases are:

| Flip contact to 2 | Flip contact to 4 | Count |
|---:|---:|---:|
| no | no | 63 |
| yes | no | 127 |
| no | yes | 73 |
| yes | yes | 125 |

Thus a single old comparison realizes the plus child (a **different** 127 from the induced one), and two old comparisons realize the minus child. No one-arc flip on either original 63 core gives 125 (all 28 checked per core), so two is sharp for an edit on the same vertex set. At least one old comparison must change by Section 2, but seven old vertices and every comparison between them survive. Reading the square as a count rule, the isolated gains +64 and +10 have mixed correction −12. This is precisely the nonuniform marked-contact effect the [run-factorial note](../chanpak_pentagon_run_factorial_20261208/README.md) says an unmarked re-association cannot supply.

Neither replacement wins immediately in a proof of reusable two-child witnessing. For the displayed rewired 125, no witness of 249 or 251 contains it induced; for the rewired 127, no witness of 253 or 255 contains it induced. In each case the child must put the strong order-eight source into its full-count component (proper factors are smaller than the source count), and Busch bounds that component by eleven. The replay checks up to three additions, with the same monotonic pruning. One can rewire again: changing the marked vertex to outmask 34 on the H=37 card gives 249, so the negative result is specifically about **keeping the previous tournament induced**, not about reachability with a reset. A narrower algebraic ready-state invariant or a moving-core rule might still avoid it.

This is the useful shape of the fork: an all-order no-go for the induced minus at 63, a literal one-vertex plus that switches into a repeatable minus ray, and a small nonuniform two-arc reset that gives both sibling counts but does not yet give both reusable states. It advances a local mechanism, not the universal Chan–Pak conjecture. Replay: node verify.cjs.
