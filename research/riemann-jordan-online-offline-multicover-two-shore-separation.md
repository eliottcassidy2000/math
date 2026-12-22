# Offline versus online multicover: an unbounded separation in the arbitrary-support fault law

Continues Euler's [shared interval law](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md) and the independently derived arbitrary-lie extension [here](https://github.com/eliottcassidy2000/math/blob/763407bdc30fc52af3adebcd3188965add2d4e20/research/riemann-jordan-shared-interval-arbitrary-mixed-fault-law.md).

For arbitrary supports let M_s(e) be the optimum of the online s-multicover game charging only successful queries: choose an unused name, adversary either announces erasure (at most e total) or supplies its full support, stop when coverage is at least s everywhere. Offline K_s(e)=max over <=e deleted names of the minimum s-cover. Always M>=K, with equality for intervals by greedy exchange.

**Exact extension:** for t silent tuple lies, e announced erasures, no rereads, singleton alternatives at a common baseline, and at least 2t+e+1 readers of each coordinate, optimal decoding cost is e+M_(t+1)(e)+t. Upper: play optimal online multicover, then repair by discarding globally identified bad names, at most t extra successful queries; all stages together incur at most e erasures. Lower: on baseline answers, use an adversarial policy forcing at least M successful reads before a (t+1)-cover. After M−1 successes there is a deficient coordinate with ≤t reads. Erase remaining allowance, then for the next t nonerased queries reply with the singleton alternative (on that coordinate alone). Both admissible inputs are compatible with ≤t lies. This requires another success and yields the exact lower bound. The baseline policy is applicable to every adaptive decoder since its initial choices on baseline transcripts are a multicover strategy. If it stops before cover, singleton ambiguity already defeats it.

## The two-shore family

For k≥3, take 2k physical names partitioned A and B into shores of k each. Registers are pairs (P,Q) with P a two-element subset of A, Q a two-element subset of B. The support incidence is exactly the four names P∪Q. Each register has 4 readers, so t=e=1 is feasible.

Write a,b for the number of distinct successful names on A,B. The minimum coverage of any register is
    max(0,a−k+2)+max(0,b−k+2).
Consequently a double cover is achieved iff a=k or b=k or a=b=k−1 (or a superset of these).

Offline K_2(1)=k: after any single deletion select the other entire shore, and no set smaller than k covers. Online M_2(1)=2k−2:
* Upper: query A until exhausted or there is an erasure. If none, finish at k. If the erasure occurs after j≤k−2 successes, query all B (j+k≤2k−2). If j=k−1, query k−1 B. All B queries succeed because the erasure is spent.
* Lower: the adversary erases the first query that would complete either shore; before that all queries succeed. If no such query is attempted, the only double cover is a=b=k−1, costing 2k−2. If attempted, the erased shore already had k−1 successes and will remain incomplete; a double cover then needs at least k−1 successes on the other shore. Thus 2k−2 is unavoidable.

The actual mixed-fault decoder therefore needs **2k attempts**, versus the incorrect offline extrapolation k+2, with absolute gap k−2 unbounded and asymptotic ratio 2. This is not a failure of greedy contiguous-interval geometry: the supports of this four-reading incidence are arbitrary, and cannot admit a linear order making all supports intervals when k≥3, by the proven separation.

Reinterpretation as tournaments: label the two shores by distinct vertices, and registers by an edge of either complete shore, in Cartesian product. Each read chooses a vertex and returns its entire named incident strip. Equivalently this is the Cartesian product of two triangle-receipt families at k=3, yielding 9 four-labeled bipolar registers; at k=4 exactly 36. Directed orientation of the two shores does not change these supports, and is NOT reconstructed by this quotient. The 2-shore read model is a new exact obstruction to importing the line multicover theorem without geometric hypotheses.

## Archive crosswalk

- [Prescribed-center square-sum subdivided stars](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md): density-one shared root port banks; here a port is shared across a complete shore and an erasure can disable that entire preferred route, even though another offline bank survives.
- [Witt one-ray joint height recursion](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/witt_one_ray_joint_height_interval_algorithm_20261215.md), [abstract-structures](https://github.com/eliottcassidy2000/abstract-structures/commit/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb): all residues must lift simultaneously, rather than each local pair independently; here a single strategy must navigate every erasure, not merely have some cover for each fixed deletion.
- [Gilbreath nonuniform dyadic two-batch bank](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/gilbreath-dyadic-interval-banks-nonuniform-rounds.md): the exact 23 versus 24 comparison distinction arises from actual legal geometric queries; arbitrary Cartesian shore supports lack that interval structure, so the quantifier swap changes the answer by a growing factor.

No claim about prime adjacency, actual arithmetic tensor rank or an absolute shtuka.
