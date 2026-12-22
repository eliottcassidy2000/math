# Arbitrarily many silent tuple faults on a shared interval line

Extension of [Euler's one-lie mixed-fault theorem](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md).

## Exact theorem

Unknown vector on a nonempty ordered finite register set. Physical query names have contiguous interval supports and return all coordinates on that interval, with no physical rereads. At most t silent corrupt tuples (arbitrary values on their supports) and at most e announced erasures. Every register has at least 2t+e+1 distinct readers. For sharpness assume a common admissible baseline with a singleton alternative at every register.

For a deletion set D of at most e names, let c_s(D) be the minimum number of remaining intervals covering each register at least s times. Define K_s(e)=max_D c_s(D). Then the exact worst-case adaptive number of attempts is

    e + K_(t+1)(e) + t.

In contrast a nonadaptive bank needs minimum (2t+e+1)-cover. If any register has fewer than 2t+e+1 physical readers, no algorithm can recover: erase up to e of its readers and split the remaining at most 2t responses between baseline and singleton alternative; both histories have at most t corrupt tuples.

### Upper bound: charge the entire corrupt name only once

First obtain a (t+1)-cover by querying intervals at the leftmost deficient coordinate in descending right-end order, deleting announced erasures. Euler's exchange proof works for every multiplicity: exchange the next interval of any minimum completion for the greedy one; earlier deficient demands have already been met and no later point is lost. Hence the successful initial queries form a minimum (t+1)-cover for the deletions actually made, of size at most K_(t+1)(e).

Maintain the set of all received tuples except names proved corrupt. If b distinct corrupt names have been removed, the residual budget is u=t−b; every register still has at least t+1−b=u+1 responses. If all surviving answers agree coordinatewise, that vector is correct (at least one of the u+1 is truthful).

Otherwise pick a disputed coordinate. Keep asking unused readers of this coordinate until some value occurs u+1 times among the surviving answers at this coordinate. This is possible: after excluding b previously bad names and all erasures, at least 2t+1−b physical readers remain, with at most u still-corrupt answers. In particular at least u+1 are truthful. The winning value is true. Discard every entire named tuple disagreeing with it at this coordinate. The other tuples need not be honest throughout; keep them until a later check proves otherwise.

If r fresh successful questions were needed, and k names were just proved corrupt, then r≤k: initially at least u+1 answers at this coordinate; if r>0, at stopping the winning value appears exactly u+1 times and every remaining response is a discarded one, giving initial+r=u+1+k. If r=0 the bound is automatic. A disputed coordinate forces k≥1. Consequently over the whole repair at most t extra successful questions are ever needed, even if a corrupt tuple spans the entire line. Total announced failures cost at most e.

### Lower bound

Choose a static D attaining K_(t+1)(e); follow the baseline and erase queried members of D until K_(t+1)(e)−1 successful answers. Up to this point at least one coordinate has at most t successful readers, so baseline and its singleton variant are confusable. The algorithm cannot stop earlier. Spend any remaining erasure allowance next (if the algorithm stops, indistinguishability already defeats it). Choose one such deficient coordinate j. For the next t nonerased queries, answer according to the singleton alternative, leaving all other coordinates at baseline; queries omitting j agree with both. Baseline has at most t corrupt names, and the singleton alternative has at most t corrupt names from the earlier baseline phase. Both inputs are feasible until at least one additional successful question. This forces e+K_(t+1)(e)+t attempts. The lower bound also applies to noninterval supports; the efficient initial covering procedure is the part using interval geometry.

For example with disjoint sets of 2t+e+1 identical-support readers on each of n coordinates, cost e+(t+1)n+t; the fixed bank needs (2t+e+1)n. One extra Lie increases the cost by only n+1 in this geometry, not 2n.

## Check

Exact minimax used the array of minimum corruption counts for ALL 2^n binary candidate vectors. An answer on support S increments candidate v's count iff v restricted to S differs from the returned tuple; an erasure only consumes a named query and one erasure budget. Terminal when at most one candidate remains. Greedy/exhaustive subset multicover comparison and minimax agree with formula on all 94 feasible seeded random interval banks in an additional replay (n=1–3, t=1,2,3, e=0,1, q≤10; 41,34,19 examples by t). This is a proof of the full arbitrary-t law, not inference from the replay.

## Three new archive routes

* [Prescribed-center square-sum subdivided stars](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md): all centers share a density-one root-port bank after finite pairwise obstruction removal. Here successful intervals are shared across registers, but only *certified* corrupt names can be removed; shared support avoids paying independently for each faulty coordinate.
* [Joint Witt one-ray height interval recursion](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/witt_one_ray_joint_height_interval_algorithm_20261215.md), and [abstract-structures bridge](https://github.com/eliottcassidy2000/abstract-structures/commit/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb): preserving a joint feasible set across nested residues prevents false pairwise gluing. Here the budget is joint across physical names, not separate coordinatewise lie budgets; eliminating a name globally is the analogous exact carry.
* [Nonuniform Gilbreath two-batch dyadic intervals](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/gilbreath-dyadic-interval-banks-nonuniform-rounds.md): 512 suspects need 23 rather than 24 post-audit reads when the lie is already spent. Current theorem distinguishes this spent-fault phase from still-adversarial tuple answers, and proves the latter can be reduced one globally identified name at a time. The two-batch aggregate membership questions are not the same as named tuple reads.

The theorem does not establish that a prime triangle is covered by such guaranteed readers, nor does it give a prime adjacency bound.
