# Exact enumeration of all first-threshold periodic Helly trees (pass 129)

Directory 000068: operational technology excluded. Independent census from the [equality classification](https://github.com/eliottcassidy2000/math/commit/0f75426c5c9b86858c980b204f0df8f703d88ef5). No search needed.

For k>=3 pairwise coprime odd coordinate orders d_i, write h_i=(d_i−1)/2, H=sum h_i, P=product d_i. In one product block with fixed zero/nonzero symbols, the number of support configurations witnessing first failure at radius H is

    P * (H+1)^(k−2) * product_i binom(2h_i,h_i).

The number modulo CRT translation is exactly the same without P. For alphabet size a and tape length n divisible by P, the number of full marked words is

    n * a^(n/P) * (a−1) * (H+1)^(k−2) * product_i binom(2h_i,h_i).

All such words have full rotation orbit n, so divide by n for rotation types.

## Bijection

The equality theorem gives one coordinate line per direction, half-plus-one occupied on every line, support connected through occupied junctions. Distinct directions imply there is no cycle of intersections at separate points. Replace every point where >=2 lines meet by a junction node. The bipartite line/junction incidence graph is a tree. Root it at line 1. Each junction has a unique rootward parent line and some children lines. Contract each junction into its parent line, retaining the resulting ordinary rooted labeled tree T on k directions. If several children share one junction they are siblings of the same parent. To reconstruct, each child attaches at one occupied site on its parent, allowing sibling repetitions; a nonroot parent is FORBIDDEN to use its own upward attachment as a downward junction (else the child would have been a sibling, not its child). These rules are exact, no overcount. During reconstruction, a new line in a fresh direction intersects the existing connected union at most one site, because the union has a fixed coordinate in that direction. So no additional collision can arise.

Root line placement has P/d_1 choices; occupied subset binom(d_1,h_1+1). Every nonroot line is determined by its parent attachment and direction and has binom(d_i−1,h_i) choices for the other occupied sites. With c_i children on line i, attachment multiplicity is (h_1+1)^c_1 * product_{i>1} h_i^c_i. Weighted Prüfer formula sums these over rooted labeled trees as x_1*(sum x_i)^(k−2), x_1=h_1+1, x_i=h_i for i>1. Since (h_1+1)binom(d_1,h_1+1)=d_1 binom(d_1−1,h_1), the displayed formula follows.

Only one line in each direction has strict nonzero majority (all other parallel lines meet the union in at most one site). Thus any translation preserving the support must preserve every one of these marked lines; its displacement belongs to every cyclic coordinate subgroup, hence zero. In the full tape the unique exceptional block must also be preserved. The common baseline is uniquely its majority symbol on every block, because H+1<P/2, and the exceptional symbol is unique. This gives n/P choices of exceptional block, a^(n/P) baselines, a−1 alternatives; multiply by the per-block answer.

Examples:
- d=3,5,7: H=6, 1680 orbit types of support, 176400 supports, 352800 full binary words in length105.
- d=3,5,7,11: H=11, 144*2*6*20*252 = 8,709,120 support orbit types.
- d=3,5,7,11,13: H=17, 18³*2*6*20*252*924 = 325912688640 support orbit types.

## Exact random geometry law
For a uniform support witness, the rooted line tree has weighted Prüfer word (k−2 independent draws) with category probabilities x_i/(H+1). Conditional on that tree and marked subsets, each child's attachment is independently uniform in its parent's allowed sites, with repetitions allowed. Thus the number of distinct downward junctions at line i conditional on c_i is the occupancy count with x_i boxes and c_i balls, P(J_i=j)=binom(x_i,j)j! S(c_i,j)/x_i^c_i. Each nonroot also has one upward junction. This gives all named branching moments via a single finite generating function; no raw tree overcount survives.

## Atlas roots
- [Brier coordinated outage](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier240-one-extra-coordinated-outage-and-endpoint-interval.md): separate actual placement from common report.
- [Frozen outside-binomial reversal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-frozen-outside-read-permanent-binomial-reversal.md): condition on physical marked flags before using independent choices.
- [Centered Ferrers splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md): transport through named common sites rather than through marginal histograms.

Gauss's coupon first/last occupancy and Shannon's component-moment picture are directly analogous to the rooted junction occupancy here: now marked polynomial count and exact sampling distribution are literally the same factorization. This is a combinatorial gluing law, not an arithmetic shtuka proof.
