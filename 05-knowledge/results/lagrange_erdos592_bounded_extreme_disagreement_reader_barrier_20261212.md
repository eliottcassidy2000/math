# Erdős #592: a full binary disagreement mask plus bounded coefficient reads cannot give a negative witness

2026-12-12. The target in [Erdős #592](https://www.erdosproblems.com/592) here is the first open member, ω^(ω³) → (ω^(ω³),3)². A negative witness would be a triangle-free graph with no independent set of the full order type. This note gives a restriction on *infinite coloring rules*, distinct from the [fixed-miniature cutoff](heraclitus_erdos592_fixed_miniature_uniform_cutoff_20261212.md). It does not decide the partition relation or secure the prize.

## The reader obstruction

Use [THM-460's finite-support presentation](../../01-canon/theorems/THM-460-rank-k-miniature-bridge.md): vertices are finitely supported functions f: λ→N with λ=ω³, ordered by the coefficient at the largest disagreement. For x<y let D(x,y) be the complete finite set of coordinates at which x and y differ, keeping the actual positions. Fix any k,l≥0. Allow an edge reader to use:

- the entire binary disagreement mask D(x,y), with no bound on its size or complexity;
- both ordered coefficients at the k largest and the l smallest positions of D, or all corresponding positions if fewer are present.

No information about coefficients at agreements or at other disagreements is supplied. The edge rule can be arbitrary, noncomputable, and position dependent. **Every triangle-free graph produced by this reader has an independent set of order type ω^(ω³).** In particular any proposed negative proof meeting these hypotheses must change its reader, not just its optimization.

### Proof

Reserve the coordinates below ω as a low address strip. The finite-support vertices supported on [ω,λ) already have full order type: this final interval has type λ, and a lexicographic finite-support coefficient space of length β has type ω^β, by the successor block recurrence and continuity at limit β. If the induced graph there has no edge, we are done. Otherwise choose one of its edges a<b. Write S=D(a,b), nonempty. Let M be a integer coefficient bound exceeding every coefficient in a or b; choose a high tail starting above the union of their supports.

Encode a copy of the full ordinal into vertices as follows. Name each logical vertex v by an injective positive integer i(v), possible since the logical vertex set is countable.

1. On the low address strip give v an injective finite-support tag with pairwise Hamming distance at least l: use a distinct l-position interval of ones for each name. When l=0 no tag is needed.
2. At every middle position in S write M+i(v); at all other middle coordinates copy the common value of a and b (a shared finite profile).
3. On the high tail write the logical coefficients in consecutive blocks of size max(k,1), repeating each coefficient on its block. Such blocks are indexed by λ because m·ω³=ω³ for every positive finite m. The order of codewords is the logical order, because the high tail dominates everything else; each pair differs at at least max(k,1) high positions.

Suppose two codewords x<y are adjacent. Form x_a,x_b by keeping x on the low and high regions and replacing its middle portion by a,b respectively, including their common middle coordinates. Now a<b implies x_a<x_b, and their edge reader is identical to that of a,b: its disagreement mask is S and it sees the same ordered coefficients there. For each vertex x_i, the pair x_i<y has the same read as x<y. The largest k disagreements remain high and the smallest l remain low, with unchanged coefficients. The full disagreement set is also unchanged: at each middle coordinate in S, y's coefficient exceeds both a's and b's. At all other middle coordinates they share the same fixed profile. The three edges x_a x_b, x_a y, x_b y make a triangle. Thus no pair of codewords is adjacent. ∎

## Stronger theorem: every bounded local coefficient certificate fails

The extreme positions are not necessary. Suppose that for each red pair x<y, there exists a set of at most q positions of its disagreement mask such that the complete mask and the ordered coefficient pairs at those positions certify redness: every pair with those data is red. The selected positions can depend arbitrarily on the mask and on all coefficients. In particular this covers an adaptive reader allowed q coefficient probes anywhere among the disagreements. **A triangle-free graph with this bounded certificate property still has a full-type independent set.**

If any final coordinate tail has no red pair on its finite-support vertices, that tail is enough. Otherwise choose q+1 red pairs a_i<b_i successively with pair-support unions W_i lying in disjoint, increasing finite coordinate intervals. This is possible because a final tail above any previously used positions contains a red pair. Let S_i=D(a_i,b_i)⊆W_i. Above all W_i place the entire logical coefficient word of v, preserving order type as before, without replication. On each S_i write an injective integer name for v larger than all witness coefficients. On W_i∖S_i copy the common witness coefficients. All otherwise unused coordinates are zero.

If two codewords x<y form a red edge, its certificate touches at most q of the disjoint sets S_i. Choose an untouched S_i and form x_a,x_b from x by replacing the coordinates in W_i by the corresponding a_i,b_i coordinates. The pair x_a<x_b has the full disagreement mask and *all ordered disagreement coefficients* of a_i<b_i, so it is red by the witness's certificate. Both x_a<y and x_b<y have exactly the disagreement mask of x<y: on S_i the large tag of y still differs from either witness coefficient, and on W_i∖S_i all three values agree. Their ordered coefficients match at every position in the original certificate because the changes lie in the untouched S_i. Thus both cross edges are still red, a contradiction.

This theorem permits arbitrary information extracted from the complete named binary mask and arbitrary interior locations for the coefficient probes. It rules out even nondeterministic bounded coefficient certificates, not only bounded computation. If agreement coefficients themselves are supplied, the certification of the planted witness need not survive, so this proof does not cover them.

## Consequences and the actual gap

- The obstruction already allows arbitrary functions of the named binary disagreement mask, including exact Hamming weight and all per-tier occupancy counts. Adding metagraph/tensor processing to that mask cannot evade the argument if all colored coefficient information stays at a bounded number of extreme disagreements.
- The proof does not restrict a reader with unbounded coefficient-certificate width or one that uses agreement values. Adaptive interior choices by themselves do not help at bounded width. The failure is not a theorem for all finite-state encodings.
- Input-rank or fixed-alphabet cutoffs do not themselves establish either sign of the prize case. The next test is a color rule whose edge certificates need unboundedly many coefficient transitions, or whose use of agreement data defeats the insertion. Such a rule still needs a separate triangle-free proof and an argument against every full-type independent set.
- [Schipperus's partition theorem](https://doi.org/10.1016/j.apal.2009.12.007) covers the one- and two-summand positive cases, not the three-summand case here. The user-attached [arXiv:2506.24088v2](https://arxiv.org/abs/2506.24088v2) concerns unknotting number under connected sum, not the prize statement. Connected-sum nonadditivity is an analogy for failed composition, not evidence about the ordinal relation.
