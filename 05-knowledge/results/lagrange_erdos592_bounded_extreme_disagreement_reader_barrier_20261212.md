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

## Consequences and the actual gap

- The obstruction already allows arbitrary functions of the named binary disagreement mask, including exact Hamming weight and all per-tier occupancy counts. Adding metagraph/tensor processing to that mask cannot evade the argument if all colored coefficient information stays at a bounded number of extreme disagreements.
- The proof does not restrict a reader that inspects coefficients at an unbounded number of positions, knows genuinely interior coefficients, uses agreement values, or adaptively selects interior positions. The failure is not a theorem for all finite-state encodings.
- Input-rank or fixed-alphabet cutoffs do not themselves establish either sign of the prize case. The next test is a color rule whose edge certificate depends on internal coefficient transitions that change when a middle edge is inserted. Such a rule still needs a separate triangle-free proof and an argument against every full-type independent set.
- [Schipperus's partition theorem](https://doi.org/10.1016/j.apal.2009.12.007) covers the one- and two-summand positive cases, not the three-summand case here. The user-attached [arXiv:2506.24088v2](https://arxiv.org/abs/2506.24088v2) concerns unknotting number under connected sum, not the prize statement. Connected-sum nonadditivity is an analogy for failed composition, not evidence about the ordinal relation.
