# Distinct circular opening reports: exact full distance shells

Question arising in the [seminar follow-up](https://app.slack.com/archives/C0CR5PHT4LR/p1797337598013489): can a matching-style opening survive a nonrepetition rule? For pure erasures the answer has a clean exact form whenever the distinct opening is an entire collection of longest distance shells. Later batches in this note are allowed repetition. This is not an assertion that every batch can be made distinct at unchanged cost.

## The cut of a survivor partition

Let n=2r alternating circular bands, with one boundary between each two adjacent bands. A pooled report is an unordered pair of distinct boundaries: it asks membership in an arc between them, up to complement. On any survivor set of k bands, the boundaries partition into k consecutive gaps having positive lengths l₁,…,lₖ with sum n. A report is constant on this survivor set exactly when its two boundaries belong to the same gap. To keep the whole set possible the adversary must therefore erase the edges of the opening report graph that cross the gap partition. It can do exactly that and reply consistently to every within-gap edge.

For an even k, take k consecutive alternating bands. In the final repeated batch their exact cost at remaining distance D' is kD'/2, by the [paired-boundary matching law](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md). For a general survivor set contract its equal-verdict runs in the induced circular order; its alternating run count is at most the largest even integer ≤k. The natural matching cuts of the contracted order lift to original reports by choosing boundaries in the gaps. No repeated report is used in the opening.

## Fixed opening size: when the longest shells are full

A distance shell d<r has all n unordered pairs of cyclic distance d; the antipodal shell d=r has r pairs. The number of its pairs internal to any interval of length l is
```
I_d(l)=(l−d)_+ +(l−(n−d))_+     for d<r,
I_r(l)=(l−r)_+.
```
Each is discrete convex in l. Let the opening contain the entire antipodal shell and the entire next w longest shells, or be empty. Put t equal to its size and J(l) equal to the sum of these internal counts. For fixed k the maximum sum of within-gap edges is J(n−k+1), since convexity pushes all surplus length into one gap. This is attained by k consecutive survivors. Hence the exact worst total cost with one unrestricted repeated finishing batch is
```
t + max_(even 2≤k≤n) (k/2)·[D−t+J(n−k+1)]_+       (D=s+1).
```
Odd k cannot increase the maximum: its contracted run count is at most k−1 and shortening the surviving list can only decrease the minimum opening erasures.

Moreover **no other distinct opening of that same size t does better**, even if it has no symmetry. Average the number of its internal edges over all length-l intervals. An edge at cyclic distance d belongs in (l−d)_+ +(l−(n−d))_+ such intervals, including d=r; this weight is nonincreasing in d. Thus taking the longest t distinct edges minimizes the average. Some interval retains at least the average number of internal edges. Its complement, together with the appropriate endpoint convention, yields the gap partition for k=n−l+1 consecutive survivors, so an adversary can preserve them with at most the same opening erasure count as in the full-shell construction. This proves the optimum at each full-shell inventory, not just sufficiency of a regular-looking bank.

Example: at ten bands with t=15 (antipodes and the next shell), distance D=16 costs exactly 29 reports with that opening inventory. The worst case leaves four consecutive bands, allowing a final seven-copy pair matching (14 reports). An adjacent-pair-only lower bound would predict just 28.

## Incomplete shells and further batches

For arbitrary size t, take the full longest shells and then choose the partial shell's start sites by a cyclic balanced floor word. For d<r, the possible starts that make an edge internal to a given gap form at most two intervals, so the number selected differs from its uniform share by less than two. Only gaps of length at least d+1 can contain such an edge. Thus the total discrepancy from the averaged longest-edge benchmark is at most 2 floor(n/(d+1)) on every survivor partition. Meanwhile the same averaging argument is still a lower bound on any opening. If d≥n/3 this is at most four (integer lengths and d+1>n/3), giving an additive at most 4r report gap for the two-batch budget at that inventory. The antipodal partial shell can be handled separately by placing matching edges with uniform spacing in their half-circle; the full-shell theorem does not need this convention.

With more repeated later batches the full-shell argument still identifies the worst **survivor-size / remaining-erasure** frontier after the first opening. One can apply any monotone contracted-circle continuation budget at that frontier: constant reports never help finish, and any interval of the contracted order lifts to an original arc. The distinct requirement on the final or every batch is a different problem, because two distinct original reports can become the same report after contraction.

Archive comparisons for this bundled session: the [compatible permutation-cover gaps](https://github.com/eliottcassidy2000/math/commit/6f8fbad06e5fa205d0ea89fe041c6762876c4507) distinguish a physical gap from its collapsed quotient; [typed Zeckendorf rank in physical tournaments](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc) distinguishes an actual bank from its multiplicity count; [the four-gap twin classification](https://github.com/eliottcassidy2000/math/commit/031e4e17b96703315e6a7dfeff0e868e9bd6525d) is another place where exact transport matters more than unmarked averages. This is a finite report game, not a prime-gap theorem.
