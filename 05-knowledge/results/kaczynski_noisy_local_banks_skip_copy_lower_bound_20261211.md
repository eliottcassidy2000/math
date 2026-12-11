# A static lower bound on how many skip-one reads odd-distance optimality needs

2026-12-11. [Shannon's reach-two recycling](shannon_nested_pair_read_minimum_local_reach_20261211.md) gives degree-optimal odd-distance banks on a line with singleton reads and pair reaches at most two. Let D=2q+1≥3 and suppose the bank attains the absolute lower count ceil(D(n+1)/2) on n sites. Let s count **indexed copies** of its gap-two pairs (not their distinct supports). Then

    s ≥ floor((n−1)/2).

For odd n≥5 the inequality is strict: one needs s≥(n+1)/2. No nesting assumption enters. This sharpens the resource question from whether any skip is necessary to how many indexed skips must be paid. The exact optimum number above the lower bound is not claimed.

## Replace every skip by two singleton reads

In the cut model, replacing a gap-two pair by singleton reads at both endpoints cannot hurt any cut. If its endpoints are on opposite sides it pays the same one, and if both are selected it now pays two instead of zero. It costs exactly one net read. The resulting reach-one bank therefore has at least D+(n−1)(q+1) reads by the exact reach-one theorem. Subtracting ceil(D(n+1)/2) gives the first bound.

## Why equality is impossible at odd widths beyond three

If n is odd and the original total is degree-optimal, all n+1 degrees, including the reference, are exactly D. After replacing s=(n−1)/2 skips the new reference degree (total singleton weight) is D+n−1. The transformed bank is itself an optimal reach-one bank. Let b be the number of weak adjacent bonds, of weight at most q. In the reach-one lower-bound proof, equality forces each weak bond to have weight q, each other bond q+1, and the total singleton weight to be D+b: equality holds both in the summed interval cuts and in the edge weight bounds. Hence b=n−1, every bond is weak, the transformed singleton weight is 1 at each interior bit and q+1 at each end.

Each skip copy originally becomes one singleton at each end of its gap-two pair. Thus at most one skip can touch an interior bit. For n≥5 each endpoint has just one possible skip neighbor, an interior bit, so it too can carry at most one. Consequently the original skips form a matching of size (n−1)/2, with exactly one unmatched bit.

Such a matching necessarily has a proper interval of bits closed under all its skip pairs and containing no unmatched bit. To see this, inspect the first two bits. If both are matched, their partners must be 3 and 4, giving interval [1,4]. If bit 1 is unmatched, the next two bits 2 and 3 must match 4 and 5, giving [2,5]. If bit 2 is unmatched, bits 1 and 3 match, and the subsequent bits 4 and 5 must match 6 and 7. The last case is impossible at n=5 and otherwise gives [4,7]. Each exhibited interval is either interior or touches just one end.

For an interior interval, the two adjacent boundary edges pay q each. All its vertices are skip-matched internally, so their original singleton weights are zero. For an interval touching one end, its one boundary edge pays q and that endpoint's original singleton weight is q (one was supplied by replacing its skip); the rest contribute zero. Thus either way the interval cut costs 2q<D, contradiction.
