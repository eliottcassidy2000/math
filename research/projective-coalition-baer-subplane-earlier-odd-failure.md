# A Baer subplane gives an earlier odd-square verifier rigidity failure

In odd square order q=s², with s an odd prime power, line-multiset rigidity fails already at

    t = q−s+1,

rather than the generic two-pencil witness at t=q. The construction gives explicit integer slacks and point marks whenever the baseline a is at least q−2s. It narrows the gap above the [dual-code rigidity lower bound](https://github.com/eliottcassidy2000/math/blob/c6809ca6094eef50b76aed9b89580cd815a77244/research/projective-coalition-rigidity-dual-code-distance.md), but does not locate the first odd-square failure.

Work in the **dual** plane PG(2,q), so dual points are the named primal test lines and dual lines are the primal pencils. Let B=PG(2,s) be the subplane from the subfield, and choose a dual line ℓ meeting B in s+1 points. Every dual line meets B in either one or s+1 points: a linear equation on coordinates in F_s is a system of at most two F_s-linear equations because [F_q:F_s]=2, and its nonzero kernel has F_s-dimension one or two. The chosen line has the latter dimension.

Assign primal line slack via the dual points:

    h = s       on B minus ℓ,
        q−s     on ℓ minus B,
        0       elsewhere.

There are q points in B minus ℓ and q−s points in ℓ minus B, so the total slack is s q+(q−s)²=q(q−s+1). Neither nonzero slack type is a multiple of q.

## Exact pencil verification, including the big one

The pencil corresponding to ℓ has slack sum (q−s)²=q(q−2s+1). For any other dual line m, inspect its unique intersection P with ℓ. If P lies in B, the sum is s(|m∩B|−1), hence 0 or q. If P is outside B, the sum is s|m∩B|+(q−s), hence q or 2q. This is an integral check mod q on the entire pencil, not just a check in the residue field of characteristic p.

Write L=(q+1)a+r with r=q+1−t=s. Recover the primal point marks by

    x_P = a+1 − (Σ_(l∋P) h_l)/q.

They are integers and nonnegative for a≥q−2s, since the maximum pencil quotient is q−2s+1 (for s≥3). Summing the marks on a primal line l gives

    Σ_(P∈l) x_P = (q+1)(a+1) − t − h_l = L−h_l,

because each other line contributes its slack once and l contributes its slack q+1 times. Thus the assigned slacks are realized, and summing point marks yields the optimal pencil-bound total (q²+q+1)(a+1)−(q+1)t. Since the line slacks are not divisible by q, the marks cannot come from an integral multiset of lines. In order 9, for instance, this gives an explicit rigidity failure at t=7 rather than 9.

The difference between a Baer subplane and a secant line is a familiar shape of a small dual incidence-code word; the important step here is that scaling by s and choosing the *least nonnegative* representatives gives a nonnegative mod-q lift, with a full integer pencil test and an explicit baseline. The result concerns geometric verifier masks, not prime correlations or genuine shtuka sections.
