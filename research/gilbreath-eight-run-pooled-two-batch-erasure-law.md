# Eight circular runs: exact two-batch pooled erasure budget

For eight alternating runs, repeated circular-interval reports, s marked erasures and no lies, put D=s+1. The exact cost in two batches is

    ceil(8D/5) + 1[D ≡ 1 or 3 mod 5].

For D=5q+r the offsets from 8q, at r=0,…,4, are 0,3,4,6,7. This extends the [six-run independent proof](https://github.com/eliottcassidy2000/math/blob/11b999459e4d1fb9bd297a32184f9b04b/research/gilbreath_six_circular_runs_two_batch_semicircle.md#exact-unrestricted-pure-erasure-frontier). The new adversary keeps a whole four-run arc, not just an adjacent pair or the whole circle. Report faults only; no claim about raw prime-label faults.

## General arc adversary

With 2r circular runs and t opening reports, pick an arc of k consecutive runs. There are k−1 internal boundary positions. A query nonconstant on the arc has at least one endpoint on one of those positions. Summing their boundary incidences over all translated arcs counts at most 2t(k−1), so some arc needs at most floor((k−1)t/r) erasures to erase every query nonconstant on it. Answer the other queries according to their common values there. All k runs survive. A one-batch finish there costs at least ceil((k−1)/2) times the remaining distance by the standard circular boundary rule on k runs (the first and last have the same verdict when k is odd). This bound matters only when the remaining distance is positive. The separate all-erased opening costs at least t+r(D−t) whenever t≤s.

At r=4, k=2 and all-erased yield lower bounds D+t−floor(t/4) and 4D−3t, with t itself sufficient when a term's erasure requirement cannot be met and the term is ≤t. In the range t below the claimed optimum, the pair erasure requirement is always met. The minimum of their maximum is 8q plus 0,2,4,6,7 at D=5q,…,5q+4, by the crossing at t≈4D/5 and integer rounding. For D=5q+1 the only opening size that attains the smaller offset 2 is t=4q+1. Use the k=4 arc adversary: at most floor(3t/4)=3q erasures keep four runs, so even two distinct boundary demands force 2(D−3q) further reports. Total ≥8q+3, filling the sole gap.

## Upper bound with four diametric cuts

Distribute t opening reports as evenly as possible across the four pairs of opposite boundaries. A type not observed has spent all its allocated erasures. If at least one type is known, surviving runs are a contiguous subarc of at most four. For two or more known types, there are at most three surviving runs: each internal boundary between survivors belongs to an unknown cut type, and a semicircle contains no antipodal pair of internal boundaries. Thus a single suitably chosen interval decides across those survivors. If exactly one type is known, at most four runs remain; two interval types suffice. With all types known the signatures locate the run.

Write a=floor(t/4), b=ceil(t/4). If at least two types are known but not all, the unresolved branch has spent at least a erasures, so the total price is at most D+t−a. If exactly one is known, the spent budget is at least t−b; repeating the two required interval types gives price at most 2D−t+2b. If no type is known it costs at most 4D−3t. Ignore a branch if its spent budget exceeds s. For r=D mod 5 choose t=4q,4q+1,4q+2,4q+2,4q+3 respectively. The maximum of the relevant prices is exactly 8q plus 0,3,4,6,7. Consequently the arc adversary's additional unit is real, not an artifact of semicircle openings.

The move combines [circular run contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md), [marked Dirichlet arcs](https://github.com/eliottcassidy2000/math/commit/975a64347c336b5c67e3892d79b038fc225ada50), and [weighted cut-query packing](https://github.com/eliottcassidy2000/translations/commit/cff4051ae335db2d0a270a657c1651b30fd54cda).
