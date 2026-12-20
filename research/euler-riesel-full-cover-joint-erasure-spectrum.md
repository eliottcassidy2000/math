# Joint robustness when the minus wheel must cover completely

In a critical period 2^a q full-minus cover, mark the unique dyadic hole h. For a phase (x,y), let t=min(a,v₂(x−h)), with t=a when x=h. Let b=b(y) be the dyadic depth of the sole mixed guard in column y. Then the two coverage multiplicities are exactly
```
minus: 1 + 1[b ≤ t < a]
plus:  t + 1[b ≥ 1 and t = b−1].
```
The minus formula holds because any off-hole phase is covered by exactly one pure guard in the nest, and its mixed guard is also present iff t≥b. At the hole only the mixed guard is present. For plus, all pure phases are centered at h after sign reversal, so exactly t of them hit. A mixed even-order guard shifts to the sibling of its minus phase; it hits exactly at t=b−1. The sign flip does not change the odd column.

In particular, for any integer k≥1 the number of phases simultaneously having at least k+1 hits on both sides (i.e. retaining both signs after arbitrary k distinct guard erasures) is zero for k≥2, and for k=1 it is
```
sum over mixed guards j of (2^(a−max(2,b_j)) − 1).
```
In the double-hit minus region the mixed guard cannot also hit plus, so t≥2 is the exact additional condition. The sum counts the nonhole members of the dyadic coset at depth max(2,b_j). This is independent of the column assignment.

For period 24 this yields **2**, for 80 **10**, and for 112 **13**. These are below the unconstrained optima 6,19,26 of the [four-mask census](./riesel-critical-both-sign-erasure-intersection-dp.md). The complete multiplicity histogram requires no search: in each column, insert the displayed pair for each t<a with weight 2^(a−t−1), and the t=a pair with weight one. Setting either coverage threshold to one recovers the [ordinary opposite-sheet law](./euler-critical-riesel-full-minus-opposite-sheet.md). This concerns the critical full-minus slice, not the even-only model, which cannot cover the minus wheel fully.
