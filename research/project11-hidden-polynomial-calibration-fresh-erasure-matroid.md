# Hidden polynomial calibration: exact fresh erasure cost

The [hidden-intercept theorem](https://github.com/eliottcassidy2000/math/blob/f61f86400623726f491ad555665e1618df4191c4/research/project11-hidden-covector-all-erasure-budgets-matroid.md) extends from one hidden scalar per label to any r≥1. For each covector label ℓ, let its response at phase t be
```
P_ℓ(t) + t^r ℓ(u),     deg P_ℓ < r.
```
The P_ℓ are independent arbitrary nuisance polynomials. Each label has h≥r+1 distinct field phases, each queryable once. The finite family spans a d-dimensional dual. Let g be the smallest number of labels nonzero on any departure u≠0. With at most s visible erasures, deciding u=0 is feasible exactly when s<(h−r)g. In the feasible range the exact adaptive cost is

    (r+1)d + s + r floor(s/(h−r)).

## Proof

A label with r or fewer successful readings confirms nothing about u: interpolation by a polynomial of degree <r can absorb the highest term on those distinct phases. At r+1 readings it confirms its slope ℓ(u), by Vandermonde inversion. At the impossibility threshold choose a departure supported on g labels, and on each erase every request after the first r. At most (h−r)g erasures suffice. On the resulting common zero transcript choose the nuisance polynomials by interpolation; this also works when the queries were chosen adaptively.

For the upper bound confirm one previously unused direction outside the current span at a time. Failing to confirm one label spends at least h−r erasures and strands at most r honest values. A proper span has at least g outside labels, so the rank can always grow in the feasible range. At most floor(s/(h−r)) labels burn, and a basis costs (r+1)d useful values.

For the lower bound set k=floor(s/(h−r)) and follow all-zero honest replies except for erasures. Poison the first k labels whose next successful answer would confirm them: erase that and any later attempts at those labels while budget remains. Once rank d−1 is reached, also erase every attempted confirmation of an outside label while the budget remains. There cannot be acceptance without confirming a basis, so all s erasures are spent. Every erasure-bearing label already had r honest values before its first erasure and can consume at most h−r erasures before it is exhausted. If only k such labels were used, they are all fully exhausted and strand rk values. If at least k+1 were used, the budget must have run out at rank d−1, since before that point only the first k labels could be erased. Use the d−1 already confirmed independent labels in the final counting basis and any one later direction outside their span. At most one erasure-bearing label belongs to this basis, so at least k others contribute r honest values outside its (r+1)d useful reads. This proves the stated cost on every adaptive tree.

The case r=1 gives the previous theorem. For r=2, the first failure of a fresh three-phase label wastes two honest scalars, not one. This compares an unobserved polynomial calibration with a supplied phase chart; it does not conjecture that these nuisance polynomials model a particular higher Witt digit. Compare [projected agreement versus compatible lifts](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/frobenius-core-projected-packet-to-affine-lift-compatibility.md): here the exact number of phases that can agree separately before the common discrepancy is forced is the calibration degree.
