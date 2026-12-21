# One or two coefficient fields suffice to distinguish all abelian laws of a fixed order

Invert the question in [Heraclitus's masking-field theorem](heraclitus-abelian-point-group-tensors-exact-finite-field-masking.md): choose a bank of finite fields before seeing the group, with every coefficient characteristic prime to the prescribed group order N. The readout in each field is the exact local-equivalence class of the full addition tensor, not its asymptotic price or a single slice.

**Sharp budget.** If N is squarefree there is only one abelian law and no read is needed. Otherwise one field suffices if 16 does not divide N, and exactly two fields are necessary and sufficient if 16 divides N. This applies to all finite abelian groups, hence also to any restricted family of elliptic point groups for the upper bounds, but the full-class lower bounds need not apply to every restricted family.

## Exact panel criterion

Write a=v_p(N), and let j denote a torsion row log_p|A[p^j]|. A set of observed rows separates all primary laws of order p^a if and only if it includes **every** positive j≤floor(a/2). Necessity is a single-row witness: take the cyclic-exponent partitions (j+1,j−1,1,…,1) and (j,j,1,…,1), with a−2j trailing ones and the zero part omitted. Their torsion rows differ only at j. For sufficiency the first b=floor(a/2) rows give the counts of parts of size ≥1,…,≥b by first differences. The total size a determines the excess past b. There is at most one part strictly longer than b; a positive excess identifies it and its full length. If the excess is zero all parts end within the observed range. The case b=0 is immediate.

By the masking proof, a coefficient size q reads exactly the rows v_p(q^k−1) as k ranges over positive integers. Indeed the Frobenius fixed counts recover these rows separately at each p by taking valuations, and their orbit counts determine the tensor class. Thus the panel criterion is the union of the row sets, with no cancellation across primes.

* At odd p with p² dividing N, the bank works exactly when at least one q has v_p(q^(p−1)−1)=1. Its row set then includes all positive rows. A failure to read row one cannot be repaired by any larger row.
* At 2 if v₂(N)=2 or 3, the bank needs one q≡3 mod 4 (row one). If v₂(N)≥4, it needs both one q≡3 mod 4 and one q≡5 mod 8. Row one requires the first type and row two requires the second, while the second type supplies every row from two on. A single field cannot read both.

The choices can be made as prime fields: prescribe a residue class modulo 8 and, at each relevant odd p, a class mod p² outside the p−1 lifts of X^(p−1)=1. Use CRT, ensuring a nonzero residue also at each prime dividing N only once, and Dirichlet's theorem. When two fields are needed it suffices to meet all the odd requirements with the first one.

## Exact fractions of eligible residue choices

Among unit residue classes on this CRT modulus, the fraction of individually universal choices is the product of (1−1/p) over odd p with p²|N, multiplied by 1 if v₂(N)≤1, by 1/2 if v₂(N)=2 or 3, and by 0 otherwise. When v₂(N)≥4 the fraction of ordered pairs that form a universal bank is (1/4) times the product of (1−1/p²) over those odd p. The dyadic factor is 2·(1/2)·(1/4): either order of the two required classes. These are proportions of unit classes, not a claim about short prime runs. In the smallest dyadic obstruction N=16, row 1 is indispensable by C₄×C₂² versus C₂⁴, and row 2 is indispensable by C₈×C₂ versus C₄². Fields of characteristic dividing N are deliberately not in this resource model.
