# The ordinary derived gluing defect is a completed reduced product

Start from [the weighted-sequence description](https://github.com/eliottcassidy2000/math/blob/a059dca165ac61c7cf92ace0939d7981a81d8074/research/project11-common-invariants-derived-gluing-defect.md) of the ordinary invariant tower:
    
    D = { a∈∏ Z_p : p^v_n a_n →0 } / c₀,   v_n=v_p(n).

Then D is p-torsion-free and p-adically complete, and for every r≥1 its finite quotient has the canonical form (with the marked exponent coordinates retained):
```
D/p^rD ≅ { (a_n)∈∏ Z/p^r : for each B, only finitely many nonzero a_n have v_n≤B } / ⊕_n Z/p^r.
```

The canonical formula follows directly by reduction: a weighted p-adic sequence has that finite-on-bounded-depth property, and every finite-precision sequence with that property has a canonical digit lift still satisfying p^v_n a_n→0. The kernel before quotienting by c₀ is p^r times the weighted sequence module. The image of c₀ is exactly the finitely supported module. This proves the canonical formula. It also shows directly that D has no p-torsion, since p a∈c₀ implies a∈c₀.

To prove completeness, first note separation: if a represents an element vanishing modulo all p^r, its reduction at every r is finitely supported, so a∈c₀. For surjectivity onto the inverse limit of the displayed finite quotients, take representatives recursively so they agree exactly under reduction. At each stage the discrepancy is finitely supported, and can be corrected on those slots at the new precision. The coherent representatives define a sequence of p-adic coefficients. For any requested power p^r and for any bounded v_n range their reductions are finitely supported; the remaining slots have v_n already large. Hence the resulting weighted sequence tends to zero as required.

Restricting to slots n=p^j embeds the usual p-adically complete reduced product of Z_p into D, and projecting onto those slots splits that embedding. This describes a concrete large summand. It does not identify the entire quotient with that summand using the marked coordinates. This remains ordinary polynomial gluing, not higher Witt gluing.
