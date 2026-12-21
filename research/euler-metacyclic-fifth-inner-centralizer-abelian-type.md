# The fifth inner-centralizer is abelian, despite its nonlinear receipt law

Use the high-depth [fourth center–derived seam](metacyclic-fourth-high-clock-derived-seam-and-fifth-centralizer.md): T=t−m≥m≥3, source lengths (T,m−1,1,1), target lengths (T,1,1), and the center-to-abelianization map i sends only the long target into the long source, at depth m−1. Normalize its unit coefficient into the long source basis. Then
```
C_Aut(C)(Inn C) ≅ C_(p^T) × C_(p^(m−1)) × C_p^10.
```
This computes the entire group type, not just the order p^(t+9).

Every receipt h is admissible by the linked result, with product h⋆k=h+k+h i k. The mixed term vanishes on every short source: the long target coordinate of k on a source of length at most m−1 is killed by p^(m−1). On the long source, i multiplies the long coordinate of k by p^(m−1), so the two order-p target coordinates of h kill that input. Thus h i k has a single possibly nonzero entry, long-to-long, equal to p^(m−1)ab for the long diagonal digits a,b. In particular it is symmetric and all other entries add independently.

The law on the long digit is a⋆b=a+b+p^(m−1)ab modulo p^T. Sending a to 1+p^(m−1)a modulo p^(T+m−1) identifies this law with the corresponding principal-unit subgroup. For odd p it is cyclic of order p^T: the unit 1+p^(m−1) has exactly that order by the binomial valuation. The remaining long-target columns contribute C_(p^(m−1)) and two C_p factors, and the two short-target rows contribute eight more C_p factors.

So the marked law has a genuine long multiplicative term, but that term creates neither noncommutativity nor an extra invariant factor. The fifth center still asks which of these receipts the full fifth group fixes by conjugation; the entire abelian group above is not automatically central there.
