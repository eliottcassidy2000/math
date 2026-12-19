# Exact random depth needed to match two tagged carry presentations

Use the [double-coset invariant](https://github.com/eliottcassidy2000/math/blob/f90985312466d52b799c296f0b63fefac2530d0d/research/tagged-carry-double-coset-depth-and-intersection-index.md), retaining the first N completed banks. For two independent Haar points g,g′, let M_N be the least m for which they belong to the same stage-m double coset. Then
```
Pr(N−M_N≥r) = ∏_(j=1)^r (1+2·4^(−j))/3,   0≤r≤N.
```
The deficit has a stationary limiting distribution with tail asymptotic C·3^(−r), where C=∏_(j≥1)(1+2·4^(−j)). At finite N its total variation distance from that limit is exactly the limiting tail at N+1. This is qualitatively different from the [one-point triangular law](https://github.com/eliottcassidy2000/math/blob/28077ffed9bcfacd41d310f7fccc71dad8ec5427/research/tagged-carry-maximum-depth-triangular-haar-law.md), whose tail is superexponential.

## Proof

At stage m=N−r, bank n>m has j=n−m unresolved prefix bits. Its stage-m depth label is a geometric shell of mass 2^−a for a=1,…,j (first departure at position a), or the common zero-prefix class with mass 2^−j. Thus its collision probability is
```
Σ_(a=1)^j 4^(−a)+4^(−j)=(1+2·4^(−j))/3.
```
The banks are independent, giving the product. Also M_N is the maximum, over unequal coordinate depths, of their larger depth (or zero when none differ). The product formula directly identifies each finite marginal law with the truncation at N of the limiting law. This coupling proves the claimed total variation distance exactly. A one-bank cap has the indicated tail for 1≤j≤N; no assertion of an identical new-bank law at unbounded j is needed. The product defining C converges because the added geometric terms are summable.

For example conditional equality at full depth m=0 across the first N banks has probability asymptotic to C·3^−N. A single presentation being in the stage-zero subgroup instead costs 2^(-N(N+1)/2). The difference is not a renormalization: two deep banks can agree in their high shell without either point lying near the mark. This is another reason to distinguish comparing two marked presentations from checking one against the identity.