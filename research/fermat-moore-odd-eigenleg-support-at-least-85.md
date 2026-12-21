# At least 85 sites for odd Moore eigenleg tests outside characteristic three

**Conditional on a degree-57 diameter-two Moore graph:** over any field of characteristic other than 2 and 3, every nonzero vector in ker(A+8I) has support size at least **85**. The argument does not construct a vector of weight 85 or resolve graph existence. It sharpens the [76/77 pair bound](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md) by keeping the *actual* opposite-value pairs and charging triples separately. For the classical graph framework see [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf). The reported mod-nine repair and index-five lattice of the characteristic-three equality are different tests.

## 1. Variance budget

Let S have size s, d(v) be its internal degree, and n_c count the entries equal to c ≠ 0. Use the neighbor slots of the pair bound: every other mark reaches exactly one of the 57 slots at a marked vertex v, either directly or via a unique common neighbor. The inside slots have excess sum Σ_{w∼v,w∈S}(d(w)−1); an exterior slot must cancel, so all slots are used. The total excess is h=s−58. An exterior slot with only one receipt has a support neighborhood {v,u} and x_u=−x_v. Distinct such slots name distinct opposite marks. Counting each other exterior slot at cost at least one therefore gives

    57 ≤ d(v) + n_(−x_v) + h − Σ_(w∈S,w∼v)(d(w)−1).

Sum over v. With one term per unordered sign class {c,−c}, this yields

    Σ_v (d(v)−1)² ≤ s(s−114)+2 Σ_{classes} n_c n_(−c).

Choose a largest sign class M=a+b, a≥b, and let L=s−M. Since 2ab≤(a+b)²/2 within each class, the right side is at most s(s−114)+Ms/2, so M≥2(114−s). In particular s≥76. For the chosen M,a,b the variance budget is bounded by the integer

    D=s(s−114)+2ab+2 floor(L²/4).

The last term uses the maximal opposite-pair product among L outsiders and follows by pooling their positive and negative sides in arbitrary sign-class representatives.

## 2. Charge a same-class triple twice

A triple entirely in the largest class cannot cancel: its sum is one of ±c,±3c. For v in that class a triple slot must therefore use at least one outsider; there can be at most L such slots at v. Non-single exterior slots other than those triples cost at least two excess receipts, and there are at least 57−d(v)−n_(−x_v) non-single exterior slots. Consequently

    h ≥ Σ_(w∈S,w∼v)(d(w)−1) + 2(57−d(v)−n_(−x_v)) − L.

In particular d(v)≥86−n_(−x_v)−floor((s+L)/2). Define m(b)=max(0,85−b−floor((s+L)/2)) and likewise m(a). The largest class uses at least a m(b)²+b m(a)² units of variance. Put T=D−a m(b)²−b m(a)². If T≥0, the number E of support edges from the class to its outsiders is at most L+√(LT), by Cauchy–Schwarz on the outsiders' degrees minus one.

For a vertex in the class, let t(v) be its degree inside the class. Sum the double-charge inequality over the class. The inside-slot costs from neighbors in that class alone sum to Σ t(w)(d(w)−1)≥Σ t(w)(t(w)−1); omitted costs are nonnegative. Also Σ_class d=Σ_class t+E and Σ_class n_(−x_v)=2ab. The integer quadratic t²−3t≥−2 now gives

    (170−s−L)M−4ab ≤ 2E ≤ 2L+2√(LT).

This last inequality is what kills the remaining near-balanced cases, even when the individual minimum-degree test does not.

## 3. Integer replay

For s=76,…,84, the variance and degree-budget tests alone leave respectively 0,0,0,0,0,0,1,12,32 pairs (M,a). The final cut-cost test kills all of them. At 85 the tests leave 48 pairs, none asserted realizable. A self-contained replay:

```python
for s in range(76, 86):
    degree_survive = survive = 0
    for M in range(2*(114-s), s+1):
        L = s-M
        for a in range((M+1)//2, M+1):
            b = M-a
            D = s*(s-114)+2*a*b+2*(L*L//4)
            f = lambda c: max(0, 85-c-(s+L)//2)
            T = D-a*f(b)**2-b*f(a)**2
            if T < 0:
                continue
            degree_survive += 1
            K = (170-s-L)*M-4*a*b-2*L
            if K > 0 and K*K > 4*L*T:
                continue
            survive += 1
    assert survive == (48 if s == 85 else 0)
    print(s, degree_survive, survive)
```

This is a nine-size integer check of necessary inequalities, not a search over candidate Moore graphs. It uses no congruence other than exclusion of a cancelling homogeneous sign-class triple and therefore does not transfer to characteristic three. The structural split is into actual value class, outsider charge, and residual degree variance: collapsing coefficients to an unnamed Boolean shadow loses the first two.
