# The conditional information response is completely monotone on the entire admissible interval

[Euler's convex-order argument](https://github.com/eliottcassidy2000/math/blob/5db72d0d358171cdc1586292776b0eb6f5779605/research/euler-erdos-omission-conditioning-convex-order.md) proves strict convexity for large cutoff. The exact finite report model has a stronger, global property: its weighted information response is a Laplace transform of a strictly positive kernel. This yields an exact Laplace-order criterion between conditioning banks, without an expansion in large L.

For two finite test reports let U and V be their local scores, each sampled from its own limiting categorical law and independent in that law. Thus E U=E V=0. At denominator t the exact model has joint probability proportional to 1+(U+V)/t and marginals proportional to 1+U/t and 1+V/t; the base product weights are retained. Let I(t) be its mutual information. Work on the full positivity interval t>max(0,-min U-min V). Then
```
t I(t) = integral_0^infinity e^(-t z)
              ( E e^(-z U)-1 )( E e^(-z V)-1 ) dz/z² .
```
Both factors in the product are nonnegative by Jensen, and positive for every z>0 when both scores are nonconstant. Consequently (-1)^j (t I(t))^(j)>0 at every order j>=0 and every strictly admissible t, for nonblind tests. This is a statement about the exact affine model; restoring the arithmetic error for fixed positive-probability reports gives its usual O(X^-1/2) precision.

Proof. Write f(x)=x log x and cancel the log t normalizations. The weighted information is exactly
```
 E f(t+U+V) - E f(t+U) - E f(t+V) + f(t).
```
Twice differentiate and use 1/x=integral e^(-xz) dz. Independence gives the product shown in the integral but without z^-2. Integrate twice towards infinity; the weighted information and its first derivative both vanish there, for example by expanding the finite sums in 1/t and using E U=E V=0. Equivalently differentiate the claimed integral twice and use those boundary conditions. The integral converges at zero because the score means vanish and the factors are O(z²); at infinity it converges by strict positivity of every joint model weight. This also justifies every derivative.

For a bounded terminal conditioning score B, with all L+B admissible, its conditional information in the affine model is
```
 (1/L) integral_0^infinity e^(-L z)
       ( E e^(-z U)-1 )( E e^(-z V)-1 ) E e^(-z B) dz/z² .
```
Hence any pointwise increase of the **negative Laplace transform** of the score law improves the averaged information for every nonblind test pair. Convex order is sufficient but is not needed for this criterion. In particular a transcript refinement (which makes its old score the conditional mean of the new score) improves information at every admissible L in the exact model, strictly unless the extra score has conditional variance zero. Expanding the three centered transforms near zero recovers the earlier leading gain 3 Var(U)Var(V)Var(B)/L^6. The positivity is exact even when that first asymptotic term is not a useful numerical estimate. This is about the restricted omission incidence model only.
