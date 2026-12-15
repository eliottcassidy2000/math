# A fixed integral two-coordinate chart for the repaired Roth slope defect

The [common integral Euler repair](https://github.com/eliottcassidy2000/math/commit/64b9509b2c12a9bf6052423849ad69e2cf607fab) gives a selector-safe marked slope. It matters that its coefficients are evaluated on *powered* heads. Replacing them with ordinary-head coefficients is invisible at each rational unit value, but not to the next jet. The discrepancy is captured by a single integer polynomial in two coordinates, with an exact root normalization. No Fermat quotient occurs in this comparison.

## Exact identity before restricting to finite-field points

Fix f, D=t d/dt, L=Df/f, integral multipliers A₁,…,Aᵣ and the fixed identity Σ A_j D^j L=γt^B. For p>r+1 and nonzero f modulo p let H=(f(t^p)−f(t)^p)/p mod p and U=DH. Differentiation before reducing gives, in F_p(t),
```
U=(Df)^p−f^p L,          D^j U=−f^p D^j L (j≥1).
```
The latter is a polynomial identity because D^j L has denominator at most f^(j+1). Let R_pow=U+Σ A_j(t)^p D^j U, the differentiated powered mark, and R_ord=U+Σ A_j(t)D^j U, its ordinary-coefficient comparison. Then
```
R_ord−U=−γt^B f^p,
R_pow−R_ord=f^(p−r−1)(t^p−t)·K(t,t^p),
K(t,z)=−Σ_j f^(r+1)D^j L · (A_j(z)−A_j(t))/(z−t).
```
In particular K is one **integer polynomial before reduction**, including at z=t and at the roots of f. This is a literal two-coordinate carrier with z=t^p as the Frobenius specialization. Equivalently, with Δ=t^p−t and the Hasse coefficient A_j^[a], the residual divided by f^p has the exact expansion `−Σ_{a≥1} Δ^a Σ_j A_j^[a](t)D^j L` away from the divisor. Rather than fixing one reduced value at a time, the comparison retains the coefficient of every transverse power in the same frame.

## The first hidden direction and the exact simple-root order

At a rational unit slope a in F_p with f(a)≠0, the residual value is zero. The first coefficient in Δ is the reduction of the fixed rational expression
`K(a,a)/f(a)^(r+1)=−Σ_j A'_j(a)D^j L(a)`.
There is also an extraction formula **without dividing by Δ at zero**:
```
 a·[(R_pow−R_ord)/(t^p−t)](a)
 = −D(R_pow−U)(a)−γB a^B f(a)^p .
```
Indeed DΔ=−t and R_ord−U=−γt^B f^p. The identity holds at unit roots too; for the first normalized root coordinate divide off the displayed form power *symbolically*, not at the zero.

At a simple nonzero root a, K(a,z) is exactly
`(−1)^(r+1)r!·(a f'(a))^(r+1) · (A_r(z)−A_r(a))/(z−a)`.
All other summands vanish there because they have smaller pole order. Thus if a is rational over F_p, the difference R_pow−R_ord vanishes to order at least p−r; it has exactly that order iff A'_r(a)≠0 (under the simple-root and p>r+1 hypotheses). In local coordinate t−a its first possible coefficient is
`(−1)^r r! a^(r+1) f'(a)^p A'_r(a)`.
This is an explicit counterpart to higher digit-shell calculations: the single-chart reads agree at every unit but the overlap has a named transverse coefficient. It is not an independent free value in higher Witt digits.

## What the source does and does not supply

The [bounded outer-mark construction with its compensated derivative](https://github.com/eliottcassidy2000/math/commit/dc3b2c263a6766cc7f377eba7b88634ba9df31ff) supplies the first term of the extraction formula on the marked point, after its usual unit normalization. The other term is a fixed monomial times the ordinary form there, since f(a)^p=f(a) at that point. This gives a way to compare the first defect from existing reads when those derivative marks are available, without dividing by the vanishing Frobenius difference. Neither the ordinary-head comparison as a new terminal row nor the entire two-coordinate polynomial K as a bounded higher-Witt source row has been asserted. This also does not eliminate the prime-dependent constant in H; differentiation removes it from the named comparison.

The [rational-jet split](https://github.com/eliottcassidy2000/math/commit/9afc6933e044cb47eb84acd40986f03adb662d3d) fixes Taylor coefficients at one rational address. The present chart records why the powered and ordinary jets differ before taking addresses, and extends the comparison across the divisor without asking for a whole-torus polynomial of degree p−2.

Archive: [filtered Witt value / leading shell](https://github.com/eliottcassidy2000/abstract-structures/commit/5cca1a5ab149a7235d838e3cca636e40153fe3ca), [trace defect with one retained mark](https://github.com/eliottcassidy2000/abstract-structures/commit/cdc985ed6081880791ce19a4d51d33313ef7d244), [dual Frobenius translation](https://github.com/eliottcassidy2000/translations/commit/b8719c12f70b7f277957e2c3e3f3f408c9521fc4) and [Smith registration docket](https://github.com/eliottcassidy2000/each-problem/commit/f3fd5108d0192e98edfe276e7bdba624a1acdd18) distinguish equal observed values from equal marked comparisons. The [144 Witt-value index](https://github.com/eliottcassidy2000/numerology/commit/d5dffa30f334faa05f7fb0df42c206f1426934fa) is only a numerical cross-index.

The replay takes the original carry by division modulo p², checks 99 full polynomial identities, compares 1,500 first-defect probes, and checks the simple-root coefficient at 100 roots, with 83 attaining exact order.

[Companion replay](../04-computation/roth_repaired_slope_two_coordinate_frobenius_defect_20261215.js).
