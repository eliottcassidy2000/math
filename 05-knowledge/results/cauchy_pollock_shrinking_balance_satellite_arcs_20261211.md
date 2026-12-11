# Almost every Pollock target has five increasingly balanced distinct summands

2026-12-11 · cauchy

**Theorem.** Fix 0<δ<1/15 and ε>0. All but O_(δ,ε)(X^(5/6+(5/2)δ+ε)) integers N in [X,2X] are sums of five distinct positive tetrahedral numbers, each differing from N/5 by O_δ(X^(1−δ)). All five indices may be required to be 5 mod 6. This strengthens the fixed-relative [balanced almost-all theorem](cauchy_pollock_five_distinct_balanced_values_exception_20261210.md) in the direction of a shrinking balance window. It is not an exception-free theorem.

The difficulty in shrinking a box is that the narrow central major arcs see the derivative at the large center, but Weyl's minor-arc estimate wants much wider reduced-denominator arcs measured at the short length. Those extra arcs contain **nonzero stationary Poisson modes**. Their tenth moment is cheap even though a uniform supremum on them can be too expensive.

## 1. Two arc widths

Use F(t)=36t³−t, a tetrahedral value of index 6t−1. Set H=X^(1/3), θ=1−3δ, and L=H^θ. At an arbitrary real center M≍H, use a fixed smooth nonnegative bump w supported in [−1,1], positive on [−1/2,1/2], with sup≤1. Put

```
 S(α)=sum_x w((x−M)/L)e(α F(x)),
 V(β)=integral w((t−M)/L)e(β F(t)) dt.
```

Take Q=L^(1−η) for a sufficiently small fixed η>0. The *wide* arcs about reduced a/q, q≤Q, have width 2Q/(q L³). The *central* arcs have width 2Q/(q H²L). Both collections are disjoint for large H, and the latter are contained in the former. Dirichlet approximation at height floor(L³/Q) and cubic Weyl's inequality give outside the wide arcs

```
                        |S(α)| ≪ L^(3/4+η/4+ε).
```

Partial summation handles w. The change in reduced denominator for the coefficient 36 is at most a fixed factor. See [Wooley's statement of the classical Weyl bound](https://www.math.purdue.edu/~twooley/publ/1995%20tws.pdf).

Uniformly in the moving center one has ∫|S|⁸≪H^ε L^5. A short proof avoids any implicit dependence on the translated cubic's lower coefficients. By positivity in the counting interpretation it suffices to use its containing sharp interval. A nonzero difference d=F(x)−F(y) factors by x−y, and for each such nonzero divisor the remaining equation is quadratic in y. Thus the fourth moment is O(H^εL²), including the diagonal since F is strictly increasing in the positive box. Two differencings by Cauchy give |S|⁴ bounded by O(L) times the sum over h₁,h₂,x of e(αΔ_(h₁,h₂)F(x)) over the usual overlap intervals (expand the squares without inserting absolute values in the final sum). Multiply by |S|⁴ and integrate. Degenerate differences h₁h₂=0 contribute O(H^εL⁵). Otherwise Δ_(h₁,h₂)F(x) is linear in x with nonzero leading coefficient and divisible by h₁h₂. For a nonzero right-hand side from the four remaining variables there are O(H^ε) divisor pairs, then at most one x. For zero there are O(L²) pairs but only O(H^ε L²) right-hand-side tuples by the fourth moment. Both give the required eighth moment. Therefore the outside-wide tenth moment is O(H^ε L^(13/2+η/2)).

## 2. The wide arcs' noncentral modes

Write α=a/q+β and define Z=|β|H²L, U=|β|HL². Poisson summation on the residue classes gives

```
 S(a/q+β)=q^(-1) sum_(h∈Z) C(q,a,h) I_h,
 I_h=integral w((t−M)/L)e(βF(t)−ht/q) dt .
```

For h=0 the untwisted complete sum satisfies |C(q,a,0)|≪q^(1/2+ε) because the stationary critical classes of F at good primes are simple (and at 2,3 its derivative is a unit), as in the previous density-one proof. Also |I₀|≪_A L(1+Z)^(-A) by nonstationary integration. Its tenth moment on wide but noncentral arcs is
```
 ≪ (L^9/H²) sum_(q≤Q) q^(−4+ε)(1+Q/q)^(-9)
 ≪ (L^9/H²) Q^(−3+ε).
```

For h≠0 let q₃ be the product of the prime-power components of q of exponent ≥3. Uniformly in h,
```
                   |C(q,a,h)| ≪ q^(1/2+ε) q₃^(1/6).
```
At good primes the Weil bound handles exponent one, and the stationary-phase sum modulo p² has at most two residue classes of stationary points. For exponents ≥3 use the classical uniform complete-cubic bound of Hua; see the coefficient-content formulation in [Loxton–Vaughan](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CD5D0BA3DE74915CF49C2BF72DC10DC8/S0008439500010213a.pdf/the-estimation-of-complete-exponential-sums.pdf). The content at 2 and 3 is bounded by 36 because a is primitive, so fixed factors suffice there. Chinese remaindering gives the displayed form.

If q|β|H² is below a sufficiently small fixed constant, all nonzero modes are rapidly small: the phase after rescaling to unit length has derivative ≥cL|h|/q in magnitude and all higher derivatives bounded by O(L/q). As q≤Q, repeated integration gives any prescribed negative power of H. In particular this handles the entire central arc, where q|β|H²≪Q/L.

Otherwise U≳L²/(qH). The normalized phase derivative varies over a range of length O(U), and adjacent h shift it by L/q. Enlarge the derivative range by O(1+U) in both directions. The number of resulting h is O(1+qU/L); each integral is O(L(1+U)^−1/2) by the second-derivative bound, since F″≍H. Outside the enlarged range, repeated integration with distance to the range gives a summable tail of the same order: the derivative is bounded below by that distance and higher derivatives are O(U). Hence the h≠0 contribution is bounded by the sum of
```
  L q^(−1/2+ε) q₃^(1/6)(1+U)^−1/2 ,
  q^(1/2+ε) q₃^(1/6) √U .
```

Both can be integrated, rather than bounded by a supremum. The number of cubefull integers up to V is O(V^(1/3)): write each as a cube times a fourth and a fifth power and sum their convergent reciprocal powers. Consequently Σ_(q≤V) q₃^(5/3)≪V², by summing first over the possible cubefull divisor.

- Integrate the first term to the tenth power, starting at U≳R/q with R=L²/H. Include at most q choices of a and use dβ=dU/(HL²). The bound is
  `H^(−1+ε)L^8 Σ_(q≤Q) q^−4 q₃^(5/3)(1+R/q)^−4 ≪ H^(1+ε)L^4`,
  by splitting at R and using the preceding cubefull sum on dyadic intervals.
- For the second term, |β|≤2Q/(qL³) gives U≤O(HQ/(qL)). Integrating and counting a bounds the tenth moment by
  `H^(5+ε) Q^6 L^−8 Σ_(q≤Q) q₃^(5/3) ≪ H^(5+ε)Q^8/L^8`.

Because θ>4/5, the two bounds and the h=0 tail are all absorbed by L^(13/2)H^ε, after decreasing η and adjusting ε. This is why the wide arcs can be used without mistaking all of them for h=0 major arcs.

## 3. Extract coefficients in each real window

On central arcs put M(α)=q^−1 C(q,a,0)V(β), and put M=0 elsewhere. Rapid nonstationary decay of h≠0 there, together with Sections 1–2, proves
```
                         integral |S^5−M^5|² ≪ H^ε L^(13/2).
```
For targets in an interior interval of length ≍H²L about 5F(M), the real singular integral is ≫L^4/H²: solve for the fifth variable after allowing the first four to move in a suitable small L-box. The singular series has the same uniform positive lower bound as in the [previous theorem](cauchy_pollock_five_distinct_balanced_values_exception_20261210.md); narrowing the real box does not change it. The missing q tail and integral tails in the coefficient of M^5 are O((L^4/H²)Q^(−1/2+ε)), by the untwisted complete sum and the rapid decay in Z. Bessel thus discards O(H^(4+ε)L^(−3/2)) targets per box. Repeated variables account for only O(L^4) tuples, so cannot exhaust a ≫L^4/H² count on more than O(H²) targets per box.

Cover [X,2X] with O(H/L) of these target windows, taking H=X^(1/3). Summing the bounds gives O(H^(5+ε)L^(−5/2)+H³/L) exceptions. All the chosen individual values differ from N/5 by O(H²L). Substitution gives the asserted exponents. In particular this proves a genuine shrinking balance window without an assumption about the distribution of the exceptional targets.

## Archive transfers and next pointwise obstacle

- [March transfer-matrix weight formula](https://github.com/eliottcassidy2000/math/commit/f7f8c0ed81e27a9c38b11db4be247d6fd36784a1): the correct complete energy may have extra layers, not just a leading sector. Here that is literal h≠0 energy on the rational satellites.
- [July window-correlation calculus](https://github.com/eliottcassidy2000/math/commit/695f583590dbf8a02034f6deb77c59acd3729bd2): localize a true window around each shifted center and price the overlaps before interpreting the global count.
- [December stationary escape and high-cutoff clock](https://github.com/eliottcassidy2000/math/commit/d20adf78630a4554e19d7c738cbebf2c465a6db8): separate ordinary and exceptional escape scales. No probabilistic independence is used in the present estimates.

The integrated stationary modes are not the limiting term at θ=4/5; the ordinary minor-arc Weyl/eighth-moment budget is. To go farther below this balance scale or settle individual exceptions needs a sharper minor-arc moment, a genuinely different pointwise covering argument, or both.
