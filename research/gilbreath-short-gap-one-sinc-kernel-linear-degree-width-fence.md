# High-degree four-hole cancellation needs linear extra width beyond divisibility

For the short-gap-one, even-start frozen shape {a,a+1,a+z,a+z+1}, with z even, let d tend to infinity along boards attaining cancellation through degree d. Write P=8b for physical width. Then
```
liminf b/(d z) ≥ 1/(8 α) = 1.271874…,
where ∫_{−α}^α (sin u/u)^2 du = π/16.
```
Thus the first-moment bound b≥8z misses a factor growing linearly with d. Combined with the [exact divisibility](https://github.com/eliottcassidy2000/math/blob/4687163195c4607e074436e43c1648632ce1c9f2/research/gilbreath-short-gap-one-all-degree-exact-dyadic-valuation.md), the width is at least (10.175…−o(1)) d·2^(4e−s₂(e)−1), where e is the largest even integer at most d−4. This does not give a matching upper bound or concern prime gaps.

## A degree-limited localized test

Both missing pairs are complete, so there are no lone signs. The [positive box identity](https://github.com/eliottcassidy2000/math/blob/c34cfb8ef92a9d060856381df8da5824faaf2b07/research/gilbreath-octic-positive-box-geometry.md) holds on every polynomial of degree at most d−4, by the same exact quotient conversion at general degree. The signed full-pair bank has weights ±1. The box is five translates, with respective weights 1,2,2,2,1, of consecutive half-integer-spaced lists of length z. It is centered at c=a/2+z/4 in pair slots. Its mass is 8z. Testing any nonnegative polynomial q gives box(q) ≤ Σ_{j=0}^{b−1} q(j), where retaining the two blocked sites only inflates the right-hand side.

Choose the largest odd m with 2m−2≤d−4, and set
```
Q_m(x) = (sin(m arcsin x)/(m x))²,   x=(j−c)/b.
```
The numerator for odd m is an odd polynomial of degree m, so this is a nonnegative polynomial of degree 2m−2, with value one at zero. On the full bank |x|≤1. The elementary multiple-angle estimate |sin(m θ)|≤m|sin θ| gives Q_m(x)≤min(1,1/(m²x²)). With u=m x, it tends uniformly on bounded u to (sin u/u)².

The mesh ε=m/b tends to zero, since z already grows exponentially in d and the mass bound gives b≥8z. On the full bank, multiply the test sum by ε. The resulting Riemann sum is asymptotically at most ∫_R sinc²(u)du=π, uniformly in translation, using the integrable envelope min(1,u^−2). The integral identity also follows by integrating (1−cos 2u)/(2u²) by parts and applying the exponentially damped sine integral. Extending the sum in the limiting comparison does not require evaluating Q_m outside its physical domain.

Now pass to a subsequence on which b/(m z)→λ. If λ is infinite there is nothing to prove. If finite and positive, the five box meshes have spacing ε/2, endpoints tending to ±1/(4λ), and relative shifts tending to zero. Their ε-weighted contribution therefore tends to
```
16 ∫_{−1/(4λ)}^{1/(4λ)} sinc²(u) du.
```
If λ=0, every fixed bounded interval is eventually covered by each mesh, so the lower limit is at least 16π, also impossible. Capacity forces λ≥1/(4α). Finally m/d→1/2. This is a real-space concentration obstruction in addition to the independent arithmetic divisibility obstruction. It does not assert a sharp constant among all possible polynomial tests.
