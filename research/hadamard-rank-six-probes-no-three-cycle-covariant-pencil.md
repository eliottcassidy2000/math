# Rank-six probes: no diagonal three-cycle-covariant corank-one pencil

The [binomial exclusion](hadamard-tower-rank-six-binomial-pencil-obstruction.md) rests on the order-three scalar subgroup of F₆₄. It extends to an arbitrary number of monomials when the entire pencil preserves a diagonal three-cycle.

Put K=F₆₄, ω∈K of order three. Suppose a binary bilinear pencil B:K×K→K obeys
```
B(ωv, ω^k x) = ω^h B(v,x),     k,h ∈ Z/3Z.
```
No such pencil can be the complementary corner of a seven-probe rank-six bank. This is independent of either linear border and invariant under independent binary changes of charts.

Indeed, the corner must have corank one at each v≠0 and both its left and right nonzero kernel vectors must vary injectively with v (otherwise a linear border cannot take value 1 at both sites and at their sum on the same kernel vector). If k=0, the right kernel is constant on every three-cycle v,ωv,ω²v. If h=0, the output image, hence left kernel, is constant on that three-cycle. Thus k,h must both be nonzero.

Write B(v,x)=Σ c_ab v^(2^a) x^(2^b), 0≤a,b<6; the binary bilinear expression in these coordinates is unique, since the six linearized monomials are a basis for binary-linear maps K→K over K. Covariance implies, for every nonzero coefficient,
```
2^a + k 2^b ≡ h mod 3.
```
Both summands lie in {1,−1}. To have a nonzero sum h, they must have the *same* sign, uniquely determined by h. In particular all active x exponents b have the same parity. For each fixed v, its map in x is therefore F₄-linear or F₄-semilinear with Frobenius squaring. Its kernel is an F₄-vector space, so its binary rank is even, not five.

Thus a successful rank-six pencil has to break this symmetry somewhere, not merely enlarge its monomial support. This does not cover three-cycle actions on the three legs that are not conjugate to scalar actions, and it does not settle the unrestricted rank-six problem.
