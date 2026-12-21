# The bounded second-order term of the Collatz small-wall law

For each fixed dyadic phase u∈[1/4,1/2), put b=2^(−m)u. The [logarithmic second-order law](riemann-collatz-small-wall-logarithmic-second-order.md) has a convergent phase-dependent constant term:
```
1−R(b) = b A/2 + b² m A²/4 + b²(AB/4+K/2) + o(b²),
```
where the constants below use only the **un-killed** odd-time chain. This is for the continuous fair-bit comparison; it is not an arithmetic orbit statement. The formula uses m rather than log₂(1/b); the latter convention adds A² log₂(u)/4 to the bounded coefficient.

## Definitions

Let P be the fair post-odd kernel with maps T_e(x)=1/2+(3/2)2^(−e)x and probability 2^(−e−1), e≥0. Let μ be its stationary law. Set k(x)=ceil(log₂(x/u)), g(x)=2^(−k(x))/u, A=μ(g)=F(u)/u, B=μ(k g). Define
```
D f(x) = Σ_e 2^(−e−1)(e−1) f(T_e(x)),
K = A Σ_{j≥0} [ (1/2) μ(D P^j g) + A − (P^j g)(1/2+) ].
```
The right-hand limit at 1/2 is important: a killed block would land strictly above 1/2 when its final odd symbol is included. Even when u makes a later reset trajectory land exactly on a dyadic wall, this determines the relevant side. The series converges absolutely by the centered exponential mixing bound in the previous note (also applied to the zero-mass signed measure μD of finite weighted variation).

## Linear response along a ray

Use geometric block-length tilt s=1+z with z=bA/2+O(b²m) and normalized geometric kernel P_s. In weighted variation the kernel admits P_s=P+zD+O(z²), since the second derivative of the geometric weights is summable with the a-moment weight. If ν_j is the law conditioned on the first j tilted blocks surviving, define Δ_j=ν_(j+1)−ν_j P. The preceding proof gives weighted variation O(b), and ν_j tends weakly to μ uniformly at late times as b↓0. The kill mass divided by b tends to A: h_s/b tends to g on compacta with the same jump locations, and μ has no atoms. The replacement mass after conditioning has normalized landing law tending to μ. The removed mass instead lands in (1/2,1/2+3b/2]. For every fixed j, P^j g is bounded with right limits and at most countably many discontinuities: each term is a step function pulled back by affine maps, and the tails of the series over words converge uniformly. The same holds after D. Hence in testing against P^j g the scaled discrepancy tends, at late times, to
```
Δ/b → (A/2) μD + A(μ − δ_(1/2+)).
```
For clarity the right-limit delta is only notation for evaluation of these tests from above, not a second physical state.

Telescoping ν_j−μ against g now gives (ν_j(g)−A)/b → K in the late-time, small-wall limit. Namely the initial contribution after j steps is exponentially small; truncate the discrepancy sum after a fixed number of terms and use the displayed limit term by term; the omitted tail is uniformly exponentially small after division by b, by the weighted variation bound and the centered mixing estimate. Equivalently the error can be made o(1) uniformly for all sufficiently late j, taking b small.

## Reconstruct the bit rate

Since k_b(x)=m+k(x), the conditional tilted block death probability is
```
ν_j(h_s) = b A + b z (m A+B) + b² K + o(b²)
```
at late times. The quadratic Taylor error in the length tilt is O(b z²(1+m²))=o(b²); for the term b z B, weak convergence against k g suffices (bounded, only countably many jumps). In the term m A, replacing ν_j(g) by A costs O(b² z m)=o(b²).

The full-block weight is c_s(1−ν_j(h_s)), with c_s=1+2z+2z²+O(z³). Setting the resulting late-block factor to one places the radius at
```
z = b A/2 + b² m A²/4 + b²(A²/4+AB/4+K/2) + o(b²).
```
This is an upper/lower radius bracket: perturb the stated z by ±ε b² and the late-block factor is strictly above/below one for b small. The incomplete trailing even prefix multiplies the complete-block series by a bounded factor and leaves its radius unchanged. Taking the reciprocal cancels the A²/4 term and gives the escape formula.
