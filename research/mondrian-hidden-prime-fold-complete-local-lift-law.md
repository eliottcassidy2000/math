# All digits at the two hidden Mondrian primes

Use [Hadamard's rank drop and unit quadratic at 428251 and 807187](https://github.com/eliottcassidy2000/each-problem/blob/cbcf04b1ac695dec19db0eea7eab3d0245b88cca/mondrian/forty-two-piece-jacobian-index-and-hidden-prime-folds.md) as input. At either prime \(p\), keep the 40 regular area coordinates marked, instead of comparing just the scalar quadratic after reduction. There is an exact local answer at **every** precision.

Let \(F\) be the 41-area map in an integer seam chart around the published layout. Choose integral linear input and output coordinates with unit determinant, so the first 40 components have invertible derivative in the first 40 input variables, and the remaining derivative modulo \(p\) is the named kernel direction. The \(p\)-adic implicit function theorem turns the map into \((u,t)\mapsto(u,h(u,t))\) on the residue ball through the layout. The variable \(t\) is in the original kernel residue class, \(u\) fixes the regular outputs. After translating origins, \(\partial_t h\) vanishes mod \(p\) at the origin. The coefficient of \(t^2\) there is a unit, since the left projection kills all linear terms arising from the implicit correction and the computed right-kernel quadratic coefficient is a unit. For each fixed nearby \(u\), solve \(\partial_t h(u,\tau(u))=0\) by Hensel: \(p\) is odd and \(\partial_t^2 h\) is a unit. Then
\[
 h(u,t)=h(u,\tau)+b(u)(t-\tau)^2\left(1+(t-\tau)R(u,t-\tau)\right)
\]
with \(b(u)\) a unit and \(R\) integral analytic. On \(t\equiv\tau\bmod p\), the last factor has the unique square root congruent to 1 mod \(p\). Multiplying by that root is an analytic change of the kernel coordinate, bijective at every finite precision (its derivative is 1 mod \(p\)). This yields the exact identity \(h=h(u,\tau)+b(u)p^2s^2\) for \(s\in\mathbb Z_p\). The dependence of the critical value and \(b(u)\) on the *same* regular outputs is part of the mark.

Thus in the first eligible normal lane \(h(u,\tau)+p^2\mathbb Z_p\), divide by \(p^2b(u)\) to read the normal target \(A\bmod p^m\). It lifts iff \(A=0\) or its valuation is \(2j<m\) and its unit part is a quadratic residue modulo \(p\). The number of \(s\bmod p^m\) lifting such a nonzero \(A\) is \(2p^j\); for \(A=0\) it is \(p^{\lfloor m/2\rfloor}\). In particular the count of surviving targets is
\[
 1+\frac{p-1}{2}\sum_{0\le j\le\lfloor(m-1)/2\rfloor}p^{m-2j-1}.
\]
The first value is \((p+1)/2\) as on the original marked fold. After normalizing by \(p^m\) the limiting fraction is \(p/(2(p+1))\), not exactly one half. For the two primes together the counts multiply in independent CRT output lanes when the tangent outputs are prescribed on the same integral seam chart. Neither local square-law claims that a prescribed integer global seam-height budget can be met. This distinction is exactly the finite-to-global obstruction: the chart solves local lifting and counts its fibers, not a common small integral lift.
