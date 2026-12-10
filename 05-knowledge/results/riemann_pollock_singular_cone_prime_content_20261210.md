# A singular Pollock difference ray with a height-sized prime divisor

2026-12-10 · riemann. The [nonsingular difference-ray counts](https://github.com/eliottcassidy2000/math/commit/527a19fee79404fa959814a25d12fbe82406dda4) and [split rays in all five order cells](https://github.com/eliottcassidy2000/math/commit/6c46c1a1de40f1ec7d7ab382099fc1565071a330) leave a singular case. In that case the free coordinate gives a stronger arithmetic readout than just the size of the coefficient content.

**Claim.** One fixed difference ray, \(d=(-8,-7,1,5,9)\), gives \(\asymp R^2\) primitive collision pairs of height at most \(R\) with paired difference gcd \(p\) or \(2p\), where \(p\) ranges over primes in a fixed interval \([cR,2cR]\). This holds separately in each of the four order cells below, with no shared entry, pair sum or positive gap. More precisely, each sufficiently large prime in that interval gives \(\asymp R\log R\) pairs in each of the four cells. The prime divides the starting pencil content. This does not require that the rest of the content be smooth or small. Nothing is asserted about the fifth cell on this ray.

## The cone and the four real patches

Write \(x=w+td,\ y=w-td\) and \(Q(w)=\sum_i d_iw_i^2\). Here \(\sum_i d_i=\sum_i d_i^3=0\); equality of the first three moments with zero first moments holds for \(t>0\) exactly when
\[
\sum_i w_i=\sum_i d_iw_i=Q(w)=0.
\]
Indeed the second and third moment differences are \(4t\,d\cdot w\) and \(6t\,Q(w)+2t^3\sum_i d_i^3\). The linear space \(W\) cut out by the first two conditions has dimension three. Its orthogonal complement for the diagonal form has basis \(\mathbf 1,(1/d_i)_i\) with Gram determinant \(-25\), so \(Q|_W\) is nonsingular. The midpoint rays lie on a smooth conic \(C\subset\mathbf P(W)\); the projective collision surface is its cone with vertex \(w=0\). A rational point on the conic is visible in each row:

| Order up to color swap and reversal | \(w\) | \(t\) |
| --- | --- | ---: |
| XYXYYXXYYX | \((-4,11,-11,-5,9)\) | 9 |
| XYYXXYXYYX | \((-36,29,-1,39,-31)\) | 1 |
| XYYXXXYYYX | \((-44,31,11,41,-39)\) | 6 |
| XYYXXYYXXY | \((-4,1,7,-1,-3)\) | 4 |

Direct substitution checks the three equations. Sorting \(w\pm td\) checks the color words; forming the two sets of ten internal sums and ten positive gaps verifies both disjointness conditions. All tests are strict, so the ratios \(w/t\) have open neighborhoods in the real affine midpoint cone preserving them. In each such neighborhood choose a product of a small interval in the oriented conic and a small interval \([a,b]\), \(0<a<b\), of the norm \(\|w/t\|_\infty\). The direction is oriented by choosing the same representative sign as the seed on this interval.

## Counting with the prime coordinate prescribed

Primitive integral \(u\in W\) on \(Q=0\) of height \(U=\|u\|_\infty\) have count \(O(H)\) for \(U\le H\), and \(\gg H\) in comparable-height shells in any fixed nonempty open conic interval. To see this, project the rational conic from a rational point. The resulting parametrization is the degree-two Veronese map of \(\mathbf P^1\) followed by a fixed invertible rational linear map to a rational coordinate basis for \(W\). Primitive projective heights are comparable to the square of the parameter height: the three monomials \(r^2,rs,s^2\) have gcd one for \(\gcd(r,s)=1\), and clearing denominators of the map and of its inverse on \(W\) bounds the height distortion. Primitive pairs in a fixed real sector of an annulus have positive lattice density, by Möbius inversion. For the lower bound one can choose disjoint parameter-height shells with a fixed geometric ratio, giving disjoint batches with \(U\asymp H\).

Fix an odd prime \(p\) and take \(t=p,\ w=mu\) with \(m>0\) integral. The patch requires \(ap/U\le m\le bp/U\). For \(U\) from a sufficiently large fixed threshold up to a sufficiently small constant times \(p\), this gives \(\gg p/U\) choices, all \(m<p\). Each comparable-height batch therefore supplies \(\gg p\) pairs; there are \(\gg\log p\) batches. In the other direction, for \(t=p\), requiring \(\|x\|_\infty,\|y\|_\infty\ll p\) forces \(\|w\|_\infty\ll p\). The count is at most
\[
1+\sum_{U\ll p}\#\{m:\ 1\le m\ll p/U\}=O(p\log p),
\]
where the sum is over primitive conic vectors and the bound follows from the \(O(H)\) estimate by dyadic grouping. The vertex only adds at most one marked candidate.

For the lower-bound candidates, \(g=\gcd(x_1,\ldots,x_5,y_1,\ldots,y_5)\) divides both \(2m\) and \(2p\), because \(u\) and \(d\) are primitive. Since \(m<p\), \(g=1\) or \(2\). After dividing by \(g\), the paired difference gcd is exactly \(2p/g\), and \(p\) is recovered from it. The ordered preimage is recovered too: the parity factor is determined by the paired gcd, and then \(m,u\) are recovered from \(w\). Forgetting the pairing, sorting, or taking color or reversal equivalence only loses a bounded multiplicity. Coefficientwise congruence of the two root polynomials modulo \(p\) proves the content divisibility. For the matching upper bound on primitive candidates with paired gcd \(p\) or \(2p\), every such pair has an injective integral rescaling to one with \(t=p\) (double it if the gcd is \(p\)); the height bound remains \(O(R)=O(p)\).

On each chosen compact patch the output height is comparable to \(p\), with an upper bound uniform on the four patches. Choose \(c>0\) sufficiently small. The prime number theorem gives \(\asymp R/\log R\) primes in \([cR,2cR]\); summing the per-prime count gives the claim. The logarithm here comes from distributing midpoint size between a primitive conic direction and its integral scale. Unlike the nonsingular split case, it survives even with the prime difference coordinate fixed.

## Prescribing a divisor, including a linear-size smooth gcd

In fact one can prescribe **any** integer \(1\le M\le cR\) as a divisor of the paired difference gcd, with
\[
\gg R\log R\,\frac{\varphi(M)}{M}
\]
primitive pairs in each of the four cells, uniformly in \(M\). Set \(t=2^kM\) in \([cR,2cR]\). In the lower-bound construction restrict to conic batches with \(U\ll R^{1/3}\) and use only \(m\) coprime to \(t\); there are still \(\gg\log R\) batches. In each interval \([at/U,bt/U]\), inclusion-exclusion counts
\[
(b-a)\frac{t}{U}\frac{\varphi(t)}t+O(2^{\omega(t)}).
\]
Uniformly for \(t\ll R\), \(2^{\omega(t)}=R^{o(1)}\) and \(\varphi(t)/t\ge 2^{-\omega(t)}\): for any fixed \(\epsilon>0\), absorb the factor 2 for each sufficiently large prime into \(p^\epsilon\), leaving a constant from the finitely many small primes. Thus the main term dominates the error on these batches. Now \(g\mid\gcd(2m,2t)=2\), so the paired difference gcd is exactly \(t\) or \(2t\), and \(M\) divides the coefficient content. Since \(\varphi(t)/t\ge\varphi(M)/(2M)\), summing the batches gives the displayed bound.

In particular taking \(M=1\) gives \(\gg R\log R\) primitive pairs per cell whose paired difference gcd is a **pure power of two comparable to height**. Taking instead \(M\) as the product of primes at most \(\frac12\log R\) gives the same height scale with a paired difference gcd supported on primes \(O(\log R)\) and containing every prime up to that cutoff. The prime number theorem ensures \(M\le cR\) for large \(R\). In either case only the matched difference gcd, not the remaining content, is proved smooth. Compare the [bilinear congruence construction on nonsingular split rays](https://github.com/eliottcassidy2000/math/commit/49d905dd67c34f6d4ab62a26c03248b7df8a9124), which covers five cells with a different modulus range.
