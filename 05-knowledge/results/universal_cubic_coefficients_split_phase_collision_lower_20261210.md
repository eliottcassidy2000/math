# Split-prime phase collisions improve the full-dimensional cubic lower bound

The [inert-only family](https://github.com/eliottcassidy2000/math/commit/797eb0a346e5a16bfd09c07f24acaee1d4656b59) supplies \(\gg B^3/(\log B)^{3/2}\) everywhere-locally onto coefficient triples; the [upper sieve](https://github.com/eliottcassidy2000/math/commit/65747cbbd945a5106113bb4e3078df41ed62249c) gives \(O(B^3/\log B)\). One can let one rail carry a genuinely growing split-prime part and get
\[
                    \gg B^3/(\log B)^{4/3}.
\]
No equidistribution of the inert coefficients modulo the split product is assumed. Equal phase vectors are counted by a collision inequality.

## The coefficient construction

Call odd primes \(p\equiv2\bmod3\) inert and write \(\mathcal I\) for squarefree products of these. Use coefficients
\[
                    (u,v,3dk),\qquad u,v\in\mathcal I,\quad k\in\mathcal I.
\]
The integer \(d\le\sqrt B\) is squarefree, supported on primes \(p\equiv1\bmod3\), excluding 7. Require \(u,v\le B,\ k\le B/(3d)\), \((uv,k)=1\), and that \(u\) and \(v\) have the same cubic class at every \(p\mid d\). Importantly, \(u,v\) need **not** be coprime to each other.

At 2 both first rails are odd, and at 3 the pattern is 001, so universality follows from the local tables. At 7 all coefficients are units: each rail sees a three-element set of residues, their sum covers the field by Cauchy–Davenport, and zero has a nonzero regular representation by the projective cubic's Hasse bound. At split primes dividing \(d\), the first two coefficients are units of equal cubic class, so a regular cancellation covers the nonunits and the smooth binary cubic covers the units, as in the [binary local rule](https://github.com/eliottcassidy2000/math/commit/5ca404186709a43219ef19cd083f3d5253f13014). At every other split prime all three coefficients are units. For an inert prime, either at least two coefficients are units, or \(p\mid(u,v)\) and \(p\nmid k\). In the latter case the valuations are 110: for unit targets use the unit rail by itself; for targets divisible by \(p\) set it to zero and divide the other two rails by \(p\). Those rails have unit coefficients (squarefreeness matters), and two unit-coefficient cubes are onto at inert primes by the cubing permutation and regular Hensel lifting.

## Counting without residue equidistribution

The [Frobenian mean-value theorem](https://ems.press/content/serial-article-files/48228#page=12) gives \(A(x)=|\mathcal I\cap[1,x]|\asymp x/\sqrt{\log x}\), with an asymptotic positive constant. There are uniformly \(\gg Z/\sqrt{\log Z}\) choices \(k\in\mathcal I\cap[1,Z]\), \(Z=B/(3d)\), that avoid all primes up to a sufficiently large fixed \(R\) and satisfy \(\sum_{p\mid k}1/p\le\eta\) for a sufficiently small fixed \(\eta>0\).

Indeed apply the same asymptotic \(A_R(x)\sim K_R x/\sqrt{\log x}\) after removing those small primes. For \(p\le\sqrt Z\), \(A_R(Z/p)/A_R(Z)\ll1/p\) with an absolute constant for sufficiently large \(Z\) at fixed \(R\); this follows uniformly from \(Z/p\ge\sqrt Z\). The expected sum of reciprocal prime divisors in \((R,\sqrt Z]\) is thus \(O(\sum_{p>R}p^{-2})\). Above \(\sqrt Z\) at most one prime divides \(k\), with reciprocal at most \(Z^{-1/2}\). Markov supplies the claim. The count is uniform here because \(Z\ge\sqrt B/3\). For each such \(k\), at least a fixed positive fraction of \(A(B)\) inert choices \(u\) are coprime to \(k\): the same bound \(A(B/p)/A(B)\ll1/p\) for small divisors and the trivial bound for the at-most-one divisor exceeding \(\sqrt B\) give this by the union bound.

Now divide these allowable \(u\)'s into \(3^{\omega(d)}\) bins, their vectors of cubic classes at the split factors of \(d\). If the occupancies are \(n_j\), the number of ordered same-vector choices \((u,v)\) is \(\sum n_j^2\), at least \((\sum n_j)^2/3^{\omega(d)}\) by Cauchy–Schwarz, regardless of the class distribution. Thus for a fixed \(d\) the number of triples is
\[
                   \gg \frac{B^3}{(\log B)^{3/2}}\frac{3^{-\omega(d)}}{d}.
\]
Finally the weight equal to \(3^{-\omega(d)}\) on the allowed squarefree split integers, and zero otherwise, has prime mean \(1/6\). Its harmonic sum up to \(\sqrt B\) is \(\asymp(\log B)^{1/6}\) by the same mean-value theorem and partial summation. The split/inert decomposition of \(3dk\) is unique, so summing over \(d\) gives the bound without duplications. The \(u=v\) diagonal contributes at most \(O(B^2)\), while the valuation at 3 distinguishes the third rail. Hence distinct coefficients have the same lower bound.

This narrows the remaining gap to a factor \((\log B)^{1/3}\). The current argument puts all split prime factors on one coefficient; allowing several split rails would require simultaneous phase constraints on different pairs with nonidentical twists. This proof is about universal local coefficients, not global representation.
