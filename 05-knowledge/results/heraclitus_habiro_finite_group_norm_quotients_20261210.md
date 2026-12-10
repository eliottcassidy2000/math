# Finite automorphism groups of the curved Habiro model have norm-coordinate quotients

Let \(R\) be the curved Habiro Laurent algebra over \(K=\mathbf F_p((u))\), and let \(G\) be a finite subgroup of its continuous \(K\)-algebra automorphisms. With the original Laurent coordinate \(t\), put
\[
                          s_G=\prod_{\sigma\in G}\sigma(t).
\]
Then \(R^G\) is precisely the image of the continuous substitution \(t\mapsto s_G\), so it is topologically another copy of the same curved model. The extension \(R/R^G\) is finite free with basis \(1,t,\ldots,t^{|G|-1}\) and is a finite étale \(G\)-torsor, including for wild \(p\)-groups. If \(N\) is normal in \(G\), the norm coordinate for \(G/N\) on \(R^N\), using the coordinate \(s_N\), is **exactly** \(s_G\). This is an internal fact about the induced curved model, not a claim about Scholze's actual chart.

## Fixed ring and torsor

Every continuous automorphism has Gauss valuation zero and residual \(t\)-order one by [the substitution and exact-degree theorem](https://github.com/eliottcassidy2000/math/commit/6b8cb9e6). Its image of \(t\) belongs to the bounded-coefficient subfield \(E\). Thus \(s_G\in E^\times\) has valuation zero and residual order \(|G|\), since reduction in \(E\) is multiplicative. It is fixed by \(G\). The continuous substitution with this coordinate has image \(A\subseteq R^G\) and makes \(R\) finite free over \(A\) of rank \(|G|\), with the stated basis and its topological version.

The [domain theorem for the model](https://github.com/eliottcassidy2000/math/commit/34cc692a0f012aca81d3024e8c95982b4ccdc4b9) lets us pass to fraction fields. The finite field extension \(\operatorname{Frac}(R)/\operatorname{Frac}(A)\) has degree \(|G|\) and that many distinct \(A\)-automorphisms, so the fixed fraction field is \(\operatorname{Frac}(A)\). Inside \(\operatorname{Frac}(R)\), one has \(R\cap\operatorname{Frac}(A)=A\): multiply a proposed fraction by its denominator in \(A\) and compare coordinates in the free basis, whose first vector is 1. Hence \(R^G=A\).

The orbit polynomial \(\prod_{\sigma\in G}(T-\sigma(t))\) lies in \(A[T]\), and it presents the extension by the free basis. Every difference \(\sigma(t)-\tau(t)\) for \(\sigma\ne\tau\) is a nonzero bounded-coefficient series, hence a unit by [Fermat's unit criterion](https://github.com/eliottcassidy2000/math/commit/12b84a26bcc6b9f239c200363055475655052a6a). Indeed equality on \(t\) would imply equality of the automorphisms by density of the Laurent polynomials. Thus the presentation is finite étale and the Chinese remainder theorem identifies \(R\otimes_A R\) with \(\prod_{G}R\). These finite free identifications are also topological: the basis theorem gives the product topology, and the Chinese remainder formulas use fixed ring coefficients and fixed unit reciprocals. Finally
\[
 \prod_{\sigma\in G/N}\sigma(s_N)
   =\prod_{\sigma\in G/N}\prod_{\tau\in N}\sigma\tau(t)=s_G .
\]

## Tame and wild examples

For a tame group (order prime to \(p\)), the leading residual coefficient gives a homomorphism \(\chi:G\to\mathbf F_p^\times\) with trivial kernel. In fact a prime-to-\(p\) torsion substitution tangent to the identity in the residual \(t\)-coordinate is the identity there: its first nonlinear coefficient adds under iteration. If the residue substitution is already the identity, the first nonzero \(u\)-adic coefficient of \(\sigma(t)-t\) also adds under iteration, since the action fixes \(u\) and is the identity on the residue field of \(E\). A prime-to-\(p\) iterate cannot kill it. Thus the tame group is cyclic of order \(m\mid p-1\). Its single simultaneous linearizing coordinate is
\[
             y=\frac{1}{m}\sum_{\sigma\in G}\chi(\sigma)^{-1}\sigma(t).
\]
It has residual order one, hence is an automorphism coordinate, and satisfies \(\tau(y)=\chi(\tau)y\). In that coordinate the quotient reads \(y^m\).

For a wild example let \(a\in u\mathbf F_p[[u]]\setminus\{0\}\) and let the group act by \(t\mapsto t+ja\), \(j\in\mathbf F_p\). All these substitutions are continuous automorphisms of order dividing \(p\). Its norm coordinate is
\[
                     s_G=t^p-a^{p-1}t .
\]
Although its residual order is \(p\), the quotient is finite étale: the displayed polynomial has derivative \(-a^{p-1}\), a unit in \(K\). So a purely inseparable residual coordinate does not imply a radicial map in the curved algebra. The difference between this quotient and \(t\mapsto t^p\) is exact.

Archive prompts: the [marked toric logarithms](https://github.com/eliottcassidy2000/math/commit/f0f1553bc51c92bbefe3c7bff1e68b2bf6f88e96) suggest distinguishing a chosen quotient coordinate from its abstract degree; the [fixed-path tiling count](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94) suggests keeping the marked basis through contraction rather than only the rank.
