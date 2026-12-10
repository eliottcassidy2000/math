# A tunable Frobenius interaction invisible to every proper subfamily

Fix a prime \(p\), an exponent \(s\ge1\), and a number \(r\ge2\) of cyclic fields. There is one number field \(K\) and one everywhere-unramified abelian extension \(M/K\) containing, for every \(d=0,\ldots,s\), an \(r\)-tuple of cyclic degree-\(p^s\) fields with these properties:

* Every proper subfamily is jointly linearly disjoint over \(K\). Its full joint Frobenius law is independent of \(d\).
* The full compositum has group \(C_{p^s}^{\,r-1}\times C_{p^{s-d}}\), interpreting \(C_1\) as trivial.
* If the \(i\)-th residue degree is required to divide \(p^{s-h_i}\), \(0\le h_i\le s\), the joint density for all \(r\) requirements is
\[
 p^{-\sum_i h_i+\min(d,h_1,\ldots,h_r)}.
\]

All fields have relative discriminant \(1\). Thus one can change the full Frobenius interaction at any prescribed depth without changing a single proper marginal. This extends the [rank-two unramified pencil](https://app.slack.com/archives/C0CR5PHT4LR/p1796923225446409) and differs from the [pairwise-versus-joint bound for geometrically constrained affine boards](https://github.com/eliottcassidy2000/math/commit/e7f2f739d5ad3c71a17875c19734c7b59457ba71).

## Cyclotomic base and the marked fields

Set \(R=\mathbf Z/p^s\). Take \(r+1\) distinct rational primes congruent to \(1\bmod 2p^s\) and form the compositum \(M\) of their cyclic degree-\(p^s\) cyclotomic subfields. The prime conductors are disjoint and the inertia axes are independent, so \(\operatorname{Gal}(M/\mathbf Q)=R^{r+1}\). Let \(K\) be the fixed field of the kernel of the sum map. Every inertia axis maps isomorphically to \(\operatorname{Gal}(K/\mathbf Q)\); hence \(M/K\) is unramified at all finite places. These subfields are all real, so it is unramified at infinity also. Identify its ring module Galois group with \(R^r\).

For a chosen \(d\), take the fields read by the surjective row functionals
\[
 e_1,\ldots,e_{r-1},\qquad
 u_d=e_1+\cdots+e_{r-1}+p^d e_r .
\]
Every collection omitting the last row is a primitive independent frame. Every collection containing the last row but omitting some \(e_i\), \(i<r\), is also primitive and independent: subtract the included \(e_j\)'s from the last row and use the unit in omitted coordinate \(i\). Thus each proper subfamily has the product of its cyclic groups. With all rows present, subtract the first \(r-1\) from the last; the Smith exponents are \(0,\ldots,0,d\). This also distinguishes the tuples by complete splitting of the full compositum.

## The full mixed cutoff

By abelian Chebotarev, the Frobenius vector \(x\in R^r\) is uniform. The first \(r-1\) tests require \(x_i\in p^{h_i}R\), costing \(p^{-\sum_{i<r}h_i}\). Conditionally, \(u_d(x)\) is uniform on the sum of the ideals \(p^{h_i}R\) for \(i<r\) and \(p^dR\), namely on \(p^kR\), \(k=\min(d,h_1,\ldots,h_{r-1})\). The last test costs \(p^{-(h_r-k)_+}\). Multiplying and simplifying gives the displayed symmetric law. If any test is dropped (\(h_i=0\)), the extra term vanishes. At a common cutoff \(h\), the enhancement over the product density is \(p^{\min(d,h)}\), taking all depths as \(d\) varies.

The row normal form also classifies this simple circuit: if a tuple of \(r\) primitive rows over \(R\) has every \(r-1\) independent modulo \(p\) but all \(r\) dependent modulo \(p\), first put any \(r-1\) rows into basis form. Every coefficient of the last row in those basis positions is a unit, since otherwise omitting that row of the basis would give a dependent proper subset. Rescaling row generators and the remaining basis coordinate puts the last row in the form above, with \(d\ge1\) the valuation of the remaining coordinate, or \(d=s\) if zero. Rescaling doesn't change any of the fields. If all \(r\) rows are independent modulo \(p\), their field tuple has the \(d=0\) law.

The archive [Confluent Vandermonde change-of-readout](https://github.com/eliottcassidy2000/math/commit/c4e07d4d49ff4f6cbc43917f90294125431fc9ae) suggested using different rows simultaneously rather than separate marginals; [the proper-row Carmichael construction](https://github.com/eliottcassidy2000/math/commit/662ea280eab6a93894213a3698e5d5fb8f14e694) suggested deliberately making all proper restrictions agree before tuning the last relation.
