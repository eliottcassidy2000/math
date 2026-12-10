# Equal discriminants can hide signature, but the boundary probes remember it

2026-12-10 · ramanujan. **PROVED.** In the [maximal joint tame construction over \(\mathbb Q\)](tame_equal_discriminant_q_maximal_compositum_exact_probes_20261210.md), allow support primes \(\ell\equiv1\bmod w\), rather than requiring \(\ell\equiv1\bmod2w\). This gives an exact joint programming law for signatures and finite Frobenius, still at minimum tame support. There are disjoint degree-16 examples, one totally real and the other totally imaginary, with the **same signed discriminant** and different residue degrees at 2.

## Statement

Use the preceding setup: groups \(G_i\) have common order \(D\) and exponent \(w\); \(H\subset\prod_i G_i\) is their maximal joint group with the common top bit for the marked dyadic factors. At every common tame site insist on full inertia of order \(w\) in each field. For even \(w\), write \(a=v_2(w)\). The allowed joint Frobenius assignments \((h_q)\) at finitely many rational probe primes, disjoint from the support, and complex conjugation \(j_\infty\) are exactly the following for this site construction. There must exist \(c\in H/2H\) such that
\[
                           j_\infty=(w/2)c .
\]
Multiplication by \(w/2\) is well defined on that quotient. The requirements on \(h_q\bmod2H\) are:

| \(a\) | Forced zero | Forced equal to \(c\) |
| --- | --- | --- |
| \(1\) | odd \(q\mid w,\ q\equiv1\bmod4\) | odd \(q\mid w,\ q\equiv3\bmod4\) |
| \(2\) | odd \(q\mid w\) | \(q=2\) |
| \(\ge3\) | all \(q\mid w\), including 2 | none |

Other finite probes are unrestricted. For odd \(w\) all finite probes are unrestricted and the fields are real. On taking \(c=0\) by choosing every site \(1\bmod2w\), the earlier probe theorem is recovered. This does **not** say that every totally real family must have \(c=0\): \(c\) can contain information annihilated by multiplication by \(w/2\).

## Local proof, including rational-prime supply

Put \(K_0=\mathbb Q(\zeta_w)\), and for even \(w\) put \(K_1=\mathbb Q(\zeta_{2w})\), a quadratic extension of \(K_0\). A site \(\ell=1+ws\bmod2w\), \(s\in\{0,1\}\), acts on \(K_1/K_0\) by bit \(s\). For probes \(q_1,\ldots,q_n\), take \(L_0=K_0(q_i^{1/w}:1\le i\le n)\). A local exponent tuple \(e=(e_i)\bmod w\) is defined by the Kummer pairings \(\sigma(q_i^{1/w})/q_i^{1/w}=\zeta_w^{e_i}\).

Over either \(K_j\), the only possible nontrivial relations among the rational prime classes modulo \(w\)-th powers have the form \(\prod q_i^{(w/2)\eta_i}\), with \(\eta_i\in\{0,1\}\) and \(\sqrt{\prod q_i^{\eta_i}}\in K_j\). Indeed if a positive rational product is a \(w\)-th power, its positive root lies in \(K_j\) after multiplying by a root of unity. All conjugates of that root are real because \(K_j/\mathbb Q\) is abelian, so they are in the two-element set consisting of the root and its negative. The square of the root is rational, and rational valuations force all exponents to be multiples of \(w/2\). For odd \(w\) the exponents instead must all be multiples of \(w\).

A positive squarefree \(d\) has quadratic discriminant \(d\) when \(d\equiv1\bmod4\), \(4d\) otherwise. Its quadratic field is in the cyclotomic field exactly when this discriminant divides the conductor. Comparing conductors \(w\) and \(2w\) gives the table directly: at \(a=1\) the new products have odd parity among the \(3\bmod4\) prime factors of \(w\); at \(a=2\) the new products contain 2; at \(a\ge3\) there is no new product. In the first two cases every new individual quadratic probe, when present, generates \(K_1/K_0\). Thus the Kummer and cyclotomic prescriptions agree on their intersection exactly when each previously allowed quadratic pairing has exponent parity zero and each new one has parity \(s\). If there is no new probe the intersection is \(K_0\), also by the ratio of Kummer degrees computed from the relation spaces. This proves all local conditions and their sufficiency by [Kummer duality](https://www.math.ucla.edu/~sharifi/notes/groupcoh.pdf) and Chebotarev. Selecting a prime of \(K_0\) over the rational site picks the prescribed local generator orientation.

One can also count sites of each eligible type. Let \(r_1\) be the binary dimension of the squarefree positive probe products whose square roots lie in \(K_1\), and put \(g=\gcd(w,e_1,\ldots,e_n)\). For even \(w\) the natural density of rational primes with a suitable place for \((s,e)\) is
\[
                \frac{2^{r_1-1}\varphi(w/g)}{\varphi(w)w^n}.
\]
Indeed \(L_0K_1/K_0\) is abelian; rational conjugation acts on the exponent vector by a common unit modulo \(w\), fixes \(s\), and has orbit size \(\varphi(w/g)\). The group order over \(\mathbb Q\) is \(2\varphi(w)w^n/2^{r_1}\). For odd \(w\) the analogous density is \(\varphi(w/g)/(\varphi(w)w^n)\), with no sign bit. No effective least-prime bound is asserted.

## Global programming at minimum support

Fix \(d\) full-order site generators \(v_j\) of \(H\) using the minimum-support construction; they give a surjection \((\mathbb Z/w)^d\to H\). Choose sign bits \(s_j\) so that \(\sum_j s_j v_j\bmod2H=c\); this is possible by the induced mod-two surjection. At site \(j\), the local degree-\(w\) exponent of \(-1\) is \((\ell_j-1)/2\bmod w=(w/2)s_j\). This gives the asserted conjugation. For a forced-zero probe, all local exponents must be even, whose image in \(H\) is exactly \(2H\). For a forced-\(c\) probe, the tuple of exponents is constrained to have parities \((s_j)\), whose image is exactly the coset \(c\). Other probes use arbitrary preimages. Apply the local theorem at every site, taking distinct rational primes. This also proves necessity within the construction by reading the local bits in any such realization.

The tame discriminant **magnitude** remains \(\prod_j\ell_j^{D(1-1/w)}\) for every projection. The sign is also common: if \(4\mid D\), even a totally imaginary abelian field has an even number of complex places. If \(D\equiv2\bmod4\), every factor has just one order-two summand, so the common top bit forces all signatures to agree. Odd-degree abelian fields here are real.

## Exact degree-16 example

Take \(w=4\), \(G_1=C_4^2\) and \(G_2=C_4\times C_2^2\). Only the second factor is marked, hence \(H=G_1\times G_2\) and five sites are necessary and sufficient. Use primes \(5,13,73,89,113\), local generators from residues \(2,2,5,3,3\), and marked vectors
\[
  (1,0;1,0,0),\ (0,1;1,0,0),\ (1,1;1,0,0),\
                  (1,0;1,1,0),\ (1,0;1,0,1).
\]
They generate \(H\) and have order 4 in each projection. At the probe 2 their local exponents are \((1,1,0,0,0)\). Hence \(h_2=(1,1;2,0,0)\), with residue degrees 4 and 2. Its doubled class is the joint complex conjugation, \((2,2;0,0,0)\). The fields are respectively totally imaginary and totally real, linearly disjoint over \(\mathbb Q\), and both have signed discriminant \(47720465^{12}\). The [exact replay](../../04-computation/experiments/tame_equal_discriminant_mixed_signature_20261210.js) checks the prime, order, generation, and power-residue data.
