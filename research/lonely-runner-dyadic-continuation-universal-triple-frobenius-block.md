# Triple continuations recover the dyadic phase lattice at every size

For every physical dyadic quarter-band at N=2^h≥16, **all continuation reads of degree at most three span the full integer phase ledger**. This removes the finite grid cutoff in [the all-modulus calculation through N=16384](https://github.com/eliottcassidy2000/math/blob/36b19ca2d170bf5447b974d9501b995f014b8069/research/ramanujan-lonely-runner-dyadic-continuation-prime-classes-and-16384.md). Over odd characteristic the argument even works for any anti-periodic ±1 pattern. It does not prove that degree two fails at every larger grid, or produce a single square unimodular physical bank.

## Shrink the sign determinant to a Frobenius block

Write n=N/4=2^k and m=n/2. For an anti-periodic sign pattern f on Z/n, put F(X)=Σ_(i<m) f_i X^i. The surviving odd frequencies are exactly the primitive n-th roots ξ with F(ξ)≠0. We show that strictly more than half survive in each odd characteristic p.

Choose q=p if p≡1 mod 4 and q=p² otherwise. Put s=v₂(q−1), e=min(k,s), D=2^(k−e), and t=2^(e−1), so m=Dt. Each primitive n-th root has minimal polynomial X^D−η over F_q, where η is a primitive 2^e-th root in F_q. In fact ξ^D=η and the order of q modulo 2^k is D, by the binomial valuation v₂(q^(2^j)−1)=s+j. When D=1 the assertion just says the roots are in F_q.

Decompose F(X)=Σ_(i<D) X^i F_i(X^D), with every F_i a length-t polynomial with coefficients ±1. A vanished primitive mode forces F_i(η)=0 for every i, by the basis 1,ξ,…,ξ^(D−1). A vanished root therefore comes in a whole block of D. It is enough to rule out that **one** signed block, say F_0, vanishes at t/2 or more roots of Y^t+1.

The signed multiplication matrix of F_0 on Z[Y]/(Y^t+1) has entries ±1 and is nonsingular over Q (Y^t+1 is irreducible and deg F_0<t). Subtract the first row from each later row and divide those rows by 2; call the resulting integer matrix B. This preserves rank in odd characteristic and gives
```
0 < |det B| ≤ t^(t/2)/2^(t−1).
```
If t/2 roots vanished, p^(t/2) would divide det B. But p≥t−1: if q=p, then p−1≥2^s, while if q=p², then p+1≥2^(s−1) because p≡3 mod 4. Also p is odd. For t=2,4 the determinant bounds are 1,2, respectively. For t≥8, p≥t−1 implies p^(t/2)>t^(t/2)/2^(t−1). Contradiction. Note that the bound is now on t, not the original phase width m.

By the [character sumset law](https://github.com/eliottcassidy2000/math/blob/b444f9ebabc7b8d1e661b4fd1f6646622c9ca845/research/lonely-runner-dyadic-continuation-degree-sumset-law.md), more than half of the odd frequencies generate every even frequency in two sums, and hence every odd one in three. The actual physical bank already spans in characteristic two by the [dyadic pivot theorem](https://github.com/eliottcassidy2000/math/blob/0295331a78cdacbf1481a920bbc5b74bcb9ccb39/research/lonely-runner-pivot-continuation-tensor-no-dyadic-smith-loss.md). Full rank at every prime proves the integral saturation claim.

## Fixed auxiliary primes eventually need only pairs

For the actual quarter-band, keep s as above. If h≥2s (and k≥s), then g=5^D=1+c·2^(h−s) mod N with c odd. The binomial higher terms vanish, so g^j=1+cj·2^(h−s) mod N. The zeroth block of signs runs along an additive orbit of length 2^s on which the positive sign is a consecutive half-interval, after reindexing by c. Its full Fourier coefficient at any primitive 2^s-th root η is a nonzero unit multiple of 4/(1−η^(c^(-1))); anti-periodicity says the half-block F_0(η) is half of that. Thus this block never vanishes in odd characteristic, and every odd mode survives. In particular p=17 cannot produce its 64-grid loss at any N≥256. Every fixed odd prime eventually has pair recovery, even though the integral problem can have a varying bad prime.

## Transfer ledger

The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) fixes the integral normalization across characteristics. [March tournament coset towers](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36) suggest dividing the orbit without discarding the address, [July Catalan binomial substitution](https://github.com/eliottcassidy2000/math/commit/7eaf7167be54ce10d8da04d557109ccc7bc406dc) suggests changing the polynomial coordinate before charging its size, and [September Syracuse Fourier audits](https://github.com/eliottcassidy2000/math/commit/14185dda9424c238c882207abf519ccc764c3025) distinguish primitive Fourier support from full distribution. Here the finite saturation is unconditional; it is not an all-times Lonely Runner theorem.
