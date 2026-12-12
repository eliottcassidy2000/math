# Low-character degree gives an extra integral carry for hidden products

2026-12-12. This generalizes [Euler's seven-axis, precision-five obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797056420894479) and resolves the [Hadamard depth-two odd-precision stress test](https://github.com/eliottcassidy2000/math/commit/ab01f52eb06c6d826f149823ec4dc4424d5bad0e). Let G=(C_(p^a))^d, with a≥2, A=Z_p[G], B the normalization, I_h=A∩p^hB. Write q=floor(h/a). The general extra-carry rule is

    if jq<d, then I_h^j ⊂ p^max(0,jh−ad+1) A.

This supplements, rather than replaces, the conductor bound p^max(0,jh−ad) for arbitrary j.

## Low-character degree for every precision

For f∈I_h and a character χ of order dividing p, define v_f(χ) as the residue in F_p of f(χ)/p^h, including the trivial character. Think of v_f as a scalar-invariant function on F_p^d: conjugate characters have the same residue. If q<d then its reduced polynomial has total degree at most q(p−1).

Indeed any linear subspace L of dimension q+1 in the low character space lifts to an order-p^a character subspace of a quotient chart (C_(p^a))^(q+1): choose sparse lifts of a basis, or extend a mod-p basis to an invertible matrix over Z/p^a. On that quotient, integral Fourier inversion says the full Galois trace of the projected f is divisible by p^(a(q+1)), hence by p^(h+1). Each nontrivial branch of conductor p^i, i≥2, likewise has trace divisible by p^(h+1): the field trace of its ring of integers is p^(i−1)Z_p, seen on the cyclotomic power basis. In the order-p branches the field trace modulo p is (p−1) times the common residue of the conjugates, and the trivial branch contributes its one residue. Thus Σ_(χ∈L) v_f(χ)=0. The same statement holds at p=2, when a nontrivial order-two character is rational.

For a q-dimensional linear U and y outside it, partition the span of U and y into U and the p−1 nonzero scalar translates of y+U. Scalar invariance gives Σ_(u∈U) v_f(y+u)=Σ_(u∈U) v_f(u). The same identity is immediate when y∈U. For possibly dependent directions x_1,…,x_q, the sum over coefficients t∈F_p^q in v_f(y+Σt_i x_i) is also independent of y: if dependent, every point is counted a multiple of p. At q=0 this just says v_f is constant, as also follows from the line constraints.

To prove the degree claim, use the unique reduced polynomial (individual degrees <p). If a leading monomial has total degree D>q(p−1), distribute q disjoint batches of p−1 exponents from it to the q direction variables, leaving a nonempty basepoint monomial. The corresponding multinomial coefficients are nonzero, since each original coordinate exponent is <p. Summing over t preserves this coefficient: each t direction has degree exactly p−1, whose power sum is −1. No other original monomial can produce the same basepoint and direction exponents. These exponents are individually <p in every variable, so reduction as a function cannot kill the term. This contradicts basepoint independence. The bound follows.

## Carry in a product

For a product of j hidden factors, normalized low-character values are the product of the v_f, of total degree at most jq(p−1). If jq<d their sum on F_p^d is zero: a reduced monomial can have nonzero sum only if every variable has exponent p−1, and reduction does not raise total degree. Higher-order branch traces vanish mod p after scaling by p^(jh). The complete trace is therefore divisible by p^(jh+1). The same argument applies when testing the coefficient of any group element: insert its inverse into the trace, which has residue 1 in every branch. Divide by p^(ad) to obtain the claimed bound.

**Two examples.** On seven depth-three axes at h=5, take j=5: q=1, and 25−21+1=5, so five factors vanish, while four norms survive. On **five depth-two axes at h=3**, take j=4: q=1, and 12−10+1=3, so four factors vanish, while three norms survive. The second full ideal therefore has exact nilpotence index **four at every prime**, resolving the gap between the norm and conductor bounds there. More generally if ad≡1 mod h and ceil(ad/h) floor(h/a)<d, the last candidate from the conductor bound is eliminated by one trace digit.
