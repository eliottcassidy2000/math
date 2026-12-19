# One real unit specialization with prescribed unramified residue witnesses

**Proved for finite monic test banks.** Let L∈Z[t] be a nonconstant monic polynomial divisible by each of the monic tests to be made units (include t if the parameter itself is to be a unit). For finitely many rational primes p choose a monic irreducible polynomial g_p∈F_p[t] relatively prime to L mod p. Given any real lower threshold T, there is a real algebraic integer θ>T such that all tests are units in Z[θ] and, for each listed p, **some** place of Q(θ) over p is unramified and the residue of θ there has minimal polynomial g_p. This is a common real field with marked local witnesses, not a claim about every place over each p and not a collection of Frobenius lifts.

This refines the [Petersen unit specialization](https://github.com/eliottcassidy2000/math/blob/07a297dc1fe5fec3de6c974773e5695183f276cf/research/petersen-one-algebraic-integer-all-bond-sums-units.md) and the [exact one-binomial residue budget](https://github.com/eliottcassidy2000/math/blob/e63b9232a1e58cf33d2aba134b5a584ac2420b4a/research/weil-frobenius-binomial-truncation-exact-residue-degree.md). The [shared-witness card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-witness-multiscale-probes) motivates keeping the local marked factors and real root on the **same irreducible polynomial**, rather than choosing a preferred factor after imposing separate constraints.

## Construction

1. Pick an auxiliary prime ℓ outside the listed primes with ℓ>deg L. Choose an integer c>T with L(c) nonzero mod ℓ; a nonzero polynomial has at most its degree many roots. In the finite ring F_ℓ[t]/(L), the class of t−c is a unit. Consequently (t−c)^N=1 in that ring for all multiples N of some positive integer. Choose such an N so large that m=N−deg L exceeds every 2 deg g_p.
2. Set F=1+LQ with Q monic of degree m. Modulo ℓ prescribe Q=((t−c)^N−1)/L, which is a monic polynomial over F_ℓ. For each listed p prescribe Q≡(g_p−1)/L (mod g_p²) over F_p; inversion is valid because L is coprime to the marked polynomial. The degree inequality means the condition can be met with Q monic of degree m. Use ordinary coefficientwise CRT for these independent requirements.
3. Adjust the constant term of Q by a multiple of ℓ times the product of listed primes. Since L(c) is nonzero mod ℓ, choose it so F(c)≡ℓ mod ℓ². Then F(t+c) is Eisenstein at ℓ and F is irreducible. Adjust again by multiples of ℓ² times the same prime product so F(c)<0, using L(c)≠0. Monicity gives a real root θ>c.

At the root L(θ)Q(θ)=−1, so each factor of L is an algebraic unit, with inverse explicitly in Z[θ]. At a listed p the congruence F≡g_p mod g_p² makes g_p a simple irreducible factor. Coprime [Hensel factorization](https://stacks.math.columbia.edu/tag/04GG) isolates a factor over Z_p of degree deg g_p with irreducible separable reduction; its local field is unramified with that residue polynomial (equivalently the corresponding Z_p algebra is finite étale). Irreducibility over Q puts this local factor and the real root in one number field.

## Two consequences

- In the binomial problem at p=2, let θ and all 1+θ^(2n) for 1≤n≤M be units. Use the cyclotomic argument's primitive residue of order 2^f−1 at the exact f=ceil(log₂(M+2)), take its minimal polynomial for g₂, and include the tested factors in L. The construction shows that requiring a chosen real embedding **does not increase the minimum residue degree at a marked 2-place**. It can increase global field degree; total reality is still impossible for these even exponents.
- In a finite monic Petersen truncation, any finite list of nonvanishing local choices can be installed simultaneously with a positive real parameter and every bond unit, by taking L to include all the specified monic bond polynomials and iterates. The infinite orbit obstruction is unchanged, and no commutative arithmetic Frobenius action is inferred.

## Explicit check for one binomial, M=1

Take L=t(1+t²), Q=t⁵+2t⁴+2t³+7t²+3t−88, and F=1+LQ. Then
```
F(t)=t^8+2t^7+3t^6+9t^5+5t^4−81t^3+3t^2−88t+1.
F(t+1)=t^8+10t^7+45t^6+125t^5+235t^4+215t^3−5t^2−220t−145.
```
The shift is Eisenstein at 5; F(1)=−145 and F(2)=261. Modulo 2 and (t²+t+1)², the remainder is t²+t+1, giving a marked degree-two unramified 2-place. Thus the real root in (1,2) makes θ and 1+θ² units and attains the sharp marked residue degree. The example's global degree eight is an upper witness, not claimed optimal.
