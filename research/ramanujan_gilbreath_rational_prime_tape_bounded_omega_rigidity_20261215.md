# Rational functions on the prime tape: bounded prime-divisor rigidity

This extends the [affine wheel and polynomial-primality theorem](https://github.com/eliottcassidy2000/math/blob/d9c6bbf01e1dcd6efc2675813a176e576eb6ef7a/research/gilbreath_affine_fiber_prime_wheel_blocking_number.md). Rational denominators do not give an escape, and prime values can be relaxed to any fixed bound on the number of distinct prime divisors. The proof is not a classification of the actual Gilbreath sign fiber.

## The theorem

Write p_n for the n-th prime (either fixed indexing convention). Fix positive L,B, an index residue a mod L, and a reduced prime residue b mod B. A nonzero F in Q(X,Y) is assumed defined and a positive integer at all sufficiently late (n,p_n) satisfying
```
n ≡ a mod L,         p_n ≡ b mod B.
```
If the number of distinct prime factors of its values on that set is bounded, then
```
F(X,Y)=c Y^m,        c a positive integer, m≥0.
```
Conversely every such form has bounded factor count. For eventual prime values the only possibilities are F=Y and a constant prime, without a separate growth assumption. For eventual prime-power values the only possibilities are a constant prime power and Y^m for m≥1.

More precisely, unless F has this monomial form, eventual integrality alone forces the numerator to have an irreducible factor other than Y, and then for arbitrarily long lists of distinct large primes there are infinitely many selected indices at which *all* the listed primes divide the value. The lists are constructed, not arbitrary prescribed primes. The argument also works for positive S-integers and bounded distinct prime divisors outside a fixed finite prime set S, with c allowed to have its denominator supported on S.

## Two separate mechanisms

1. **A hole in the unit grid.** Let G in Z[X,Y] be irreducible over Q, not associated to Y, and H coprime to G over Q[X,Y]. There are arbitrarily large primes q with an address (u,v) mod q such that G(u,v)=0 and v H(u,v)≠0. Pick a variable in which G has positive degree and take the resultant of G with YH in that variable. It is a nonzero polynomial in the other variable: G is primitive in the varying variable and does not divide YH. Specialize the other variable to an integer avoiding both leading coefficient and resultant zeros. This gives a nonconstant integer polynomial f and a specialized guard with no common root over Q. Schur's prime-divisor argument gives infinitely many q at which f has a root. For completeness translate f so that c=f(0)≠0. For any finite set of primes with product M, f(c M t)/c is an integer congruent to 1 mod M, and has absolute value greater than one for all sufficiently large t. Excluding prime divisors of the specialized resultant keeps the guard nonzero. This argument also covers G depending only on X, with the fixed Y chosen nonzero.

2. **Several holes can be visited at the same index.** Choose distinct q_i not dividing LB, each with addresses (u_i,v_i) where v_i is a unit. Prescribe p_n≡b mod B and p_n≡v_i mod q_i by CRT, a reduced residue class. In a sufficiently long run of consecutive primes in that class, the indices include one realizing n≡a mod L and n≡u_i mod q_i. Such runs occur arbitrarily late by [Shiu's theorem on strings of congruent consecutive primes](https://doi.org/10.1112/S0024610799007863): take any run length at least L times the product of the q_i, and use unbounded lengths for arbitrary lateness. This is the feature that arbitrary independent prime pairs or sparse subsequences would not supply.

## Putting them together

Write F=N/D with coprime polynomials over Q and clear rational coefficients once. If an irreducible G other than Y divides D, use the hole lemma with H=N and choose q outside all fixed bad primes and outside S if appropriate. Shiu then supplies arbitrarily late n with q|D(n,p_n) but q∤N(n,p_n), violating the claimed integer membership. Thus D is a constant times a power of Y.

If an irreducible G other than Y divides N, use the hole lemma with H=D to find any chosen number of distinct good q_i and visit their addresses simultaneously. At those n all q_i divide the integer value (or its numerator outside S). The factor count is therefore unbounded. Otherwise N too is a constant times a power of Y, so F=cY^m with initially rational nonzero c and integer m. For large p_n coprime to the numerator and denominator of c and outside S, integrality forces m≥0 and a permitted denominator for c. Positivity forces c>0. Since p_n eventually avoids the prime divisors of c, the prime and prime-power classifications follow.

## Boundary and archive links

The [finite affine sign fiber](https://github.com/eliottcassidy2000/math/blob/2a7969d69b4dfe7e0ca196605ee1f1393cd1f7f2/research/heraclitus_gilbreath_actual_prime_full_sign_excess_gap_ray_20261215.md) uses two labels to parametrize tested simultaneous edits. If an infinite alternate sign-compatible prime tape were given by one rational formula in n and p_n, this theorem would eliminate it except for the genuine identity or a constant, with strict increase excluding the constant. It supplies no reason that later sign fibers have this form. The [sign-free terminal progression](https://github.com/eliottcassidy2000/math/blob/4d3395b63d70791c9ffc10fd0e2638c7bab3b788/research/ramanujan_gilbreath_signfree_terminal_single_progression_20261215.md) fixes the earlier prefix and assumes modular chart values, so it remains a distinct test. The finite arithmetic sieve for the two-mark fiber and the infinite rigidity argument do not replace each other.

An analogy to the [fixed rational Witt packet](https://github.com/eliottcassidy2000/math/blob/978024364bec051ec2313bcecb223378650d587d/research/witt-short-teichmueller-translation-stable-logarithmic-jet.md): a coordinate can have a common formula or can be chosen separately at every prime. Here *assuming* a fixed rational formula is exactly what lets the Schur/CRT argument couple the choices. This says nothing about construction of a common Project 11 pivot or about a geometric absolute shtuka.
