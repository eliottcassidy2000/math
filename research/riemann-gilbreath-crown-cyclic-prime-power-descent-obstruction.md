# A prime-power obstruction to cyclic-only exact crowns

The [odd-product crown construction](https://github.com/eliottcassidy2000/math/blob/4b42bb205b13f000f8f55f5a1dbbe82018548423/research/shannon-gilbreath-exact-crown14-width15-odd-product-construction.md) for two copies separates two translation groups of the same order already at **nine labels**. Nine translates of one binary rectangle attain exact multiplicity two on C3 × C3. No single orbit of translations can do this on C9. The latter is an obstruction to a specified symmetry, not to arbitrary covers.

**General criterion.** Let n=p^k for an odd prime p. Let q>0 be the required off-diagonal multiplicity, and suppose a prime ell dividing q is a primitive root modulo n. Then a single orbit of binary rectangles on C_n cannot give q copies of every ordered off-diagonal cell and no diagonal cells.

To prove it, write a and b for the binary left and right indicator polynomials, and let a^- denote inversion in the cyclic group ring. The difference requirement is
```
a^- b = q(J - 1) in Z[x]/(x^n - 1),
J = 1 + x + ... + x^(n-1).
```
Reduce modulo ell. The cyclotomic polynomial Phi_(p^k) is irreducible over F_ell: the Frobenius orbit on primitive n-th roots is multiplication by ell on their exponents, and the primitive-root assumption gives a single orbit. The reduced product is zero, so Phi divides at least one factor. Each factor has degree < n. Since
```
Phi_(p^k)(x) = 1 + x^u + ... + x^((p-1)u),  u=p^(k-1),
```
the corresponding quotient has degree < u. Each factor coefficient is therefore repeated at exponents j,j+u,...,j+(p−1)u. Indicator coefficients are 0 or 1, so this periodicity modulo ell is actual periodicity over the integers. The convolution is then invariant under translation by u, whereas q(J−1) has different coefficients at 0 and u. Contradiction.

For q even, take ell=2. The elementary primitive-root checks 2^2=4 mod 9 and 2^4=16 mod 25, and the binomial lift from p^j to p^(j+1), show that this rules out C_(3^k) and C_(5^k) for every k. For every k≥2 the odd-product construction gives the same q=2 with exactly n ports on C_p × C_(p^(k−1)). So the cyclic-versus-product distinction persists through the full 3- and 5-power ladders, not just at 9.

At nine an explicit product witness has left shore {0,1}² and right shore {(2,0),(2,1),(0,2),(1,2)}. Enumerating the 16 differences in F3² gives each of the eight nonzero vectors twice. There is no contradiction with the cyclic seven-clock: 2 has order three, not six, modulo 7. Nor does the argument apply to the cyclic 15 construction, which is cyclic only because its two independent factors are coprime.

This is a structural bridge from the archive's divisor-board/Ferrers factor slots and Frobenius orbit registers to the formal crown. It does not bear on primality, prime-gap samples, or the leading Gilbreath wall.
