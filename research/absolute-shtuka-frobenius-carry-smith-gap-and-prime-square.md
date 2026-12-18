# Frobenius carry Smith spectrum: a gap through length p+1

Continue the [mixed-characteristic radix and first carry](https://github.com/eliottcassidy2000/math/blob/0ac84838af21b5d3c64c1652e562bc3b62e6840e/research/absolute-shtuka-mixed-characteristic-frobenius-sharp-multidigit-radix.md). The first lost digit does not simply recur at the next precision. For q=p^a over R=Z_p, consider the exact overlap

    R[X] / (X^q, (1+X)^q−1).

For a>=2 put u=q/p and d=q/p². There are exactly q−u Smith exponents equal to 1, exactly u−d equal to p+2, and the other d directions have exponent >p+2, counting infinite exponent as a free direction. In particular at q=p² this specifies the entire module:

    R ⊕ (R/p)^(p²−p) ⊕ (R/p^(p+2))^(p−1).

At q=p the list is one free direction and p−1 exponents equal to 1. These are local integral overlap types, not a global descent or zero estimate.

## Proof

In R[X]/X^q put G=((1+X)^q−1−X^q)/p, an integral polynomial of degree <q. Its first unit coefficient is at u, and its first coefficient not in p²R is at d when a>=2, by v_p(binomial(q,j))=a−v_p(j). In R[[X]] prepare G as a unit times W=X^u+pH, H of degree <u. For completeness the preparation is obtained one p-digit at a time: after the initial unit term of G/X^u mod p is chosen, multiply the error by its inverse modulo p and divide by X^u. Its remainder corrects W, and the quotient corrects the unit; these corrections lift the identity to the next precision. Their limits exist in the p-adically complete power series ring. At precision p² the unit inverse cannot change the first nonzero coefficient position of G, so H mod p begins at degree d with a unit coefficient.

Multiplication by G on the old rank-q module presents the quotient R[[X]]/(X^q,W). View this instead in the rank-u free module S=R[X]/W as multiplication by X^q. Thus its Smith list is the rank-u list plus q−u unit slots. In S use X^u=−pH, so X^q=(−p)^p H^p.

Write H=H_0+pH_1 with H_0 having no terms below d. Modulo p², H^p=H_0^p. The difference between H_0^p and the sum of the individual monomial p-th powers has all coefficients divisible by p and all degrees at least pd=u. It vanishes modulo p² in S, because X^u belongs to pS. If h_j are the coefficients of H_0, then

    H^p/p ≡ − H · sum_(j>=d) h_j^p X^(pj−u) mod pS.

The right side starts at degree d with unit coefficient. In S/pS=F_p[X]/X^u its multiplication rank is therefore u−d. Consequently multiplication by X^q has first nonzero Smith exponent p+1 in u−d positions, with the last d deeper. Multiplying the original G map by p shifts every finite exponent up by one, yielding the claimed gap and multiplicities. At a=1, u=1 and W=X (G has no constant and its linear coefficient is a unit), so the complementary direction is free.

There is exactly one free direction in the original overlap: the constant is free, and the restriction after factoring X is triangular with nonzero diagonal q. Thus for a=2, where d=1, no unexplained finite entries remain. Its finite length is 2(p²−1), also obtained from that triangular determinant. For p=2 and q=4 the list is (1,1,4,∞); for p=3 and q=9 it is six 1s, two 5s, and one free direction. In particular the first omitted layer after length one is not repaired by reading just a second or third ordinary p-adic digit.
