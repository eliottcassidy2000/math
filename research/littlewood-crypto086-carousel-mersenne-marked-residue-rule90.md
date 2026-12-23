# Marked residue polynomials break the full Mersenne Newton braid

Ordered session 127/223, manifest 000086-impagliazzo-rudich-one-quantum-party at pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9. Manifest only; independent algebra of local polynomial compositions, following 085.

For Q=2^k-1 prime, k>=2, compare A=[2 repeated k,Q²] and B=[Q,2^k Q], where F_m(X)=X^m(1+X). The generic near-diagonal Newton valuation functions coincide at all primes (085). At their shared corner the actual residue polynomial sees what the lower envelope forgets.

Let X have leading monomial t^s with coefficient 1. Take h with relative excess b and normalized leading coefficient z; choose s to clear denominators at the tie. A stage with p^v_p(m)=q has critical b=1/(q-1), where the two terms have same order and the new leading coefficient is
z+u^q z^q, u=m/q, reduced mod p.
For a noncritical coprime stage the coefficient is multiplied by m; every base X-stage still has leading coefficient 1. Pure p-stages m=p fix the critical relative excess, so their coefficient maps compose.

## Characteristic 2: Pascal / Rule90 exactly
At b=1 the two scaled marked maps are
A: (I+Fr_2)^k(z)=sum_{j=0}^k binom(k,j) z^(2^j) mod2,
B: (I+Fr_2^k)(z)=z+z^(2^k).
The final Q² in A and initial Q in B have odd multiplier1. By Lucas (or repeated binary squaring of 1+x), these coefficient polynomials agree iff k is a power of two. A Mersenne prime with k>=2 forces k prime (otherwise 2^k-1 factors), so the binary marked polynomial distinguishes every Mersenne braid except k=2. The number of extra named monomials in A is 2^popcount(k)-2: exactly the Pascal/Sierpinski count.

## Characteristic Q: every braid distinguished
At b=1/(Q-1), the two scaled maps are
A: z+z^(Q²),
B: (I+Fr_Q)^2(z)=z+2z^Q+z^(Q²).
Indeed the initial 2^k in A and the coprime portion 2^k of the second stage in B reduce to 1 mod Q. Since Q odd, the middle monomial never vanishes. Thus even the first degree36 braid is distinguished by a single characteristic-Q marked residue polynomial.

This difference persists in actual finite-field root counts. In F_{Q^j}, the kernel of I+Fr_Q² has size Q² if 4|j and size 1 otherwise. The kernel of (I+Fr_Q)² has size Q² if 2Q|j, Q if j even but Q∤j, and 1 if j odd. Proof: the linearized-polynomial Euclidean algorithm identifies common roots of P(Fr) and Fr^j-I with the kernel of gcd(P(T),T^j-1); a monic gcd of degree d with nonzero constant produces a separable additive polynomial of degree Q^d, hence Q^d roots. For A use T²+1, for B (T+1)²; the repeated root -1 enters T^j-1 twice exactly when Q|j and j even. In particular already over F_{Q²}, A has one root while B has Q. At Q=3 this is a 1-versus-3 seam over the same nine-point field, despite every Newton valuation agreeing.

Three historical roots: Rule90 overlapping Sierpinski triangles, 27/127 gate-chain marked interaction registers, and the distinction between named local Frobenius versus unmarked slopes in the absolute-shtuka comparison. This recovers a precise lost coordinate, not a global proof of any conjecture.
