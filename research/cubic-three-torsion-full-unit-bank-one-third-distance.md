# The full unramified cube-class bank places every nonzero word near one third

The [split-only bank](./cubic-three-torsion-split-bank-hamming-law.md) intentionally used only completely split cubic algebras. Keeping the whole unramified part of the quadratic unit group triples its distance threshold. This follows from Theorem 6 and the local mass law in [Bhargava](https://hexagonmath.org/pdf/2612.03646v1). No estimates uniform in a growing modulus are assumed.

Use the same fixed-conductor family and pick finitely many auxiliary primes p_i outside 6f and all other prescribed places. One can take **either** congruence class modulo 3. Read the full norm-one unit cube class U_{p_i}; in this family it has either order one or order three. A nonzero coordinate is well defined even without a sign choice. In the generating function of nonidentity global classes, the independent Bernoulli parameters are now
```
theta_i = p_i/[3(p_i+1)] .
```
For sufficiently large auxiliary primes and fixed ε>0, outside an upper limiting fraction O(c0 exp(−c_ε K)) of fields, **every** nonidentity class has weight between (1/3−ε)K and (1/3+ε)K. Nonidentity classes of weight zero count as failures. Thus in a field with a nontrivial source group the marked register's minimum, maximum, and all distances lie in that band. The two-sided statement follows from the same first moment; it does not require a second moment.

## Which places carry a ternary coordinate?

At p not dividing 6f, the quadratic resolvent algebra is one of split, unramified quadratic, or ramified quadratic. Principal units contribute no cube quotient, so the question is the residue-field norm on cube classes.

- In the split case the unit quotient in each factor is that of F_p^×. The kernel of multiplying the two factors has order three for p≡1 mod 3 and is trivial for p≡2.
- In the unramified quadratic case the residue group is F_(p²)^×. For p≡1 mod 3 its norm on cube classes is onto and hence an isomorphism: a generator maps to a generator. For p≡2 the target cube quotient is trivial while the source has order three.
- In the ramified quadratic case the residue norm is the square map on F_p^×, hence injective on the cube quotient. There is no coordinate in either congruence class.

At an unramified cubic algebra the quadratic resolvent is split for the identity and 3-cycle Frobenius types (combined mass 1/6+1/3=1/2) and unramified quadratic for the transposition type (mass 1/2). The partly ramified cubic type gives the ramified quadratic algebra. The ambient mass conditioned on no total ramification is 1+1/p. Consequently either congruence choice activates the coordinate with probability p/[2(p+1)], rather than p/[6(p+1)]. A live F_3 coordinate is nonzero in a fraction 2/3 of the mean mass, giving theta_i.

## Complete weight law and error qualification

As in the split-only argument, condition on the full vector of local cubic types and use Theorem 6 once for each subset of live coordinates forced to zero, then use inclusion–exclusion. The total nonidentity mean stays c0. The fixed-place density product now gives
```
Avg_C sum_(b ≠ 1) z^w(b) = c0 product_i (1−theta_i+theta_i z).
```
For any weight set, the probability that a corresponding nonidentity word exists is at most half its expected count, since inverse classes occur in pairs. For large p_i, the Bernoulli means are within ε/2 of 1/3, so both concentration tails give the claimed bound. This also covers distances between two distinct source elements by applying the weight statement to their difference. The limit is taken in discriminant for each fixed bank before enlarging it; no asymptotic is asserted for a simultaneous choice of bank growing with the discriminant.
