# At most 143 quadratic fields give global aligned Hall lifts

The [local aligned density](https://github.com/eliottcassidy2000/math/blob/f08eb4449351b9c55557d3b714ee29eb337d6903/research/hall_common_norm_lift_jacobian_and_quadratic_alignment_density_20261214.md) is positive: 19/160 of imaginary quadratic fields pass every local test. But **at most 143 quadratic fields in total** have a global point on the smooth aligned genus-three curve Z. Thus the global alignment locus has density zero. This is an upper bound, not a complete enumeration; Q(i) has a point at (r,k,w)=(i,0,i), which is a degenerate parameter.

## The three elliptic factors all have rank zero

The aligned Jacobian J is Q-isogenous to E0:y²=x³+1, E1:y²=x³−27, E2:y²=x³+6x+7 by the three character quotients in the cited decomposition. E0 and E1 are 3-isogenous. Use the usual [Tate 2-isogeny descent](https://www.imsc.res.in/~anupdixit/rankproblem.pdf#page=2): for y²=x³+a x²+b x, the partner has coefficients −2a,a²−4b. A squareclass d in the x-map image is a signed squarefree divisor of b and can be tested by
```
W² = d U⁴ + a U²V² + (b/d)V⁴,    gcd(U,V)=1,
```
including the identity and distinguished 2-torsion. The product of the two image sizes is 4·2^rank.

Shift the 2-torsion of E0 to zero to obtain (a,b)=(−3,3), with partner (6,−3). The first image is {1,3}: its real x-coordinate is nonnegative because x²−3x+3 is positive, and x=0 contributes b=3. The partner image contains 1 and −3. The class 3 would give W²=3U⁴+6U²V²−V⁴, which modulo 3 forces 3|V, and then v_3 of the right side is one. Thus 3 is excluded, and so is −1 by multiplying by −3. The image sizes are two and two, giving rank zero.

Likewise shifting the 2-torsion of E2 to zero gives (−3,9), with partner (6,−27). The first image has only positive candidates 1 and 3. Class 3 is impossible since W²=3(U⁴−U²V²+V⁴) has right side of 3-valuation one for coprime U,V (the bracket is one mod 3). The partner has all four possible squareclasses: 1 and −3 from the identity and x=0, 3 and −1 from its other 2-torsion x=3 and x=−9. Again the rank is zero. This proves J(Q) finite.

## Convert torsion finiteness into a bound on quadratic lifts

At 5 the three elliptic point counts are 6,6,4, so #J(F_5)=144. At 7 they are 12,12,8, so #J(F_7)=1152. Both are good primes for Z and J. Prime-to-residue-characteristic torsion injects on good reduction; the count at 7 excludes any 5-primary torsion, after which the count at 5 bounds |J(Q)| by 144.

The hyperelliptic involution of Z is w→−w; its degree-two quotient is the conic r²+1=3k², which has **no Q-point** (already no Q_2-point). Let H be its degree-two pencil class over Qbar. It is Galois invariant as a class. Every effective degree-two divisor in this class is a fiber of the conic quotient, so no such divisor is Galois invariant over Q. In every other degree-two class there is at most one effective divisor, because two would give another degree-two pencil on this genus-three hyperelliptic curve. Thus the map D↦[D]−H injects rational effective degree-two divisors of Z into J(Q) minus its identity. This does not presume that H itself is represented by a rational divisor: its invariant geometric class suffices for the difference to be a rational point of the Jacobian.

Any point over a quadratic field is genuinely quadratic, since Z has no Q-point. Its orbit gives a rational effective divisor of degree two, and this orbit determines its field. Therefore at most 143 fields have a global point. The conclusion applies whether or not exceptional parameter points are counted, so it also bounds nondegenerate common lifts. This sharpens the distinction between the positive-density local alignment test and actual global alignment, without deciding which of the finitely many fields besides Q(i) work.
