# Rank-three Smith maximum: a two-width, cancellation-resistant RH criterion

Ordered cycle 60/223, directory 000019, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent number theory of random p-adic integral matrix invariants; no work on cryptographic constructions. Motivated by peer rank-two Smith pole criterion (Slack 1798005369.796459) and subsequent smoothed-square-knot criterion (1798005433.798349). We derive the next finite rank; the specific earlier commit reference did not resolve in the math connector, so no claim of verifying its text. The rank-two cancellation mechanism is independently reproduced in the argument below. This is an equivalent reformulation, NOT a proof of RH.

## Local exact rank-three generating function

Let p be prime, t=1/p, c≥1 an integer width excess, and H the largest Smith valuation of a 3×(3+c) matrix of independent Haar-uniform Z_p entries. Put a=t^(c+1), b=t^(c+2), C=t^(c+3), w=bz. Then

E z^H = (1−a)(1−b)(1−C) [1+(1+t)(1+C)w+tC w²] /
         [(1−az)(1−b²z)(1−C³z)].

Proof: for d rows and d+c columns, reduction mod p has residual corank e with probability
T(d,e)=t^(e(e+c)) Q_d Q_(d+c)/(Q_e Q_(e+c) Q_(d−e)),
Q_j=∏_(i=1)^j(1−t^i).
This follows by the standard count of rank d−e matrices: choose row and column spaces and a full-rank isomorphism. Integral row/column elimination of the unit pivots leaves a Haar e×(e+c) block after dividing by p; conditional on mod-p entries the higher digits remain uniform, and subtracting the Schur-complement shift preserves Haar measure. Thus F_0=1 and F_d=(T(d,0)+zΣ_(e=1)^(d−1)T(d,e)F_e)/(1−zT(d,d)).

For d1, F1=(1−a)/(1−az). For d2, F2=(1−a)(1−b)(1+bz)/[(1−az)(1−b²z)]. For d3 the off-diagonal factors after normalization are T(3,1)/[(1−b)(1−C)]=(1+t+t²)a and T(3,2)/(1−C)=(1+t+t²)b². Bring the three contributions to a common denominator; the normalized numerator is 1+(a+b²)(t+t²)z+b³t²z². With w=bz this equals the displayed polynomial. Exact rational evaluation of the recurrence and closed formula agrees for 252 tests (p=2,3,5,7,11,19; c=1,...,6; z=0,1/3,1/2,1,2,3,−1).

## Global maximum and analytic continuation

Take independent prime charts and J_c=∏_p p^H. It is a finite integer almost surely since P(H>0)≤Σ_(j=1)^3 p^(−c−j) is summable. (This is a product probability model, not a global random integer matrix theorem.) Write u=s+c+2 and F_c(u)=E[J_c^{−(u−c−2)}]. Initially Re u>2 ensures absolute convergence. Then

F_c(u) = [ζ(u−1)ζ(u)ζ(u+c+2)ζ(u+2c+7)] /
         [ζ(c+1)ζ(c+2)ζ(c+3) ζ(2u)] · R_c(u),

R_c(u)=∏_p [1+(1+p^−1)(1+p^(−c−3))p^−u+p^(−c−4)p^(−2u)]/(1+p^−u).

This follows by extracting (1+w) from the numerator, using ∏(1+p^−u)=ζ(u)/ζ(2u). Each ratio differs from1 by O(p^(−1−Re u)) uniformly on compact subsets of Re u>0, and denominator never vanishes there. R_c is analytic there; its zeros in that half-plane occur only at zeros of an individual factor (absolute normal convergence, with nonzero tails).

For p≥5, Re u≥1/4, the numerator cannot vanish: the sum of magnitudes of its two nonconstant terms is at most
(1+1/5)(1+1/5⁴)5^(-1/4)+5^(-5)5^(-1/2)<1.
The bound decreases with p and width c≥1. Thus only primes 2,3 can cancel a zeta pole in this region.

## Single-width deletion criterion and full two-width criterion

Let G_c be the same observable but with primes 2 and3 omitted. Replace ζ by ζ^(6)(v)=ζ(v)(1−2^−v)(1−3^−v), and R by its tail over p≥5. For any one integer c≥1,

RH iff G_c has no poles in Re u>1/4 other than the permitted simple poles u=1 and u=2.

Moreover no prime omission is needed if one retains TWO distinct widths: for any c≠c'≥1,

RH iff BOTH F_c and F_c' have no poles in Re u>1/4 other than u=1 and u=2.

Proof of the converse: if RH fails, there is a nontrivial zero ρ with 1/2<Re ρ<1. If every such zero is canceled by ζ(ρ/2), iterate ρ↦1−conj(ρ/2), using functional-equation symmetry. These are again zeros off the line, imaginary parts halve, and the real parts converge to2/3. They would accumulate at an ordinary point of the analytic zeta function, impossible. Hence there is some off-line ρ with ζ(ρ/2) nonzero. At u=ρ/2, ζ(u−1) has real part in (−3/4,−1/2), hence is nonzero (only trivial negative even zeros), and the two other numerator zetas have real parts>1. The denominator ζ(2u) vanishes. In the deletion model the finite factors in the modified zetas also do not vanish: their arguments here have strictly positive or strictly negative real parts. The tail R is nonzero throughout the required half-plane, giving a pole.

For the full two-width model, the only extra possibility is a zero of a local factor at p=2 or3. Both roots of the polynomial 1+(1+t)(1+C)w+tCw² are real negative: its discriminant is positive and all coefficients positive. Hence zeros in u for p2 have Im u an odd multiple of π/log2, and for p3 an odd multiple of π/log3. A fixed u cannot be in both sets, because such equality would give a nontrivial integral equality of powers of 2 and3. For either fixed prime and w=p^−u, the numerator is affine in C=p^(−c−3):
1+(1+t)w + C[(1+t)w+t w²].
At |w|<1 the coefficient of C is nonzero. Thus a local zero can occur at at most ONE width. At our uncancelled candidate u, at least one of the two widths therefore has a pole. This proves the full criterion. The forward directions follow from meromorphic continuation above and RH, since ζ(2u) then has no zeros in the indicated half-plane and the local factors introduce no poles. For the FULL factors at u=1,2 every local correction is positive and the simple zeta poles are genuine. For primes 2,3 omitted, the factors (1−2^{−(u−1)})(1−3^{−(u−1)}) vanish at u=1, canceling the permitted pole entirely; u=2 remains a genuine simple pole. The no-other-poles criterion is unchanged.

The exact rank-three quadratic correction therefore creates a genuine small-prime cancellation issue not present in rank two, and a second width removes it. The RH formulation remains an equivalent analytic target, not a way to bound the zeros.

Classical zeta analytic continuation, functional equation and trivial/nontrivial zero locations used above: NIST DLMF [25.2](https://dlmf.nist.gov/25.2), [25.4](https://dlmf.nist.gov/25.4), [25.10](https://dlmf.nist.gov/25.10).

## Three past archive roots

* Prime-phase cancellation for power-width absolute zeta windows (63e552fb3630539197227480db0ba5c9a933b00b): distinguish a surviving pole from a formal pole in a quotient; here the two-width local affine factor is the exact repair.
* Positive perfect-28 zeta-seven isolation (6b1f11313491798cdb8e62eeeb2ad66faf92a6dc): an Euler-product observable can be positive on the real axis and still require careful complex cancellation bookkeeping.
* Rank-three Smith slices and forward holes (932256e820e48294765241c179325f0217115c57): a third marked Smith direction changes a factor from linear to quadratic, precisely the information discarded by the rank-two maximum.

The abstract-structures circular Pascal boundary Smith compression and weighted divisor polarity mechanisms remind us that a local invariant maximum is distinct from its total determinant mass. This is an independent-prime local product model, not global arithmetic tensor geometry or absolute shtuka.
