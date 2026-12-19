# The Rule 90 retag growth spectrum below 3/2

Use the one-parity finite seed and the exact paid-retag model in [Paley's polynomial recurrence](https://github.com/eliottcassidy2000/math/blob/6335d2395aa86e6d9325804afebf62b692e5ad2d/research/rule90-parity-supported-seed-exact-retag-recurrence.md). For the nonzero binary polynomial P in the compressed coordinate write
    S_k(P)=sum_{0≤j<2^k} wt(P(z)(1+z)^j),    λ(P)=lim S_k(P)/3^k.
The complete set of values strictly below 3/2 is
    {1} ∪ {3/2 − 1/(2·3^j): j=1,2,3,…}.
Thus the universal minimum is 1, the next value is 4/3, and the first accumulation point is 3/2 (itself not attained). The precise minimum and runner-up seeds are:
* λ=1 if and only if P=z^a(1+z)^b for nonnegative integers a,b.
* λ=4/3 if and only if P=z^a(1+z)^b(1+z+z²)^(2^e) for nonnegative integers a,b,e.


[Cauchy independently proves the minimum and sharp 4/3 gap](https://github.com/eliottcassidy2000/math/blob/d338d1363a935eeb3c13020978d9964523635b18/research/cauchy-rule90-retag-minimum-and-sharp-coefficient-gap.md). [Neményi independently obtained the complete low spectrum](https://github.com/eliottcassidy2000/math/blob/9ea5be0847ebda79d119908373af3dd530e7af6c/research/nemenyi-rule90-complete-low-retag-spectrum.md), via a different explicit seed family. The distinct refinement here is the classification of all equality seeds at 4/3. [Neményi's universal prefix clock](https://github.com/eliottcassidy2000/math/blob/a7357919ff165399b8d5483d309678143ec003b1/research/nemenyi-rule90-universal-retag-clock-limit.md) instead normalizes away this seed-dependent amplitude.

## Four dyadic branches

Write P=A(z²)+zB(z²). Even times and odd times give the exact identity
    S_(k+1)(P)=S_k(A)+S_k(B)+S_k(A+zB)+S_k(A+B).
Indeed time 2j stays on each parity, while time 2j+1 combines those parity polynomials with and without the extra shift. Except for seeds of degree ≤1 these four degrees are strictly below deg P. For degree ≤1 the nonzero cases are 1,z,1+z. Translation does not change weights, and multiplication by 1+z shifts the time sum by one: the difference at the endpoints is at most 3 wt(P), since (1+z)^(2^k)=1+z^(2^k). Thus the degree-≤1 seeds all have λ=1, by the single-spike Pascal count, and induction proves the limit exists in Z[1/3]. The displayed identity holds for λ after dividing the right side by three. Substituting a polynomial in z² also leaves λ unchanged by taking B=0.

For P≠0 at least three of A,B,A+zB,A+B are nonzero. When one vanishes, the three remaining values of λ are all equal to the value of a single smaller seed, up to shift and multiplication by 1+z. For example A=B gives P=(1+z)B(z²), and A=zB gives P=z(1+z)B(z²). The other two cases are a single parity. Consequently λ≥1, and equality descends exclusively through these three-active steps to a monomial. The operations on the way back preserve the form z^a(1+z)^b, proving both directions.

When all four branches are present, λ≥4/3. For equality all four branches must be minimum seeds. Normalize P by stripping powers of z and 1+z, which does not change λ. If the resulting P has only one active parity, descent by z² reduces degree, and the stripped factors can be restored at the end. Otherwise P(1)=1 rules out A=B and A=zB; now four branches are present. Exactly one of A,B evaluates to 1 at 1, so that one is a monomial, and both A+B and A+zB are also monomials. If A=z^a, then B must consist of two adjacent monomials: A must cancel a term in both B and zB, forcing B=z^(a−1)+z^a. If B=z^b, the same two monomial requirements give A=z^b+z^(b+1). In either case P is a shift of 1+z+z². Lifting through the stripped factors and substitutions z↦z² proves the claimed runner-up classification. Conversely plugging the trinomial into the four-branch identity gives 4/3 and its listed transforms preserve λ.

## Entire small spectrum

If λ<3/2 and the four branches are nonzero, at most one branch can have λ>1: two nonminimal branches would contribute at least (2+2·4/3)/3=14/9. Thus either all four are minimal, giving 4/3, or the value is 1+λ(Q)/3 for the single nonminimal smaller branch Q. The case of three nonzero branches leaves λ unchanged. Follow smaller degrees until arriving at 4/3 (unless the original value is 1). This gives the asserted sequence with no gaps between its listed values. Every level occurs: P_j=1+z+z^(2^j+1), j≥0, begins with the runner-up and, at each j≥1, has three minimum branches and remaining branch P_(j−1). Nonattainment of 3/2 follows from the denominator restriction, and the classification proves no earlier accumulation point.

The branch recurrence and the first two equality families were checked over all 4,095 nonzero seeds fitting in 12 compressed positions. A longer 65,535-seed scan also agrees with the spectrum below 3/2. The result is about the paid marking budget in the synthetic binary model. It does not bound real prime gaps or the Gilbreath prime-2 wall.
