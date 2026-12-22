# Density-one coefficient exclusion for every dyadic skew scale: elliptic collision count and primitive prime bank

22 December 2026. Extends the [340-coefficient collaboration](https://github.com/eliottcassidy2000/math/blob/89b2be1925f37d29b71492b3c65cbfdf3eafc023/research/gauss-fermat-skew-quartic-complete-catalogue-1024.md) and [Parmenides's two-parameter skew scale Mersenne unit theorem](https://github.com/eliottcassidy2000/math/blob/8680388006c4a8d02a322e180a24f2a93146994e/research/fermat-two-parameter-odd-ideal-power-mersenne-unit.md).

**Theorem.** Let E(X) count positive integers b<=X for which
```
2^u s³ + 2^v s² + b s − 1 = 2^k
```
has an integer solution s>=1 and u,v,k>=0. Even allowing independent signs on the cubic and quadratic coefficients, E(X)=o(X), unconditionally, and in every fixed arithmetic progression of b the relative exceptional density is zero. More quantitatively, for absolute positive c,c' and all sufficiently large X,
```
E(X) <= X exp(−c exp(c' sqrt(log log X))).
```
In particular almost every coefficient b≡1 mod3 excludes the positive Vieta basin simultaneously for ALL skew dyadic scales 2^r (where u=v=2r). This is not density-one exclusion of negative Vieta basins or of actual higher Fermat prime factors.

## 1. Uniform elliptic collision estimate

Fix an odd prime p>100 and a nonzero residue a. For any A,C in F_p^*, the possible b in A s³+C s²+b s=a with s≠0 are exactly the image of
```
B(s)=a/s−A s²−C s, s∈F_p^*.
```
For s≠t, B(s)=B(t) if and only if st(s+t+C/A)=−a/A. Scale both variables by C/A; the equation becomes
```
xy(x+y+1)=c,  c≠0.
```
The projective cubic XY(X+Y+Z)=cZ³ has exactly three points at infinity, all smooth. In the affine chart nonzero c forces both coordinates nonzero, and both partial derivatives vanish only at x=y=−1/3, hence only for c=1/27. In the nonsingular case it is a genus-one curve with rational point at infinity. Hasse's bound [original paper](https://doi.org/10.1515/CRLL.1936.175.193) gives at least p+1−2 sqrt(p) projective points. Removing the three infinity points and at most three diagonal points leaves at least p−5−2 sqrt(p) ordered distinct collisions.

The exceptional singular value is equally harmless. Shift x=X−1/3, y=Y−1/3. Its equation is 3XY(X+Y)=X²+XY+Y². On the line Y=lX the nonzero solution is X=(1+l+l²)/(3l(1+l)). Excluding l=0,−1,1 and the at most two roots of 1+l+l² gives at least p−5 distinct ordered collisions. No x=0 or y=0 can occur. Thus the same bound is uniform over c.

Let N_i count image fibers of size i. The cubic implies i<=3, with N_1+2N_2+3N_3=p−1 and number of ordered distinct collisions K=2N_2+6N_3. Therefore
```
|im B|=p−1−K/3−N_2/3
       <= (2p+2sqrt(p)+2)/3 < 3p/4  (p>100).
```
One can also obtain |im B|=2p/3+O(sqrt p) uniformly: in the nonsingular case Hasse supplies the upper collision estimate and N_2<=3, because a cubic with exactly two distinct roots over F_p has a repeated root, and its discriminant is a nonzero cubic polynomial in b. In the singular case the slope parametrization bounds the count above by p+O(1). Consequently the coefficient-image deficit is a literal elliptic trace statistic, not a random-map heuristic.

The replay checked every nonzero a for p=5,7,11,13,17,31,53,101,103,127,257 with A=C=64 (714 cases, including all 11 singular parameters). All agree with the collision bound.

## 2. Grow the primitive prime bank faster than the exponent phase budget

Take M the product of the first r odd primes. For EACH divisor d|M with d>100, Bang–Zsigmondy's theorem ([original 1892 article](https://zenodo.org/records/2131326)) supplies a distinct prime p_d with ord_(p_d)(2)=d; the sole 2^n−1 exceptional exponent6 is irrelevant. Each such prime p_d>d>100. Let N be the number of such divisors and Q their product. Then
```
N >= 2^r−100,    Q | (2^M−1).
```
The order of2 is odd at every chosen prime, so 2^k+1 never vanishes there. In particular s=0 is not allowed, and a=2^k+1 meets the uniform image lemma. For each fixed triple (u,v,k) mod M and signs on the power coefficients, the set of possible b modulo Q has relative size at most (3/4)^N by CRT. There are at most 4M³ such phase triples. Consequently all dyadic solutions lie in a periodic superset of density
```
delta_r <= 4 M³ (3/4)^N.
```
For fixed scale and positive signs one needs only M rather than M³. For one variable common scale, only M². These are genuine common exponent phases; no entropy is charged twice for a single power. By Bertrand's postulate the ith odd prime is <=2^(i+1), hence log M=O(r²). Thus the exponential in 2^r overwhelms any fixed power of M. The exceptional upper density is at most delta_r for every r, proving zero density.

For any fixed progression of b, discard the finitely many selected primes dividing its modulus. CRT then gives the same relative-density estimate up to a fixed factor. Thus even in an individual fixed progression, almost every coefficient simultaneously avoids this whole dyadic scale family.

To bind an interval rather than only limiting density choose r=floor(sqrt(log_2 log_2 X)) for X sufficiently large. The elementary prime bound above ensures M<= (log_2 X)/2 (since log_2 M<=r(r+3)/2). Therefore Q<=2^M<=sqrt(X). A periodic set of density delta_r contains at most (X+Q)delta_r integers in [1,X]. Using N>=2^r−100 gives the claimed stretched double-log bound. No factorization algorithm is presumed effective at huge M; existence and size of its primitive prime bank suffice. This also explains why the finite scalar wheel with small smooth M saturates: one should grow the divisor count of M faster than the common exponent register.

Concrete fixed-M illustration using primes 3,5,7,11,13,17,19,23: M=111546435, 233 of its 256 divisors exceed100. Density upper bounds are 8.645e−22 for a fixed positive scale, 9.643e−14 for one common varying positive scale, 1.076e−5 for two independent positive scales (four times this for signs). These bounds concern a periodic superset whose period may be enormous, not the finite empirical 340-coefficient census.

## 3. Three historical bridges, read at source

- [September Zsigmondy triad, Bang's 63 and 3-cycle parabola](https://github.com/eliottcassidy2000/math/commit/7e80c1b44dffe7e0264071739f5af6985a52e1ae) explicitly isolates primitive order6's missing prime. Our odd-order divisor bank deliberately avoids that exception and ensures 2^k+1 cannot vanish, combining order incidence with a cubic rather than scanning primes independently.
- [August sharp five-by-five elliptic attachment nontorsion](https://github.com/eliottcassidy2000/math/commit/879b02ae66dab100a302873e4bdb92847bff2fbc) gives actual good-reduction elliptic point marks. Here the marked off-diagonal collisions form the genus-one curve; Hasse rather than an independent random model gives the needed uniform bound, with singular fibers repaired explicitly.
- [July THM-2074 density-one relation hyperplane sieve](https://github.com/eliottcassidy2000/math/commit/13d070a88d6921f45e3d7786fd7426c31f2d1e43) proves almost-everywhere LRC by exact finite union. Here the union over shared phases grows with M, but the primitive-divisor product kills it; the arithmetic result is every fixed progression and every dyadic scale simultaneously.

Next target: negative Vieta basins and the actual Fermat-prime mark. This theorem is deliberately not extended to those basins: their terminal set can contain positive-density progressions (e.g. x=y=1 gives b=65I−256 for admissible I). One must retain the recurrence index and the ordered neighbor to exclude an actual prime. The result above moves the positive-basin mechanism from 340 individually certified coefficients to asymptotically almost every coefficient, without claiming an unrestricted Fermat proof.
