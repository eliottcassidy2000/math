# A rational finite-window barrier for Fermat orientations

The [marked projective chart](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/05-knowledge/results/adaptive_moore_pollock_fermat_jacobian_certificates_20261209.md)
restricts bounded-height residue formulas. The following is an integral
version: allowing a rational function of arbitrarily many *fixed*
neighboring Fermat rungs still cannot uniformly construct the second
orientation. It also gives a lower height bound for charts that adapt.

Let F_n=M²+1, M=2^(2^(n-1)). Fix a backward window r and a degree bound
D. Take Y=2^(2^(n-r-1)) so M=Y^(2^r); all later rungs in a fixed window
are powers of Y. For every sufficiently large n (depending on r,D),
suppose R,S are rational functions of Y of degree at most D, written
as quotients of coprime integer polynomials whose coefficients have
absolute value at most 2^(n+2). The functions may be chosen separately
for each n. If R(Y),S(Y) are integers and R(Y)²+S(Y)²=F_n, then that
representation is canonical up to signs and exchange.

## Denominator and identity steps

Put H=2^(n+2). If a reduced P/Q evaluates to an integer,
Q(Y) divides Res(P,Q), using the integral Bézout identity from the
Sylvester matrix. The nonzero resultant is bounded by (2D)! H^(2D)
when both degrees are positive (constant numerators give the same
type of bound directly). For a nonconstant Q and sufficiently large Y,
|Q(Y)|>=Y/2. Since Y eventually exceeds every fixed power of H,
Q must be constant. Thus write R=A/a and S=B/b with |a|,|b|<=H.
After clearing denominators the norm equation is a polynomial in Y of
bounded degree and coefficient size O_D(H^4). If it were nonzero,
the elementary polynomial root bound would preclude its vanishing at
Y. So it is a polynomial identity.

Set d=2^r and view it over Q(i). The two factors Y^d+i and Y^d-i of
Y^(2d)+1 are irreducible over Q(i): their roots are primitive 4d-th
roots of unity, whose degree over Q(i) is d. As R+iS and its conjugate
have equal degree, unique factorization of polynomials yields
R+iS=c(Y^d+i) or c(Y^d-i) with c a rational Gaussian number of norm 1.

## Why this forces an integral rotation

Write c=(u+iv)/h in lowest common denominator. From
u²+v²=h² and gcd(u,v,h)=1, each of u and v is separately coprime to h
(if h=1 the conclusion already holds). In particular the reduced
denominator of the real part of c is h; as a coefficient of R this
gives h<=H. Integrality of c(M±i) implies uM≡±v mod h, hence h divides
F_n. Every prime p dividing F_n has ord_p(2)=2^(n+1). For n>=2 this
first implies p≡1 mod 8, so 2 is a quadratic residue and the order
divides (p-1)/2. Thus p≡1 mod 2^(n+2) and p>=2^(n+2)+1>H.
Therefore h=1, and c is one of the four Gaussian units.

Any one rational formula with fixed coefficients in a finite window
specializes to bounded degree and constant height. Allowing rational
dependence on n as well grows the height at most polynomially in n,
which is also excluded. The threshold here is on *coefficient height*;
it is not a restriction on all integer points at a Fermat rung.

At F_5 the adaptive rotation really has denominator 641:
(609+200i)(65536+i)/641 = 62264+20449i.
This is the second orientation in the
[archived Gaussian example](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/sixty-modular-curvature-fermat-primitive-orientation.md).
The boundary to cross is now precise: a construction must escape a
fixed rational window/degree with subthreshold coefficient height.
The argument neither produces second orientations at unresolved
indices nor proves that only five Fermat primes exist.
