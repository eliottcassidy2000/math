# Third-difference brackets: an exact quadratic-shore count and a Legendre elliptic seam

2026-12-22. In the [second-difference primorial bracket](https://github.com/eliottcassidy2000/math/blob/d78a73160aca385f2b666d6ff53508fcf1fad912/research/shannon-gilbreath-all-prime-residue-mask-signed-primorial-bracket.md), long zero shoulders are arithmetic progressions and force identical slope residues. A third *ordinary signed* difference has zero shoulders that are quadratic, so the correct new obstruction is not simply another primorial. It is a two-mark gluing count, controlled by a Legendre elliptic curve.

## 1. Transport from a marked ordinary third-difference cone

Write P_i for actual prime sites and delta for ordinary forward difference. Suppose delta^3 P is zero in two stretches bracketing a single nonzero impulse J, and both stretches contain at least p consecutive polynomial evaluation sites for an odd tested prime p below every site. This premise holds for an absolute-difference cone only if its marked comparison signs identify these rows with the ordinary signed difference; we do not assume that for a general Gilbreath strip.

Along each stretch the ordinary prime sequence is a quadratic polynomial in its index over F_p. The two polynomials agree at the two named common indices next to the change. Translate these to 0 and 1. If their common values are C,D in F_p^*, write

    Q_A(x)=C+(D-C)x+A x(x-1),
    Q_(A+h)(x)=Q_A(x)+h x(x-1),     h=J/2.

The two shoulders must each be rootless on F_p, since every residue index is sampled and all primes exceed p. Conversely rootless polynomials define a realization of this local residue problem (not of actual consecutive primes). For h nonzero scale all values by h^-1 to normalize h=1 if convenient.

Write chi for the quadratic character including chi(0)=0. For A!=0, Q_A rootless iff

    chi(D_A)=-1,   D_A=(A-C-D)^2-4CD.

For A=0 it is rootless iff C=D (constant nonzero). This distinguishes the degree-one primorial obstruction from the degree-two discriminant freedom.

## 2. Closed total count at every odd prime

For each fixed nonzero h, the exact number of triples (A,C,D) giving a rootless pair is

    T_p = (p-1)^3/4 + p-1.

Thus a single nonzero ordinary third-difference impulse is always wheel-feasible when its two boundary values can be varied. In contrast the preceding second-difference single impulse cannot cross long zero shoulders if h is a unit at a wheel prime.

Proof with h=1. Put B=D-C-A (coefficient of x). For A not 0,-1, the two discriminants are u=B^2-4AC and v=(B-1)^2-4(A+1)C. Given nonsquares u,v, eliminating C gives

    (B+A)^2 = A(A+1)+(A+1)u-A v.

The number of solutions B is 1+chi(RHS); C is then unique and nonzero (otherwise u square), and likewise D=Q_A(1) is nonzero. For fixed u,v the RHS as a polynomial in A is monic quadratic with discriminant (1+u-v)^2-4u!=0 since u is nonsquare. Its character sum over F_p is -1 (standard completed-square count: count pairs b^2-z^2=t nonzero by (b-z)(b+z)=t). At A=0,-1 it takes respectively u,v, both nonsquares. Therefore the sum over A!=0,-1 is +1, and there are p-1 choices in total counted with multiplicity. Since u and v each have (p-1)/2 choices this gives (p-1)^3/4. At A=0 the first polynomial is constant and the other rootless iff 1-4C is nonsquare; (p-1)/2 choices. The opposite degenerate case gives the same. Done.

Retaining A gives a finer exact answer. At h=1 and A!=0,-1,

    T_p(A)=[p^2-p+1-chi(-A)-chi(A+1)+chi(A(A+1))]/4.

To prove, parameterize u=nu x^2, v=nu y^2 with fixed nonsquare nu and x,y nonzero; each pair has four lifts. Let c=A(A+1), U=nu(A+1), V=-nu A. The full x,y character sum chi(c+Ux^2+Vy^2) is p chi(-cV/U)=p, by summing over y then counting the x for which c+Ux^2=0. Exclude the two coordinate axes, adding back their intersection, to get p+chi(U)+chi(V)+chi(c), which simplifies as claimed. In particular:
- p=1 mod4: T_p(A)=p(p-1)/4+1 exactly when both A,A+1 are nonsquares, and p(p-1)/4 otherwise.
- p=3 mod4: T_p(A)=(p(p-1)+2)/4-1 exactly when A is nonsquare and A+1 square, and the larger value otherwise.

This is a literal Paley two-arrow mark (relative to 0 and -1) at p=3 mod4. The degree-shift h generalization follows by normalizing A/h.

Direct integer enumeration at each odd prime from 3 through97 checked the total formula; finite fixed-coefficient examples agree with the character formula. The proof is all-prime.

## 3. Retain the two endpoint values: the elliptic count

Now fix C,D,h all nonzero. Put K=4CD, f(A)=(A-C-D)^2-K, and lambda=4K/h^2=16CD/h^2. Except lambda=1, f(A)f(A+h) is squarefree (four distinct roots), so the smooth projective double cover E: y^2=f(A)f(A+h) is genus one with two rational points at infinity (monic quartic). Its trace a_p satisfies

    sum_A chi(f(A)f(A+h))=-1-a_p.

This is an ordinary elliptic Frobenius trace, not a conjectural prime statistic. The genus-one identification and Hasse bound are standard; see [Kaplan's finite-field quartic double-cover discussion](https://www.math.uci.edu/~nckaplan/research_files/kaplanthesis.pdf#page=75). The exact number N(C,D,h) of rootless coefficient pairs is

    4N = p+1-a_p
         - sum_(f(A)=0) (1-chi(f(A+h)))
         - sum_(f(A+h)=0) (1-chi(f(A)))
         + 4*1[C=D]*(r_0(h)+r_0(-h)),

where r_0(A)=1[chi(f(A))=-1]. Indeed (1-chi(f))/2 overcounts each zero by 1/2; remove those root contributions, then restore the constant rootless option at A=0 or A+h=0 if C=D. The two root sets do not intersect outside lambda=1. The total correction relative to (p+1-a_p)/4 lies between -2 and +2. Consequently Hasse gives N=p/4+O(sqrt(p)); small p and given marks can still have zero options.

More strongly this family is exactly a familiar 2-isogeny. Center the coefficient coordinate via u=A-C-D+h/2; the quartic becomes

    y^2=u^4-(2K+h^2/2)u^2+(K-h^2/4)^2.

The degree-two map (X,Y)=(u^2,u y) gives the elliptic cubic

    Y^2=X(X^2-(2K+h^2/2)X+(K-h^2/4)^2).

After scaling by the square (h/2)^2 and cube (h/2)^3 it is

    E': Y^2=X(X^2-2(lambda+1)X+(lambda-1)^2).

This is the standard quotient by rational 2-torsion of the (-1)-twist of Legendre y^2=x(x-1)(x-lambda), equivalently y^2=x(x+1)(x+lambda). The nonconstant map between genus-one curves becomes an isogeny after choosing origins (the image of an infinity point is a rational point); trace invariant under isogeny. Thus

    a_p = chi(-1) a_p(Legendre(lambda)),
    j(E')=16(lambda^2+14lambda+1)^3/[lambda(lambda-1)^4].

This gives the exact local elliptic/tournament dictionary: the signed discriminant run test reads the trace of a Legendre curve with full rational two-torsion, not just a general quartic. Its affine Paley character triple can therefore recover the trace with the twist read retained. Verified 7,442 nonsingular endpoint pairs across odd primes through43 by direct point-sum comparison to Legendre, with zero disagreements. At p=19,h=1, C=1,D=7 gives a_p=4,N=3, while C=18,D=4 gives a_p=-8,N=7. At p=7,h=1, C=1,D=2 gives N=0 despite global feasibility; the seam values genuinely matter.

## 4. Multiple quadratics meeting the same two marked sites

For fixed C,D!=0, the number R of single rootless coefficients A is
    R=(p+1)/2 if chi(CD)=-1 or C=D;
    R=(p-1)/2 otherwise.
Indeed sum chi(f)=-1 and f has two zeros iff CD square; restore the one constant option for C=D. Exactly (p-1)(p+1)/2 pairs (C,D) have the larger R and (p-1)(p-3)/2 the smaller. Hence the total number of ordered r distinct rootless quadratic charts sharing two marked nonzero values is the exact falling-factorial expression

    (p-1)(p+1)/2 * ((p+1)/2)_r
    + (p-1)(p-3)/2 * ((p-1)/2)_r.

This is a sharp rank/coverage analogue for the two-shore geometry. These charts share the same two marks; a longer actual pulse train generally changes the marks between impulses, so it needs the corresponding transfer rather than this product alone.

For multiple test primes, local rootless pairs with the same prescribed h may be glued by CRT to integer polynomial coefficients when marks are free. With fixed marks one must check the individual N(C,D,h) (including singular lambda=1 separately). This is still only residue admissibility. The actual prime magnitude/adjacency requirement is independent.

Three newly recovered archival bridges:
- [Projective K4 Paley cuts read elliptic twist traces](https://github.com/eliottcassidy2000/math/commit/fbca6d9a87d93baca21c28052d5051a66667a195): here the relevant curve is explicitly Legendre rather than an arbitrary branch divisor; the minus twist is retained by the signed seam.
- [A4 cross-ratio discriminant chart](https://github.com/eliottcassidy2000/math/commit/ee69bdefcc7d987e41bf1bd36c14f71a9850d510): the single cross-ratio-like lambda and its exceptional degeneration mark identify a concrete local curve rather than lose its branch geometry.
- [Skolem rank-one torus discriminant replacement](https://github.com/eliottcassidy2000/math/commit/21803ddde5c2c62b46670ecb65c7455308fc39dc): use an exact one-variable discriminant rather than an enormous generic inequality. Here the finite-field rootlessness discriminant turns the primitive bracket into a trace count.

No claim of Gilbreath, BSD or absolute-shtuka proof; the result is an exact marked arithmetic residue bridge at the next ordinary-difference depth.
