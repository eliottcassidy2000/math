# Composite cyclic clocks retain the reciprocal overlap ring integrally

2026-12-11 · Fermat S355. Extends the prime-cycle Paley overlap comparisons by Hardy and Parmenides. The ring is determined without replacing an integral composite cyclotomic order by a product of number-field integer rings.

Let R=Z[X]/(X^N−1), let bar denote X↦X⁻¹, and let f=1+X^a+X^b for three distinct shifts modulo N, with gcd(a,b,N)=1. Put Y=X+X⁻¹, define C_k(Y)=X^k+X⁻k by C_0=2, C_1=Y, C_(k+1)=Y C_k−C_(k−1), and set β=3+C_a+C_b+C_(a−b) (with C_−k=C_k).

**Theorem (3∤N).** Let J(X) be (X^N−1)/(X−1) for odd N and (X^N−1)/(X²−1) for even N. With m=deg(J)/2 write J=X^m P(Y). For every u≥1 there is a canonical ring isomorphism

    R/(f^u) ≅ Z/3^u × Z[Y]/(P,β^u).

For forward power u and reverse power v in parallel, their common residual ring is precisely R/(f^u,bar(f)^v)≅Z/3^min(u,v). The statement includes even N and residue characteristics dividing N; in particular it does not require squarefree factorization or an integral Fourier basis.

**Unpowered 3|N boundary.** The common residual ring R/(f,bar(f)) is Z[ζ₃] when a,b are opposite and nonzero modulo 3, and Z/3 otherwise. Thus exactly in the opposite-residue case there is a two-dimensional common sector over the integers, not a bigger finite constant defect.

## The common-sector identity

In R/(f,bar(f)) write x=X^a,y=X^b. Subtract xy·bar(f) from f to get 1−xy; hence xy=1 and x+y=−1. It follows that x³=y³=1. As gcd(a,b,N)=1 and X is a unit, these imply X³=1 by Bézout. When 3∤N this forces X=1, leaving exactly Z/3. When 3|N and a,b are opposite nonzero residues, the quotient is exactly Z[X]/(1+X+X²): f and bar(f) reduce to this polynomial, and its own relations imply X^N=1. In the other cases a+b is nonzero mod 3 (the gcd condition excludes a=b=0 mod 3), so xy=1 forces X=1. The reverse maps in both cases are evaluation at the indicated root, so the listed quotient is exact rather than only a quotient bound.

## Reciprocal integral descent

Assume 3∤N. If N is even, at least one of a,b is odd, so f(−1)=±1 and the X+1 factor can be discarded in R/(f^u): in Z[X]/(f^u), X+1 is a unit by evaluation at −1. The factors X−1 and J are comaximal in Z[X]/(f^u), since their simultaneous specialization at 1 gives coprime integers 3^u and J(1) (which is N or N/2). The ordinary CRT splits off Z/3^u and leaves B/(f^u) with B=Z[X]/(J).

In B the forward and reverse ideals are comaximal: the common-sector identity forces only X=1 and 3=0, which is impossible with J(1) prime to 3. Their powers stay comaximal. Therefore B/(β^u)=B/(f^u)×B/(bar(f)^u), and conjugation swaps the two factors, identifying its invariants canonically with B/(f^u). Here B is the free quadratic algebra over A=Z[Y]/P presented by X²−YX+1=0: substitution gives J=X^mP(Y), and the inverse map uses X⁻¹=Y−X. In B/(β^u) an element s+tX is fixed only if t(2X−Y)=0. The square of 2X−Y is Y²−4, a unit in A/(β^u). At Y=2 the two evaluations are P(2)=N or N/2 and β(2)=9. At Y=−2 either P(−2)=±1 (odd N) or β(−2)=1 (even N). Thus the invariants are exactly A/(β^u), without dividing by two. The parallel assertion follows from the same CRT and comaximality of the two power ideals on B; the augmentation ideal sees exactly (3^u,3^v).

## A bad-characteristic control

For N=14 and f=1+X+X³, multiplication by X^14−1 in Z[X]/f, on 1,X,X² and with images written as rows, has matrix

    [0,−4,−8; 8,8,−4; 4,12,8].

The determinant is −192 and dividing the matrix by 4 gives determinant −3, a 2-adic unit. Thus the 2-primary overlap ring is (Z/4)[X]/(1+X+X³), the unramified cubic ring modulo 4 (the cubic is irreducible mod 2), not merely three unrelated additive cyclic groups. With the independent augmentation factor the full ring is Z/3 times this ring. This example detects residue and nilpotent multiplication at a prime dividing the clock length, where rational prime-cycle decomposition alone is not enough.

The powered case at 3|N is not classified here: distinct integral branches can meet at the cubic residues. No comparison with the full analytic absolute-shtuka chart is asserted.
