# Project 03: the canonical stride for integral Hasse sampling

**Source edge.** The [pinned Skolem positivity reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md#group-equal-lth-powers) leads to the original archive, [M35734 at 97456339, lines 90–143](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M35734.lean#L90-L143). In that source, `G` sums the transformed coefficients for each equal powered root; `w220495` splits the progression substitution; `w423081` turns the common powered root into a factor; `w795580` gives the degree-plus-one bound by a sum. The integral question here is separate: what is the exact size and precision of the sampling problem before the resulting coefficient polynomial is known? This extends the [same-residue repeated-root result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4e8f33b2f4660f2eb5a82fe24f5302e9d8410d9d/sources/heraclitus-project03-powered-confluent-jets-logarithmic-smith-slopes.md).

## Exact canonicalization

Let O be a mixed-characteristic discrete valuation ring with residue field of order Q and characteristic p. Let alpha_i be distinct units, with positive multiplicities m_i and total S. For a nonnegative offset a and positive stride d, use S consecutive sample indices a+dt and the original columns [U^j](alpha_i+U)^(a+dt), 0<=j<m_i. Write d=p^e b, p∤b. The entire Smith profile, including zero invariant factors, is unchanged if a is removed and d is replaced by
```
D = p^e gcd(b,Q−1).
```

To compute it, group by the distinct powered values alpha_i^D. Within each powered-value group retain just one original root of maximal multiplicity M and discard its redundant columns. The exact finite-rank count is the sum of these maxima, not the sum over all original roots. After this removal, partition the retained roots again by the **residue** of their powered values. The global profile is the multiset union of the local Smith profiles, one per residue block, and S minus the finite-rank count zero invariant factors. Each block of size R is computed with just t=0,...,R−1 and all retained original Hasse columns of that block. The theorem is about known unit roots in the stated O and the stated original coefficient lattice. It does not transfer to arbitrary sample sets or recover the global absolute-shtuka definition.

## Proof

Removing the offset is an invertible column operation: on each jet space multiplication by (alpha_i+U)^a is triangular with unit diagonal alpha_i^a. Write d=Dc with p∤c. The order in the residue group of any ratio alpha_i^D/alpha_j^D is coprime to c. Indeed the common part of the prime-to-p exponent b and Q−1 was absorbed in D, leaving no prime shared by c and (Q−1)/gcd(b,Q−1). Thus raising powered values to c preserves both the partition into residue classes and the partition into exact values. For the latter, equality after powering first forces the residues to agree, then the difference quotient of X^c is a unit on that residue (it reduces to cX^(c−1)). If beta=alpha_i^D=alpha_h^D, the offset-zero order-j column equals (alpha_i/alpha_h)^(−j) times that of h, a unit. This gives the zero columns integrally, and simultaneously for d and D. The confluent Vandermonde determinant and nonzero derivative of X^D over the fraction field give the exact remaining rank.

For each retained beta=alpha_i^D put M_beta=m_i and form
`A=O[Y]/prod_beta (Y−beta)^M_beta`.
The rows for stride D are the images of 1,Y,... in A, read via the substitution Y=(alpha_i+U)^D into the original jet spaces. Taking just the first rank-many powers spans A over O by monic division. For stride d use 1,Y^c,Y^(2c),... instead. Their change of basis determinant is the ratio of confluent evaluation determinants over the fraction field. Its factors are (c beta^(c−1))^binom(M_beta,2) and ((gamma^c−beta^c)/(gamma−beta))^(M_gamma M_beta) for distinct beta,gamma. Each is a unit: on equal residues use the derivative; on distinct residues both differences are units. The change of basis is integral since reduction is by a monic polynomial, and its determinant is a unit. Finally the products of the (Y−beta)^M_beta over separate residue classes are comaximal by their unit resultants. Integral polynomial CRT changes the monomial row basis into a direct sum of block bases, giving the claimed full Smith union, independently of any individual coordinate of a jet.

## Worked check and replay

Over Z_5 use roots (1,−1,6,−6,2,7) with multiplicities (3,1,2,2,1,1). At d=5 or 15 the entire depth profile is (0,0,0,1,1,2,2,4,5,8). At d=10 or 30 it is (0,0,1,2,2,5,8,∞,∞,∞). At d=20 or 40 it is (0,1,2,5,8,10,15,∞,∞,∞). Here ∞ denotes a zero invariant factor, so no increase in precision can recover the three lost coordinates. Strides 10 and 20 have the same exact collisions and rank but different residue blocks. This is why the rank, or even the exact collision partition, is not by itself a precision certificate.

```python
from math import comb
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
xs=[(1,3),(-1,1),(6,2),(-6,2),(2,1),(7,1)]
def depths(a,d):
    A=Matrix([[comb(n,j)*x**(n-j) if n>=j else 0
               for x,m in xs for j in range(m)]
              for n in (a+d*t for t in range(10))])
    S=smith_normal_form(A,domain=ZZ)
    def vd(y):
        if not y:return None
        k=0
        while y%5==0:k+=1;y//=5
        return k
    return tuple(vd(S[i,i]) for i in range(10))
for d,e,u in [(5,15,(0,0,0,1,1,2,2,4,5,8)),
              (10,30,(0,0,1,2,2,5,8,None,None,None)),
              (20,40,(0,1,2,5,8,10,15,None,None,None))]:
    assert depths(0,d)==depths(0,e)==depths(1,d)==u
```
