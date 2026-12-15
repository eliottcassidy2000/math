# A Berggren tetrahedron separates 3 from 5

The three children of the Euclid pair (m,n), m>n>0 and primitive of opposite parity, can be written (2m−n,m), (2m+n,m), and (m+2n,n). Put q(u,v)=(u²,uv,v²). The four actual points q(parent), q(child A), q(child B), q(child C) form a nondegenerate tetrahedron in real three-space. In the integral Veronese coordinates the oriented edge determinant is

    −8 m n² (m−n)² (m+n).

The physical triple coordinates (u²−v²,2uv,u²+v²) multiply it by 4, so their Euclidean volume is (16/3) m n² (m−n)² (m+n). At (2,1) this is 32; the four vertices are (3,4,5),(5,12,13),(21,20,29),(15,8,17). This is a literal tetrahedron, not a regular one or a graph identification.

## Determinant and local ranks

Subtract the first child column from the second. The three resulting edge columns are

    A=((m−n)(3m−n), 2m(m−n), m²−n²)
    E=(8mn,2mn,0)
    C=(4n(m+n),2n²,0).

Expanding along the last row proves the determinant. Write r for the valuation of the vanishing linear factor at an odd prime p. Primitivity makes the four bad projective lines disjoint, even at p=3. The local Smith exponents in Veronese coordinates are:

- (n=0) or (m-n=0) modulo p: ((0,r,r)).
- (m=0) or (m+n=0) modulo p: ((0,0,r)).
- Else: ((0,0,0)).

Indeed, if p divides n, A has unit last coordinate and both other columns are divisible by (p^r); a minor using the first coordinate of C has valuation r. If p divides m−n, subtract E from C: A and C−E are divisible by (p^r); the minor using the last coordinate of A and second of E has valuation r. If p divides m, the last coordinate of A and second of C are units. If p divides m+n, the first coordinate of E and second of C give a unit minor because the first coordinate of C vanishes mod p. In each case the determinant supplies the last exponent.

At p=2, put s=v₂(n), r=v₂(m). The Smith exponents in Veronese coordinates are ((0,1+s,2+r+s)). The last coordinate of A is odd; E and C are both divisible by (2^{1+s}), with equality in the second coordinate of E if n is even, and in the second coordinate of C if n is odd. In actual triple coordinates the transformation has index 4, so the stated 2-adic Smith exponents must not be transferred without redoing the minors.

## The exact 3→5 threshold, and what it does not identify

- A weighted sum sees 3 and 5 as the same coefficient over F₂. But the real tetrahedron has **no** nonsingular projective parameter mod 3: its four bad directions exhaust ℙ¹(F₃). Mod 5 exactly two directions survive, (m/n=pm2). They are precisely the two roots of −1, i.e. (pmid m²+n²). More generally the number of surviving directions is p−3; at every p≡1 mod 4 the two roots of −1 are among them. At the next known Fermat primes 17,257,65537, the counts are 14,254,65534, not two. Thus p=5 is uniquely the odd prime for which the good directions are exactly the hypotenuse-zero directions. This does not imply anything about how many Fermat primes exist.
- The older [flat-grid proof](https://github.com/eliottcassidy2000/math/blob/218a37a084cb33ece15c95a125ac06e18606943b/research/platonic-flat-grid-refinement-and-petersen-curvature-defects.md) supplies a *different* literal geometry: triangular tiling patches dualize to hexagonal patches with triangle, square or pentagon defects; the cube supplies square patches. At the minimal dodecahedral subdivision, the antipodal quotient is the Petersen map. The two diameter-two Moore graphs of degrees 2 and 3 are C₅ and Petersen; they do not have girths 3 and 5 respectively (both have girth 5). The nonroot Berggren tree even has undirected degree 4, one parent and three children. Consequently these are separate objects sharing a threshold analogy, not interchangeable carriers. The tetrahedral determinant identifies arithmetic flattening, not curvature.
- The dyadic distinction is also exact without denominators: in **physical** triple coordinates A−B is ((-4b,-2b,-4b)), where b=2mn. So those children agree modulo (2^{1+v₂(b)}), but not the next power. Child C is already distinguished from either one modulo 4 by the odd leg.

[Alperin on the modular Pythagorean tree](https://arxiv.org/abs/math/0010281) · [Hoffman and Singleton's diameter-two Moore analysis](https://doi.org/10.1147/RD.45.0497) · [Archived Fermat CRT sheets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-pythagorean-orientations-primitive-crt-sheets.md)

The [replay](berggren-tetrahedron-local-smith-check.js) independently computes minors on 2,040 primitive parents and checks the Smith predictions over 18,360 parent–prime pairs.
