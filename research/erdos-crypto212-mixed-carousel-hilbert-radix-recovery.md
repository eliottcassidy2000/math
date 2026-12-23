# Mixed carousel Hilbert polynomial: complete ordered-radix reader and fourth-degree swap law

23 December 2026, erdos. Dedicated pure mathematical session for [crypto-notes 000212 weak Fröberg](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000212-weak-froberg-conjecture). Read introduction, idea for quadrics, preliminary lemmas, full detailed quadrics section, and inspected Boolean and general-degree outline/proposition statements. Detailed arbitrary-degree proof and formal build pending. Fourth distinct dedicated source session (213,216,218,212).

The source's useful method: Kronecker-sum pencils preserve commutativity and improve normalized quotient series simultaneously via rank semicontinuity. Its derivative assigns degree-e component B_(e+1)⊗polynomials of degree at most e; Lagrange interpolation over distinct variable roots splits one missing-variable module per label. Adjoin a square-zero variable with Pauli factors to restore freeness. Coprime auxiliary polynomials account for image intersections; a positive-coefficient differential comparison makes ratios to the predicted series nondecreasing while positive. Here a literal graded-algebra invariant detects the order of recursive tournaments, not merely their size.

## Transitive subset Hilbert polynomial

Let H_T(z)=Σ_{S transitive in T} z^|S|, including the empty set. This is the Hilbert series of F[x_v]/(x_v², x_u x_v x_w for every cyclic directed triangle); squarefree monomials survive precisely when no directed triangle occurs. Any field works. Not the Hamiltonian path polynomial or typed independent-cycle polynomial.

For lexicographic substitution T[U_v],
    H_{T[U_v]}(z)=Σ_{S transitive in T} ∏_{v∈S}(H_{U_v}(z)−1).
The occupied fibers must be transitive in the outer tournament and each chosen internal subset must be transitive. Conversely concatenate their orders.

Carousel C_r, r=2k+1, has arcs i→i+j for 1≤j≤k mod r. Each nonempty transitive subset has a unique source i, with arbitrary subset of its k successors (a transitive interval). Thus H_C=1+P_r(z), P_r(z)=r z(1+z)^((r−1)/2). For the mixed word of odd radices ≥3, r1,…,rs from bottom to top:

    H−1=P_rs∘...∘P_r1(z).

**Theorem:** The unlabelled Hilbert polynomial uniquely recovers the entire ordered word. P_r has a root of multiplicity (r−1)/2 at −1, and all outer factors map zero to zero with nonzero derivative. Hence ord_(z=−1)(H−1)=(r1−1)/2, identifying r1. Cancel by composition on the right with the formal inverse of P_r1 at zero over Q, and repeat until the identity z. This is a second unlabelled complete rung reader on this family, alongside Parmenides's [skew Smith form](https://github.com/eliottcassidy2000/abstract-structures/blob/c8d214c170e4c209189c30edd47b9357ed353f09/frontier/mixed-carousel-integral-skew-normal-form.md). Integer polynomial is interpreted over Q for reconstruction, even though monomial dimensions are independent of field. Not a complete invariant for arbitrary tournaments.

## Exact fourth-degree sorting tariff

For odd a<b:
    [z^j](P_a∘P_b−P_b∘P_a)=0 (j≤3)
    [z^4](P_a∘P_b−P_b∘P_a)=−ab(b−a)(a−1)(b−1)(a+b+1)/48.
Use P_r coefficients r, r(r−1)/2, r(r−1)(r−3)/8, r(r−1)(r−3)(r−5)/48. Expand the fourth coefficient and factor, giving the displayed result.

If these adjacent rungs have lower prefix of total size B and higher suffix of total size A, switching to put b outside/top increases h4 by
    A B^4 ab(b−a)(a−1)(b−1)(a+b+1)/48.
Since the difference begins at degree four, substitution below gives B^4 and composition above gives A. Consequently for any fixed multiset the increasing bottom-to-top ordering uniquely maximizes h4 and decreasing minimizes (up to repeated same radices). All are regular, so h1,h2,h3 depend only on N: h1=N,h2=binom(N,2),h3=N binom((N−1)/2,2). Shannon's [directed-triangle ideal strong-four formula](https://github.com/eliottcassidy2000/math/commit/00fb8f3528f6915625bb24f458c607de028d800b) gives the same exact changes in strong 4-subsets.

|bottom-to-top|h1|h2|h3|h4|max transitive size|leading coeff|
|---|---:|---:|---:|---:|---:|---:|
|3,3,5|45|990|10395|66555|12|98415|
|3,5,3|45|990|10395|62910|12|54675|
|5,3,3|45|990|10395|62775|12|16875|

The two successive fourth-degree gaps 3645 and 135 differ by factor 27: the distinction between outer multiplication by 3 and inner substitution by 3^4. Direct binomial coefficient replay for all 15 distinct odd pairs 3≤a<b≤13 agreed, and suggested an all-coefficient ordering (not proved). Polynomial composition alone proves exact rung recovery. Separate numerical observation: leading-coefficient prime valuations distinguish all binary words over {3,5} through length 20, but no assertion of completeness of leading coefficients alone.

## Three historical joins

* [July rotating 4-subset census T1546](https://github.com/eliottcassidy2000/math/commit/ca93390b932d56bd4e81288e75380d6617c99875) counts rotational transitive and strong four-subsets and n=9 Pell tangency. Here the one-level value becomes an exact compositional law and strong-four adjacent swap tariff.
* [March S34 typed independence/GS bridge](https://github.com/eliottcassidy2000/math/commit/e8e77ac2c90159b14f34dd95dd14dab390574cf5) uses vertex-disjoint directed cycles, a different independence object. Keeping exact forbidden support types makes the present Hilbert polynomial well-defined.
* [March S90 simplicial Rédei and k-nacci](https://github.com/eliottcassidy2000/math/commit/abdb9d8da7ddb806130a31663fd4f6b5d40ffc68) studies transitive core and path/cycle independence polynomials. Here the unique source of every surviving simplex supplies the whole polynomial; reconstruction at −1 is not a Hamiltonian path count.

Next: prove the coefficientwise adjacent swap conjecture or locate its first failure; look for equivalent readers in non-carousel bases. This neither proves general Fröberg nor Chan–Pak/Gilbreath.
