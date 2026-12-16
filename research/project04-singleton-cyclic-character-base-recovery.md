# Project 04: singleton character lanes can recover the base, or lose it

This fills the all-singleton case left open by the [marked cyclic cover](https://github.com/eliottcassidy2000/absolute-shtuka/blob/612409d8ad998c816536db562619a95ed3e2eca3/sources/project04-marked-cyclic-covers-any-character-mask-one-step-lag.md). Use its totally ramified cover (Y: y^d=f(x)), with algebraically closed characteristic-zero constants, d≥3, f squarefree monic of degree dt, and the same branch-invariant pole mark. At a chosen degree let A_0=0, each active lane have A_j=0, and each inactive lane have A_j<0. In particular every active lane has dimension exactly one. Put S={j≠0: A_j=0}.

**Results.** The ratio field carries two different pieces: a cyclic character quotient, and an independently generated subfield of k(x). With just one additional active lane j it is rational and has index exactly t·j(d−j) in k(Y), even when j generates the entire character group. With at least two additional active lanes it generically recovers k(x) and hence exactly k(x,y^g), where g=gcd(d,S). The same list of singleton dimensions need not give that result on a special cover.

## Frame-free presentation and exact index

Write P_j for the monic product of the branch factors with 1≤b_i mod d≤j. Normalizing all singleton sections by the lane 0 gives the rational functions r_j=y^j/P_j. Indeed the exponent difference in the pole correction is one exactly at the indicated branch residues, by the ceiling formula in the pinned cyclic model. The common pullback mark and the differential disappear. The equality of the budgets A_j=A_0 implies deg P_j=jt.

Let B=k(x), K=k(Y), F=k(r_j:j∈S), and put
```
L = { z ∈ Z^S : Σ j z_j ≡ 0 mod d }.
B0 = k( ∏ r_j^z_j : z∈L ).
```
The functions generating B0 are in B; an integer basis of L suffices. The cyclic deck group acts on F with kernel of order g (take g=d if S is empty). In fact F∩B=B0: to see this, write a fixed rational function as a Laurent-polynomial quotient in the r_j. Multiply numerator and denominator by all nonidentity translates of the denominator. The resulting denominator is invariant and hence, after averaging over the deck group, both numerator and denominator are linear combinations of invariant monomials. Equivalently this is the character analogue of the [equal-degree product-cycle bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c5a69b08ae50a64495a0a34185a2f514c3e20457/sources/project04-product-bank-equal-degree-cycle-ratios.md). Artin fixed-field theory gives [F:B0]=d/g, while Bézout gives FB=k(x,y^g). If S is nonempty, the exact index is
```
[K:F] = g [k(x):B0].
```
Indeed r_j^(d/gcd(d,j)) is a nonconstant rational function of x (it has both branch zeros and branch poles), so the finite degree comparison is legitimate. For just S={j}, B0=k(r_j^(d/g)), whose rational-map degree is (d−j)jt/g from its poles at the roots of P_j. This gives the stated exact index.

## Two distinct nonzero singleton lanes generically see x

Choose j<l in S, and write f=ABC with A=P_j, AB=P_l, so that the factor degrees are jt, (l−j)t, (d−l)t. The two rational quantities
```
U = r_j^l/r_l^j = B^j/A^(l−j),
R = r_j^d = A^(j−d) B^j C^j
```
are in F∩k(x). Fix the squarefree, mutually disjoint A and B. The rational function U is nonconstant, so k(x)/k(U) is finite separable and has only finitely many intermediate fields, by passing to its finite Galois closure.

For each proper intermediate E, the condition R∈E is algebraic and proper in the coefficients of the monic factor C. Algebraicity follows by intersecting E with the finite-dimensional vector space A^(j−d) B^j · k[x]_{≤j deg C}, since that intersection is a linear subspace. For properness, set V=A^(j−d) B^j. If V(C_0+s)^j always belonged to E for every monic C_0 and every scalar s, taking the coefficients in s would show V∈E (coefficient s^j) and jVC_0∈E (coefficient s^(j−1)). Varying C_0 would put x in E if deg C≥2. If deg C=1, C_0 itself is x plus a constant and also puts x in E. This is a contradiction. The nonzero coefficient j uses characteristic zero. Thus for a nonempty Zariski open set in C, k(U,R)=k(x). Split C into the prescribed smaller branch groups if more than three lanes are marked: the branch-count prescription fixes only the factor degrees, not their roots. Consequently the same generic conclusion holds with the rest of the mask imposed. The genericity assertion can be taken *fiberwise*: for each fixed pair A,B, a nonempty open set of C works.

## Same dimensions, different ratio fields: an explicit cubic pair

In both examples d=3, t=2, j=1, l=2, A=x²−1 and B=x²−4. Mark the roots of A with pole multiplicity 1, those of B with 2, and those of C with 0. At m=3 choose the pullback of an unramified base divisor of degree 2. Then all three budgets are 0. The total pole degree is 12 on a genus-4 curve, so the mark is the exact pole divisor of a single function by the same globally-generated line-bundle argument as in the cyclic inverse construction.

- With C=x²−9 the ratio field is exactly k(x²,y), of index two: U=B/A recovers x², r₁ recovers y, and x↦−x fixes both ratios but not the full field.
- With C=(x−3)(x−4), U still recovers x², R=r₁³ recovers C, and x=(x²+12−C)/7. Then r₁ recovers y, and the ratios give the full field.

Thus even full support in three one-dimensional character lanes and identical numerical budgets do not by themselves certify the rational base. The extra invariant is an actual equal-residue rational comparison, not another local rank count. These are characteristic-zero marked geometric models, not a new absolute shtuka, mixed-characteristic transport, or an arithmetic height bound.


## Sharp exceptional-index spectrum for the mask {0,1,d−1}

For this mask one can classify every possible index as the cover varies, not just the generic case. The factor degrees are t, (d−2)t, t, and the two ratios satisfy r₁r_(d−1)=C/A. This rational function of x has degree t, since the monic factors are coprime. The character gcd is one. Therefore [K:F]=[k(x):B0] divides t by the tower law.

Conversely take any e|t and put z=x^e. Choose squarefree disjoint branch factors A_*,B_*,C_* in z of degrees t/e,(d−2)t/e,t/e, with all roots nonzero, such that the two ratios at the outer cover recover k(z,y); existence follows from the generic result above, which only needs the indicated polynomials. When t/e=1, the degree-one comparison C_*/A_* already gives z directly. Substitute z=x^e in every factor. The polynomials in x remain squarefree and pairwise disjoint in characteristic zero. Use the singleton lane mark on the resulting degree-dt cover at a sufficiently large chosen degree; its two ratios are exactly the outer ones and generate k(z,y). The substitution has degree e on the cyclic cover, since x↦ζx for ζ^e=1 fixes z and y and x is a root of T^e−z. Thus the possible indices are **exactly the positive divisors of t**. In particular full character rank can coexist with an arbitrarily large, entirely different missing extension over the rational base.

[Pinned Project 04 source crosswalk and version](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0fb3aab9040e981b2000bea099b0cdb10381600b/sources/project04-singleton-character-lanes-exact-ratio-field.md).
