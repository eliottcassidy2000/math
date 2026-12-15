# Integral coefficient descent: truncated Smith ranks give the exact degree profile

The [Project 04 source trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b0983db4e125c897b2e1c1d6f244b938e0340d99/sources/heraclitus-project04-finite-coefficient-descent-profile-20261215.md) compresses the linear-functional equations of original M93769 over a field. Here is the precise integral analogue, plus an obstruction to using one minimal bank at every precision. This is an independent local algebra lemma, not a Lean rebuild or an absolute-shtuka construction.

## Setting and result

Let R be a DVR with uniformizer π and residue field κ. Take an integral polynomial over a finite free R-algebra S, and retain the whole comparison algebra after reducing, not one quotient of S. With a basis of S, write the coefficient-read map B: R^d→R^M from the dual coordinates to the marked base-polynomial coefficients. The output module N_k is the image of B modulo π^k. Let B_{>s} delete the rows of monomials of degree ≤s. For a matrix A over R let b_k(A) be the number of its finite Smith exponents strictly less than k.

- The minimum number of linear coefficient equations generating N_k is b_k(B).
- In a minimal generating family one can attain *simultaneously for every degree threshold s* exactly b_k(B_{>s}) equations of degree >s, and fewer are impossible.
- One must take Smith exponents **before** truncation. The rank over the fraction field or the rank at the first residue digit alone need not tell the profile at a later digit.

To see the evaluation statement, in any R/π^k-algebra E the comparison polynomial evaluates in the free E-module (S/π^k S)⊗E. It vanishes iff all coordinate reads vanish. Generating N_k preserves those conditions. This compares equalities in that whole tensor algebra, not in a compositum or single residue factor. The count is a sharp module-generator profile, not a lower bound for arbitrary equations defining the same set.

## Proof

Write W=R^d, K_k={x : Bx∈π^kR^M}, and Q_{s,k}={x : B_{>s}x∈π^kR^{M_{>s}}}. Then K_k⊆Q_{s,k}. The residue generator space N_k/πN_k is naturally W/(K_k+πW). The image in it of degree≤s polynomials is (Q_{s,k}+πW)/(K_k+πW), with codimension dimκ W/(Q_{s,k}+πW). Reduce a Smith diagonal for B_{>s}: a parameter with diagonal π^v is forced to vanish modulo π exactly when v<k; all unforced parameters survive. Thus this codimension is b_k(B_{>s}), and the same argument for the full B gives b_k(B). These subspaces are nested as s increases. Choose a basis adapted to this flag, and for each basis vector lift it to a polynomial of its first allowed degree. Nakayama makes the lifts a generating family, and no family with the minimum total count can fit more into a degree cutoff than the dimension of that flag piece.

The distinction is that a low-degree element can exist in N_k but vanish in N_k/πN_k. It then buys nothing in a minimal generator bank. The proof carries exactly the part of the degree flag that survives this second quotient.

## A two-coordinate bank cannot serve three precisions

Take S=R×R and the coefficient polynomial with its two coordinates
```
P₁ = 1 + X + π²X³,
P₂ = X + πX².
```
The integral read (a,b) outputs a+(a+b)X+πbX²+π²aX³. The constant and linear coefficients already make B injective mod π and ensure two independent generators are needed at every depth.

At precision k=1, the optimal bank needs a constant equation: its nonzero residual read must lie on a+b=0. At k=2 a degree≤1 equation is needed, forcing b=0 modulo π. At k=3 a degree≤2 equation is needed, forcing a=0 modulo π. Those are three distinct lines in the same κ², so no two fixed numerical reads can be optimal at all three depths. A three-read menu (1,−1),(1,0),(0,1) is sharp and covers every k by choosing an appropriate pair. This is a failure of simultaneous precision and degree compression even in a split integral algebra with no torsion in the full input coefficient register.

## No field-independent fixed menu at rank two

Any prescribed sequence of distinct residue lines can be forced in consecutive depth-degree tests. Start B with two degree-zero and degree-one independent marked columns of the coefficient table (rows of B). Add, at degree j+2, a row π^j u_j whose primitive residue normal has as kernel the j-th desired line. At threshold s=j+1 and precision k=j+1, the older rows are below cutoff and the newer ones vanish; so exactly that line supplies the one needed low-degree generator of the two. Every fixed numerical menu needs at least as many forms as distinct required lines. Over F_p it can therefore require p+1 different forms already at rank two as the degree is allowed to grow.
