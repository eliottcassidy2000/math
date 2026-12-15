# The first restricted character obstruction is a whole projective line

Let G=C_p^r, and keep the identity along with a set S of nonidentity projective marks in PG(r−1,p). Normalize the differences from the identity by p, as in the [point–hyperplane character matrix](https://github.com/eliottcassidy2000/math/blob/635a13c1c47c54093766d160040e2a459844a8c5/research/scalar-repeated-prime-character-projective-mark-index.md). Then:

* Every set of at most p marks gives the full restricted deletion order.
* At exactly p+1 marks, the only obstructed sets are **whole projective lines**. Their index is exactly p, given by the single sum congruence.
* More generally, the first missing digit on any set of marks is exactly the failure of independence in the degree-(p−1) projective Veronese evaluation matrix. This does not determine all higher p-power compatibility constraints.

## Pencil test

The normalized character matrix has row x, column ℓ, with entry 1 if ℓ(x) is nonzero and 0 otherwise. Mod p this entry is ℓ(x)^(p−1), independent of any choice of nonzero projective representative. These powers span all homogeneous degree-(p−1) polynomials in r variables over F_p. In fact a linear functional annihilating every power gives a polynomial in the coefficients of ℓ with degree in each variable <p that vanishes on the entire field grid. It is identically zero by iterated univariate interpolation. All multinomial coefficients of degree p−1 are units, so the functional was zero. This is a restricted-evaluation use of the classical [projective point–hyperplane p-rank](https://www.sciencedirect.com/science/article/pii/S0021980069800463), rather than just a rank of the full matrix.

If |S|≤p, fix a mark x. For each other mark choose a linear form vanishing there and not at x. Multiply these forms and pad to degree p−1 with any linear form nonzero at x. This separates x from all the other marks. Repeat for each x to obtain surjectivity mod p. There is no obstruction at any other prime: the full square character matrix has p-power determinant, so projecting its image to the chosen coordinates gives a finite cokernel of p-power order. Surjectivity mod p then makes that cokernel trivial.

If |S|=p+1 and S is not collinear, fix x again. There are two other marks y,z for which the projective line yz misses x. Otherwise, choosing any y≠x would place all other marks on xy, a contradiction. A single linear form now vanishes at both y and z but not at x, saving one degree. Use individual linear forms for the other p−2 marks. The same factorization again gives surjectivity. If S is a whole projective line, the characters restrict exactly to the rank-two characters: any functional on the underlying two-plane extends, and a functional vanishing on the whole plane gives the zero normalized column. Thus the actual integral column lattice, not just its reduction, has index p by the rank-two computation.

## The binary four-vertex test

At p=2 the degree-one evaluation says more: the dimension of the visible first digit is exactly the dimension of the span of the named projective points. A smallest missing combination is three points x,y,x+y on a line; adding the marked identity gives the four-position parity square. If the three directions are independent, the same four reports have no constraint at all. If the directions lie on a line at an odd p, all p+1 nonidentity directions must be marked before an obstruction occurs. The lesson is to retain the marked incidence when using XOR as a gluing test, rather than assume that every four labels carry a forced XOR.

This is a statement about scalar rational-character gluing with a known finite incidence matrix. It is not a claim that the character ring realizes the projective Lean comparison or an absolute shtuka.
