# The p-cycle profile and the marked pairing beyond the nine-clock

The [nine-clock irreducible fifth-primary result](https://github.com/eliottcassidy2000/math/blob/4f1a31d480cc2ee538b06592b98ffd998b127c47/research/ramanujan_nine_clock_fifth_torsion_irreducible_symmetry_pairing.md) gives Jordan lengths 5 and 3 at p=5. The [marked deletion code](https://github.com/eliottcassidy2000/math/blob/1a66224798a77d404a03aa6f2dd6b0f27d4240f3/research/gauss-nine-clock-petersen-torsion-deletion-code.md) already extends the incidence read to KG(p+1,2). Here the generalization keeps a marked p-cycle and the critical pairing. The abstract Smith groups are known from [Ducey, Hill and Sin](https://arxiv.org/abs/1707.09115).

## A Jordan switch when the relabeling has fixed duads

Let p≥5 be prime, n≥p+1 with n≡1 mod p, and mark a permutation g that is one p-cycle and fixes f=n−p labels. On the group K(KG(n,2))/pK(KG(n,2)), its Jordan type is

    f=1:  ((p repeated (p−3)/2 times), p−2).
    f>1:  ((p repeated f+(p−3)/2 times), (1 repeated binom(f,2)−f−1 times)).

In particular n=p+1 has a shortened block of length p−2; as soon as fixed duads exist, it is replaced by full and trivial blocks only. At (p,n)=(5,6),(7,8),(11,12) the lists are (5,3), (7,7,5), (11,11,11,11,9).

Let B be unsigned point–duad incidence, and D the duad space over F_p with its dot product. The graph module is W₀/⟨1_D⟩ where W₀=ker B. Here is the structural reason: the Laplacian mod p equals BᵀB−J, B is onto (triangle determinant two), and BBᵀ=−I+J is invertible on the sum-zero point space U₀. Thus BᵀU₀ is a direct orthogonal summand in D. Each sum-zero duad vector differs from a vector in ker B by BᵀU₀. The Laplacian image of a total-one vector is 3·1_D modulo that summand: its point vector has constant part 2 since n=1 in the field, Bᵀ doubles constants, and J subtracts 1_D. This gives the named quotient.

Use R=F_p[C_p] and N_g=1+g+…+g^(p−1)=(g−1)^(p−1). The full duad space consists of f+(p−1)/2 free R-orbits (one for each fixed-point-to-moving family and one per moving cyclic distance), and binom(f,2) fixed duads. The point zero-sum space is one free copy plus f−1 trivial lines: choose the moving entries freely and use one fixed point to absorb their total. Split it off as BᵀU₀. By uniqueness of Jordan form the complement V consists of f+(p−3)/2 free copies and binom(f,2)−f+1 trivial lines. The kernel of total on V is W₀, since B maps V into constant point vectors and total(Bx)=2total(x).

If f=1, V is free. An element whose norm in D is 1_D has total (p+1)/2, a unit. Orthogonally projecting off BᵀU₀ does not alter its total or its norm, since 1_D lies in V. Extend this element to a free basis of V and make the other basis vectors total-zero by subtracting suitable multiples of it. The kernel of total cuts one step off its block; quotienting by its norm cuts one more step. Every other block stays free.

If f>1, choose a fixed duad and project it into V. It is still fixed with total one, so the kernel of total removes one trivial direct summand. Then 1_D cannot lie in the norm image, because it is nonzero on fixed duads while all norms vanish there. In the Jordan module of W₀ it has a nonzero component in the trivial summands. A change of basis among the fixed lines absorbs its socle component in the free summands, and quotienting removes a second trivial summand. This explains the discontinuity without altering the named p-cycle or choosing any auxiliary cusp line.

## The critical pairing at n=p+1

Normalize the graph pairing on p-torsion by multiplying the usual positive-Laplacian monodromy values by p and reading them in F_p. Then:

* At p≡1 mod 4 the form is split (only hyperbolic planes).
* At p≡3 mod 4 the form has one anisotropic line besides the hyperbolic planes. Its coefficient is a square exactly when 3 is a square modulo p. In particular it is nonsquare at p=7 and square at p=11. This is a statement about the coefficient of the line, not the trivial fact that any nonzero one-dimensional form is anisotropic.

Work over Z_p. Incidence is onto by the same triangle. On exact ker B the Laplacian acts by mu=(n−1)(n−4)/2=p(p−3)/2. In the degree-zero lattice the complementary BᵀU₀ summand has a unit eigenvalue (mu+n−2). Hence the critical p-primary quotient is killed by p and representatives lift to exact ker B, modulo the named constant relation in its reduction. The monodromy pairing on two such representatives is their dot product divided by mu. Thus on W₀/⟨1_D⟩ the reduced pairing is dot product times c=2/(p−3) modulo p. This generalizes the unit factor 1 at p=5.

For the dot-product determinant first split off BᵀU₀, whose determinant square class is (−1)^p n=−1 in F_p. The perpendicular piece V has determinant class −1 because D has square determinant. Inside V the constant is isotropic and paired with some vector of total one. Removing their hyperbolic plane (determinant −1) leaves W₀/⟨1_D⟩ with square determinant. Its dimension is (p²−p−4)/2. For p≡1 mod4 this dimension is even and −1 is a square, so the form is split, also after scaling. For p≡3 mod4 it is odd. The anisotropic coefficient of the dot-product form has class (−1)^((dim−1)/2), which equals +1 if p≡3 mod8 and −1 if p≡7 mod8. Multiplying by c≡−2/3 gives character chi(3) in both cases by the quadratic character of 2. This is a literal octal sign computation on the graph pairing, not Bott periodicity of the graph or a constraint on the arithmetic 3/4 rail.

Independent modular rank checks: for p=5,7,11,13,17 with n=p+1 the successive ranks of (g−1)^j agree with ((p−3)/2) max(p−j,0)+max(p−2−j,0) at every j. For (p,n)=(5,11) and (7,15) the ranks were (43,28,21,14,7,0) and (89,60,50,40,30,20,10,0). Compute these directly by adjoining the images of degree-zero generators to the mod-p Laplacian image and subtracting its rank. The [scaled Petersen complement pairing](https://github.com/eliottcassidy2000/math/blob/026e603d412ddb095228ace8a8dad2bde47ae7e2/research/petersen-cut-glue-ternary-witt-and-quinary-twist.md) is a second example of why a unit factor can matter. This result is about named graph torsion, not a width-45 CRT identification, a modular-form cusp identification, or an estimate on actual primes.
