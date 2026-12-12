# The dyadic signed-square order has two different outer symmetries

**Proved.** In the signed-square matrix chart let
$$
A=\begin{pmatrix}0&-2\\1&0\end{pmatrix},\quad
B=\begin{pmatrix}1&2\\1&-1\end{pmatrix},\quad
R=\mathbb Z_2[I,A,B,AB].
$$
The full normalizer of R in GL₂(Q₂) is the stabilizer of the unordered pair of its two stable lattice classes. Modulo scalars and the intrinsic unit group, its quotient is C₂×C₂. One generator exchanges the two lattice classes and acts trivially on the intrinsic reduction R/2R; the other fixes both classes and acts nontrivially on that reduction. The complete quotient is visible as **outer automorphisms** of R/4R (that is, modulo conjugations by units of the finite order).

This builds on [Hadamard’s stable lattices and reversal gluing](https://github.com/eliottcassidy2000/math/commit/bdc6a0a5e32e0af5d82763608cd7c83c8be7afc1). It complements [the two extra trace marks for recovering matrix entries](https://app.slack.com/archives/C0CR5PHT4LR/p1797049796859119): the question here is which **conjugations** become distinguishable, not recovering the original matrix.

## The normalizer is exactly the edge stabilizer

Use L₀=(e₁,e₂) and L₁=(2e₁,e₂). The intersection order preserving both is I₀={[[a,2b],[c,d]]}. In it R is cut out by a=d and b=c mod 2. A normalizer must permute the two stable homothety classes. After rescaling a map fixing both classes to preserve L₀ exactly, its determinant has unit valuation so it preserves L₁ exactly too. It therefore lies in I₀×. Every such unit normalizes R: its two lattice reductions are triangular unipotents over F₂, and commute there with each respective triangular matrix of equal diagonal coming from R. Thus conjugation preserves the reversal gluing. The swap A also normalizes R, since A fixes itself and sends B to −B, and A exchanges the lattice classes. These generate the full stabilizer up to scalars.

The character I₀×→F₂ given by b+c mod 2 is additive under matrix multiplication, since a,d of a unit are odd. Its kernel is R×, as inverses of determinant-unit elements of R lie in R by the two-by-two adjugate formula. It is onto, e.g. U=[[1,2],[0,1]] has character 1. Thus the pointwise edge stabilizer contributes one involution. The edge exchange A contributes another with A²=−2 scalar. The resulting order-four quotient is C₂×C₂, since these are distinct nonidentity elements of order two.

## What each digit can see

In R/2R use x=A, y=B−1, so the intrinsic algebra is F₂[x,y]/(x²,y²). Conjugation by A is identity, because its sign on B disappears. The concrete shear U fixes y and sends x to x+xy. For example UAU⁻¹−A=−A(B−1); UBU⁻¹−B∈2R by the explicit parity test. The term xy is nonzero intrinsically but vanishes in both linked lattice reductions. All intrinsic inner conjugations are identity on R/2R because this algebra is commutative. So already at one digit the shear is outer, but the lattice swap is invisible in the intrinsic action.

At two digits, assume a unit W=s+tA+uB+vAB induces the same conjugation as A modulo 4R. It must commute with A and anticommute with B modulo 4R. The latter already gives
$$
WB+BW=2s B+6u I\equiv0\pmod{4R}.
$$
Thus both s and u are even, contradicting the unit criterion s+u odd (the scalar image in the residue field of the intrinsic local algebra). So the swap is genuinely outer at two digits. The shear and its product with the swap remain nontrivial by reducing mod 2. The quotient of geometric normalizers therefore injects into the outer action on R/4R.

## Exact replay

Compute with the displayed integer matrices, checking 2R and 4R by division followed by the two parity tests. Direct conjugation gives the stated two shear reads. For the inner-swap test, all 128 units among the 4⁴ intrinsic coefficient quadruples modulo 4 were enumerated: none simultaneously commute with A and anticommute with B. This is a property of this marked dyadic order, not a claim about all endomorphisms of the original elliptic product.
