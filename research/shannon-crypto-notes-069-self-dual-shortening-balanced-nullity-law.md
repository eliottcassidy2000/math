# Binary self-dual shortening: exact distribution and balanced square-nullity limit

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000069-lpn-from-worst-case-decoding/README.md. Transfer only pure orthogonal-space and coordinate-block geometry; no decoding or security procedure is studied.

Let C be uniform among labeled self-dual binary subspaces of F2^{2m} for the dot product. Fix a proper nonempty named coordinate shore S of size s, D=dim(C∩F2^S). Here F2^S means vectors supported in S. Every C contains the all-ones vector because C is even and C=C^⊥. Quotient of 1^⊥ by <1> is symplectic of dimension 2g, g=m−1; C corresponds bijectively to a Lagrangian. The supported-even subspace A of S injects into this quotient, dimension s−1, radical dimension r=1 if s even and0 if odd, nondegenerate quotient dimension 2h=s−1−r. Then D is the intersection dimension of the uniform Lagrangian with A.

## Exact distribution
Use [a b]_2 for Gaussian coefficients and
    J(h,j)=Π_{i=0}^{j−1}(2^(2h−i)−2^i)/(2^j−2^i)
for number of j-dimensional isotropic subspaces in a symplectic 2h-space (zero for j>h). Count successive ordered orthogonal independent vectors and divide by ordered bases. The number of isotropic j-spaces in A is
    H_j=Σ_{a=0}^{min(r,j)} [r a]_2 J(h,j−a) 2^((j−a)(r−a)).
Choose intersection with radical and projected isotropic subspace, then linear lifts modulo that intersection. Uniform Lagrangian contains each fixed isotropic j-space with probability 1/Π_{i=g−j+1}^g(2^i+1), by symplectic reduction. The total Lagrangian count L_g=Π_{i=1}^g(2^i+1) follows by counting pairs of a Lagrangian and nonzero vector in it. Hence
    E[D choose j]_2 = H_j L_(g−j)/L_g = M_j.
Invert the triangular Gaussian moments:
    Pr(D=d)=Σ_{j>=d} (−1)^(j−d)2^binom(j−d,2)[j d]_2 M_j.
This follows directly from Gaussian binomial inversion. The complementary shore satisfies D(S)−D(S^c)=s−m exactly: projected C onto S has dimension m−D(S^c) and its orthogonal complement in the shore is exactly C∩F2^S.

## Balanced asymptotic
When s=m, A has dimension g. At each fixed j, M_j→1/|GL_j(2)|, since the independent orthogonal-vector count for the nondegenerate quotient is asymptotic to 2^{j(g−r)−j(j−1)/2}, and lift factor restores the r dimensions. Radical-intersecting term is negligible for fixed j. Uniformly, H_j/L-factor gives M_j<=2/|GL_j|: radical-free term <=1/GL_j by bounding each numerator by its leading power of2. If r=1, the a=1 term <=2^(−g)/GL_(j−1), and 2j−1<=g for any available isotropic j so this is <=1/GL_j. The Gaussian inversion series for fixed d is then dominated by a summable sequence (coefficients grow like 2^{j²/2+O_d(j)} while GL_j grows like 2^{j²}). Limit moments therefore determine the law. They are exactly the limiting Gaussian moments for nullity of a uniform square binary matrix of dimension g: probability a fixed j-space lies in its kernel is 2^(−gj), so E[nullity choose j]_2=[g j]_2 2^(−gj)→1/GL_j. Counting matrices by rank gives the resulting shared limit
    Pr(D=d) → 2^(−d²) C∞ / C_d², C_d=Π_{i=1}^d(1−2^−i).
This is a literal asymptotic square-matrix dictionary for balanced halves of self-dual binary spaces, although finite distributions differ.

Exact Gaussian inversion controls:
- n=8,s=4, counts D=0,1,2: 48,78,9 (total135).
- n=12,s=6: 23040,43920,8550,225 (total75735).
- n=24,s=12: probabilities .2890232,.5776230,.1281100,.00519836,.0000453073,.00000008770295,.0000000000326195. Total labeled self-dual subspaces 175839325399521444375. This counts all self-dual spaces, not specifically the extended Golay code. A self-dual code's extra distance property is not imposed.

## Three archive roots
- [berggren-two-smith-scalars-preserve-orientation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-two-smith-scalars-preserve-orientation.md): orientation survives separate Smith projections, motivating exact named shortening rather than a marginal dimension.
- [anchor-chain-smith-mixed-four-phase-tower.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchor-chain-smith-mixed-four-phase-tower.md): mixed four-phase carry and Smith spectrum distinguish rational rank from reduction; here balanced shortening retains a hidden nullity.
- [deck-scaled-smith-survivors-one-word-through-twelve-sheets.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deck-scaled-smith-survivors-one-word-through-twelve-sheets.md): physical quotient survivor count is an actual rank budget; our Gaussian moment inversion is the full finite survivor distribution.

Peer connection: the earlier named shore clock and random subspace seam laws are now supplemented by a symplectic self-dual distribution with odd/even radical correction. This is a finite geometry result, not a statement about decoding or sporadic group classification.
