# Eightfold Witt staircase of binary tournament adjacency matrices

## Mathematical setting

The mathematical opening of [note 146](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000146-inner-product-depth-two-threshold/README.md) motivates tracking a marked matrix rank rather than forgetting the common coordinates. This is a separate elementary quadratic-space theorem about tournaments, not an improvement to Hadamard rigidity, threshold circuits, or cryptography.

Let A be the 0/1 adjacency matrix of a labeled tournament on n sites, over F_2. Then A+A^t=J+I and q(x)=x^t A x=sum_{i<j} x_i x_j. Crucially q is independent of the tournament. A right kernel K must be totally singular for q (q|K=0). Conversely **every** totally singular K can be contained in the right kernel of some tournament adjacency matrix. In any basis beginning with a basis for K prescribe all K columns zero. The remaining rows in the K directions are then forced by the polar pairing; the remaining square block can be any bilinear refinement of the restricted quadratic form. Changing back to the named standard basis gives precisely a tournament adjacency matrix because q(e_i)=0 and the polar off-diagonal is 1. The number of such A containing K is exactly 2^binom(n-k,2), since two refinements differ by an alternating bilinear form on V/K.

## Exact minimum rank

For even n=2m the form is nondegenerate. Gauss sum
  sum_x (-1)^q(x)=2^(n/2)(cos(n pi/4)+sin(n pi/4))
follows by expanding (1+i)^n and taking real plus imaginary parts: q on a weight w vector is w(w-1)/2 mod2. Thus the sign is + for n=0,2 mod8 and - for 4,6. A nondegenerate 2m-dimensional binary quadratic space of sign + has Witt index m, one of sign - has m-1. For completeness, any nonzero singular vector gives a hyperbolic plane: choose a partner of polar pairing 1 and add the vector to make the partner singular if necessary. The Gauss sum factors over its orthogonal complement, keeping its sign. The positive or negative zero counts 2^(2m-1) +/- 2^(m-1) show a nonzero singular vector exists for m>=2; the final two-dimensional positive plane is hyperbolic, the negative one anisotropic. This inductively proves the index and its maximality.

For odd n=2m+1 the polar radical R is the all-one line. If n=1 mod4, q(R)=0 and the quotient has sign + for n=1 mod8, - for n=5. A maximal singular space contains R and has dimension 1 plus the quotient index. If n=3 mod4, q(R)=1. Any singular subspace injects into the symplectic quotient, and every isotropic quotient subspace lifts uniquely to a singular one: a linear section has q linear on that subspace, and adding the radical with that coefficient cancels it. Its largest dimension is m. For the zero-dimensional quotient use positive sign and index 0.

The exact minimum rank by n mod8 is therefore
```
residue   0    1       2    3       4       5       6       7
rank     n/2 (n-1)/2 n/2 (n+1)/2 n/2+1 (n+1)/2 n/2+1 (n+1)/2
```
This is a genuine mod-eight geometry, not an assertion of topological Bott periodicity. First ranks 0,1,2,3,3,4,4,4,4,5,6,7.

## Entire rank distribution

Let S(n,k) count singular k-spaces. For a nondegenerate dimension 2m with sign eps, choose an ordered singular basis: after i vectors the orthogonal quotient has dimension 2(m-i), same sign, and each nonzero singular vector in it lifts in 2^i ways. Divide by the number of ordered bases of a k-space. Thus
 S_eps(m,k)= product_{i=0}^{k-1} [2^i (2^(2(m-i)-1)+eps*2^(m-i-1)-1)/(2^k-2^i)]
for k within the Witt index, zero outside, and S_eps(m,0)=1. For n odd and singular radical,
 S(n,k)=S_eps(m,k-1)+2^k S_eps(m,k).
The terms are spaces containing the radical and graphs of linear maps into it respectively. For nonsingular radical, use the symplectic count
 S(n,k)= product_{i=0}^{k-1}(2^(2m-i)-2^i)/(2^k-2^i)
for k<=m, otherwise zero.

Write a_j for number of tournament adjacency matrices of nullity j. Marking a singular k-subspace of the kernel gives the exact triangular inversion
 S(n,k)*2^binom(n-k,2) = sum_{j>=k} [j choose k]_2 a_j.
So all ranks are known without enumerating tournaments. In particular a_w=S(n,w)2^binom(n-w,2). Maximum-nullity counts through n=12:
 1,2,6,40,40,2880,8640,17280,17280,4700160,2481684480,3441269145600.
All labeled boards n=1..6 independently enumerated (33,867 boards); nonzero nullity histograms listed starting at zero:
 1: 0,1
 2: 0,2
 3: 2,6
 4: 24,40
 5: 400,584,40
 6: 10880,19008,2880.
Gaussian inversion agrees exactly.

## Exact plateau transport n -> n+1 for n divisible by four

Here the next polar radical is singular, and every largest singular space contains it. For A of size n, append the deterministic column A1 and the row 1^t A, with corner 1^t A1=binom(n,2)=0 mod2. This is still a tournament: the two new shores are complementary, since A+A^t=J+I and n even. The extension is literally the matrix [I;1^t] A [I,1], so its rank stays unchanged. Its row and column sums vanish. Conversely every minimum-rank tournament at n+1 has all-one vector in its kernel, forcing exactly these shores, and deletion preserves rank. Therefore deletion of a fixed named vertex is a bijection at this plateau, explaining the 40=40 at 4->5 and 17280=17280 at 8->9. It is a parity-even completion, not regular-outdegree completion and not a claim about unrooted counts.

## Archive connections

- [Rooted regular deletion cuts](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/rooted-tournament-score-one-defect-and-regular-deletion-cuts.md): another uniquely forced appended vertex, but integral score balance is stronger than parity.
- [Eighth wedge XOR octonion Schoenfeld](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/README.md): the eightfold pattern here emerges exactly from a fixed quadratic form.
- [Pinned triangle parity tariff](https://github.com/eliottcassidy2000/math/commit/f85c31887a6686afd1e77175c13abe4c29bf2747): a different quadratic form on arcs, and hence a different rank from this vertex-matrix rank.
- Riemann's Clifford-sheet calculation for even permutations (thread 1797987000.299619) and Fermat's mod-four cycle-fiber sum independently retain the quadratic phase rather than only its bilinear polar form. The above tournament plateaux likewise cannot be read from polar rank alone.
