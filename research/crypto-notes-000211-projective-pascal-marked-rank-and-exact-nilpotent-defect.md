# Crypto-notes 000211: projective Rule90 tensors have tiny abstract rank and large marked-rank and jet costs

December 23, 2026. [000211, partition rank versus analytic rank](https://github.com/anthropics/crypto-notes/tree/main/notes/000211-partition-rank-vs-analytic-rank) proof-source read: intro, idea, prelim, Taylor, bounded-degree solution, random family, finish, consequences. Its key mechanism is not a fixed-height large-field trick. A polynomial family of zeros, built by successive linear systems of geometrically escalating degree, preserves entropy in the actual infinitesimal deformation ring. The Jacobian part supplies partition products; the remaining defect bounds analytic rank. Repeating a half-rank step avoids a field extension depending on the ambient rank. The source claims constants (2k)^(2k) and 2^O(k), and a Lean proof; no build independently executed.

Here is a concrete exact companion from [the projective Rule90 signature bank](https://github.com/eliottcassidy2000/math/commit/1554a16ed089f799dc174a940dab1288d7c7d10b) and the [odd-prime Pascal extension](https://github.com/eliottcassidy2000/math/commit/6292244301b76b611d57a245171b68fbb029ec0e).

## 1. Exact three-rank separation

Over F_q let V be the nonzero vectors of F_q^d, s=q^d-1. Form the bilinear map and trilinear tensor
```
F(x,y) = sum_(v in V) v x_v y_v,
T(x,y,z) = <z,F(x,y)>.
```
For any nonzero z the diagonal matrix of the x,y form has exactly R=(q-1)q^(d-1) nonzero diagonal entries. Consequently
```
analytic rank(T) = d-log_q(1+(q^d-1)q^(-R)),
partition rank(T) = d,
maximum ordinary matrix-slice rank = R,
minimum partition-product number if z-only slices are forbidden = q^d-1.
```
Indeed averaging the character over x,y gives q^(-R) for every z!=0, 1 for z=0. The analytic rank is strictly above d-1 since R>=d and 1+(q^d-1)q^(-R)<q. The integer partition rank is at least the analytic rank by the standard inequality used in 000211, and at most d by slicing z. To prove the final marked lower bound, extend scalars to F_(q^d) and take z's coordinates to be a basis of this extension over F_q. All v·z are nonzero, so the diagonal matrix is nonsingular of rank s. Each allowed x-only or y-only slice contributes rank at most one after the substitution, so at least s terms were necessary already over the base field. The original coordinate sum attains s.

Thus Fano d=3,q=2 gives abstract rank3, ordinary maximal slice4, and marked endpoint rank7. The actual pair-query cost5 is a fourth invariant, not partition rank. At q=3,d=3 the marked rank26 vs ordinary18, and q=5,d=3 gives124 vs100; both have abstract rank3. The user's 27/125 axis here is an exact finite-vector bridge rather than coincidence.

## 2. Exact deformation defect at an all-zero chart

Use the precise nilpotent geometry of note 211:
```
A_h = F_q[e_1,...,e_h]/(e_1^2,...,e_h^2),
m = span of nonempty monomials e_S.
```
Choose x_v,y_v independently uniformly in m. F is bilinear and has zero Jacobian at the origin. Its deformation defect is therefore t_h=-log_q Pr[F(x,y)=0], in the source's normalization. All singleton coefficients automatically vanish; the D=2^h-h-1 potentially constrained coefficients are indexed by subsets U of size >=2.

For each family Z=(z_U in F_q^d) of dual marks define a matrix M_v(Z) indexed by nonempty subsets S,T of [h]:
```
M_v[S,T] = <v,z_(S union T)> if S intersect T is empty,
           0 otherwise.
```
The Fourier coefficient of the entire joint coefficient distribution at Z is exactly
```
q^(-sum_(v!=0) rank M_v(Z)).
```
Proof: the coefficient of e_U in x_v y_v is the sum of x_(v,S)y_(v,T) over ordered disjoint nonempty S,T with union U. All coefficient vectors at each v are independent of the other v's; each character expectation is the bias of an ordinary bilinear matrix. Thus Fourier inversion gives an exact finite expression
```
q^(-t_h) = q^(-dD) sum_Z q^(-sum_v rank M_v(Z)).
```
This is a genuine mixed-jet bank, rather than a claim that a rank of a single ordinary reduction controls all jets.

If Z is nonzero, some z_U is nonzero. Split U into two nonempty disjoint sets S,T. For the R vectors v with v·z_U !=0, the submatrix on S,T is off-diagonal and nonsingular (even in characteristic two), so rank M_v>=2. All nonzero characters therefore have magnitude <=q^(-2R). Consequently
```
dD-log_q(1+(q^(dD)-1)q^(-2R)) <= t_h <= dD,
TV(joint coefficients, uniform) <= (q^(dD)-1) q^(-2R)/2.
```
For each fixed h the full joint coefficient law approaches uniform incredibly quickly with the rank d, even though the original bilinear map has only d targets and its higher derivatives of order >=3 vanish identically. This cleanly distinguishes Jacobian rank, differentiated rank, marked-endpoint rank, and actual nilpotent defect.

At h=2 the formula is exact:
```
t_2=d-log_q(1+(q^d-1)q^(-2R)).
```
It differs from the analytic rank of T by an actual independent two-product bias, not a heuristic equality.

## 3. Exact three-infinitesimal law over F2

Write a=z_123 and let b1,b2,b3 be the three pair marks. Ignoring the unused full-triple coordinate, M_v has block form
```
[A(v)        (v·a) I_3]
[(v·a) I_3       0    ]
```
after indexing pairs by the complementary singleton. A(v) is a symmetric zero-diagonal 3x3 matrix with off-diagonal entries v·b_i. In F2, its rank is 0 if all vanish and 2 otherwise. When v·a=1, the six-by-six matrix is invertible.

Let N_(3,k)(r) be the number of rank-r 3xk binary matrices, i.e.
```
N_(3,k)(r)=prod_(i=0)^(r-1) [(2^3-2^i)(2^k-2^i)/(2^r-2^i)].
```
For a=0 the exponent is 2(2^d-2^(d-r)) where r is the rank of the pair marks. For a!=0, exactly Q=2^(d-1) vectors v have nonzero v·a. On a's kernel the pair marks have rank r, with 2^3 lifts of each restriction. Thus
```
2^(-t_3)=2^(-4d) [
 sum_(r<=min(3,d)) N_(3,d)(r) 2^(-2(2^d-2^(d-r)))
 +(2^d-1)8 sum_(r<=min(3,d-1)) N_(3,d-1)(r) 2^(-6Q-2(Q-2^(d-1-r)))
].
```
At Fano rank three the exact law gives analytic rank 2.476438..., t_2=2.961081..., t_3=11.651261... out of a maximum 12. At rank four t_3=15.997551... out of 16, and at rank five t_3=19.999999927... out of 20. These are direct finite rank sums; no independence of actual prime signs or general arithmetic-geometric rank transfer is being asserted.

## Archive dictionary

* [Full Witt residue-line all-jet chart cost](https://github.com/eliottcassidy2000/math/blob/main/research/absolute_shtuka_witt_grid_exact_all_jet_chart_cost_20261215.md): preserve the actual named jet order and chart, rather than inferring the global arithmetic object from its first-order reduction. The present exact defect is a separate model in a square-zero multivariate algebra.
* [Nine-point modular geometric rank](https://github.com/eliottcassidy2000/math/blob/main/research/euler-nine-point-modular-geometric-rank.md): two groups with all flattenings equal have different geometric rank. Here abstract partition rank, finite highest matrix slice, generic maximal rank and physically constrained decomposition visibly separate; d=3 at p=3 and 5 gives concrete new examples.
* [Two-diagonal masked tournament tensor](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_tiling_two_diagonals_masked_tensor_cycle_dictionary_20261212.md): observing physical ends rather than the shared diagonal changes the tensor budget. The forbidden-z-slice rank quantifies that structural distinction exactly for the projective mask, and the nilpotent model counts all interactions rather than only named columns.

This is pure abstract finite-field multilinear geometry. It does not identify the absent original absolute-shtuka definition or solve infinite Gilbreath.
