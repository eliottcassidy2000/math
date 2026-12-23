# Cycle 090 — smallest binary Gram obstruction and universal norm-circle witness

Manifest 000090 title only; independent pure finite geometry. Roots: [Ferrers sentinel Gram determinant](https://github.com/eliottcassidy2000/math/commit/2bc66772ca26695647d9de1cb47338f334190c37), [grounded rook graph repairs](https://github.com/eliottcassidy2000/math/commit/664a375e16ab5b0c3670635fa74f8fe7e431260b), [norm-circle elliptic petals](https://github.com/eliottcassidy2000/math/commit/24270688bc2accb83ea91363d3dea6d667d7c). Strengthens 089's full Fourier counterexample to low-point exact geometry.

Let rank metric on 2×2 matrices over F_q, t=q^-s, kernel t^rank(X-Y). In End_Fq(F_(q²)), every map uniquely z->a z+b z^q. Determinant is Norm(a)-Norm(b): for b!=0, singular iff z^(q-1)=-a/b solvable for nonzero z, exactly when norms equal; determinant value follows by quadratic character basis or directly by composition of Frobenius. Only zero map rank0. Thus define norm-circle sets A={(a,0):Norm(a)=1}, B={(0,b):Norm(b)=1}. Each has q+1 points. Within each shore, distinct differences invertible (rank2); across shores, difference has rank1. On all 2(q+1) points the signed balanced vector + on A,- on B has Gram eigenvalue 1+q t²-(q+1)t=(1-t)(1-q t), strictly negative for 0<s<1. This is a universal finite Gram witness independent of prime-power height (embed field matrices at the highest digit when needed). All two- and three-point tests nevertheless pass strictly by 089. This is an explicit geometric analogue of a norm-circle seam.

For q=2 the exact smallest number of points with a negative Gram eigenvalue is:
   5 if 0<s<1/2,
   6 if 1/2<=s<1.
For five-point witness choose 3 norm-circle points on one shore and 2 on other. The constant-on-shores 2×2 compressed determinant is (1+2t²)(1+t²)-6t²=(1-t²)(1-2t²), negative iff t>1/sqrt2. The full 3+3 witness covers remaining range. At exact half exponent all five-point matrices PSD though some singular; sixth point needed.

Proof of minimality by complete exact small-subset determinant table. In F2 matrix space the six invertible differences, using row-major bits, split into nonzero vectors of two additive planes {6,11,13}, {7,9,14}. They intersect only0 and span F2^4. Thus identify matrix addresses with a 4×4 rook grid: distinct points in same row OR column have difference rank2; all others rank1. For any point subset compute determinant as sum over permutations sign*pi t^(sum rank distances). Factor (1-t)^u(1+t)^v; remaining polynomial coefficient list in ascending degree is given below. All subsets of size4 (1820) and size5 (4368) included; counts distinguish multiplicities of identical polynomials, not isomorphism classes.

Four-point residuals (count;u,v;coefficients):
8;3,3;[1,0,3]
288;3,1;[1,2,2,2,-1]
96;3,3;[1]
36;3,0;[1,3,4,4]
288;3,1;[1,2,1,0,-1]
216;4,4;[1]
576;3,1;[1,2]
288;3,1;[1,2,-1]
24;3,0;[1,3]
Each is nonnegative on 0<=t<=1, strictly positive for t<1; proper minors PSD by three-point theorem, so every four-point Gram PSD.

Five-point residuals:
96;4,2;[1,2,2,2,-2]
288;4,0;[1,4,6,4,-2,-4]
288;4,2;[1,2,0,-2,-2]
144;5,2;[1,3,4,4]
96;4,4;[1,0,-2]
576;4,0;[1,4,5,2,-1,-2]
576;4,2;[1,2,-1]
576;5,3;[1,2]
576;4,2;[1,2,-2,-2]
144;4,0;[1,4,4]
576;4,0;[1,4,3,-2,-1]
144;5,2;[1,3]
288;4,0;[1,4,2,-2]
Every residual >=0 for 0<=t<=1/sqrt2 by elementary comparisons t^higher<=t^lower; the potentially tight one is 1-2t², and 1+2t-2t²-2t³=(1-2t²)+2t(1-t²). Thus all principal minors nonnegative through size5 at t<=1/sqrt2. Finite enumeration is exact integer polynomial arithmetic, no numerical eigenvalues used in certificate. Reproduce by looping subsets of row-major four-by-four grid, all permutations and rank distances, grouping coefficients; factors via synthetic division at ±1. This proves sharp witness cardinalities at binary rank2. No global GRH proof, but an exact finite higher-point Gram obstruction in the marked integral comparison model.
