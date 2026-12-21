# A terminating residual-face test for positive-tie circuits

[Shannon's circuit reduction](https://github.com/eliottcassidy2000/math/blob/da521f6e94b4e69e42dd62b9025615dc8bf86497/research/shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md) yields, after a singular semidefinite exposure, a linear solution map A↦x(A) on the exposed face. A surviving Gram lift is precisely A≽0, A≠0, and x(A)∈im A. The [corank-two determinant test](https://github.com/eliottcassidy2000/math/blob/3460c23daabb706b3d85db589f2678a6f9435f60/research/euclid-positive-tie-corank-two-complete-determinant-test.md) is the first exact case after ruling out rank-one lifts. The following descent proves the suggested higher-corank reduction, and does not require assuming PSD solutions already have maximum rank on the original exposure.

## One descent step is an exact equivalence

At a stage let L be any subspace known to contain im A for every surviving lift. Initially it is the kernel of the exposing matrix. On Sym(L) define
```
B_L(A) = x(A) mod L.
```
A surviving lift necessarily lies in ker B_L, but merely satisfying B_L=0 is not sufficient for a singular A.

* If ker B_L contains a matrix positive definite on L, that matrix itself supplies a lift, since its image is all of L.
* Otherwise the strict semidefinite alternative gives a nonzero M in im B_L* that is positive semidefinite on L. For all candidate A, trace(MA)=0. Positivity forces im A⊆ker(M|L), so replace L by that smaller subspace and rebuild B with the new codomain K/L. This replacement loses no witnesses. Any witness found in the smaller face remains a witness to the original problem.

The alternative follows by separating the open positive cone from the linear subspace ker B_L; a nonzero separating linear functional vanishes on that subspace and is nonnegative on the cone, hence has a PSD representing matrix. Conversely a nonzero PSD M has positive pairing with every positive-definite matrix. The image inclusion for a PSD A follows from trace(A^(1/2) M A^(1/2))=0. No strong-feasibility assumption on the original face is needed.

The dimensions decrease strictly. At L=0 the certificate succeeds. If all signed lifts pass, any step reaching dimension one already certifies success, by the rank-one signed-lift obstruction. Thus at most corank−1 actual reductions are necessary in that situation. This is an exact finite sequence of alternatives, not a search over arbitrary nonlinear ranges.

## Closed route at corank three

At dim L=3, a positive-definite member of ker B_L is a failure witness. Otherwise take any nonzero PSD dual witness M. If rank(M)≥2, the rank-one obstruction closes the test immediately. If rank(M)=1, restrict to its kernel plane and recompute x(A) mod that *plane*, not mod the original 3-space. The complete 2×2 determinant test then applies. Rank-deficient candidates in the first face are therefore neither automatically rejected nor automatically allowed.

To see why the new range equations matter, consider the abstract linear range problem L=span(e₁,e₂,e₃) inside R⁴ and x(A)=A₁₁ e₂+A₂₂ e₃+A₃₃ e₄. The first dual test forces A₃₃=0, the new plane test forces A₂₂=0, and the line test forces A₁₁=0. This is only a toy linear map, not a claimed dyadic tie record; it illustrates why retaining the first codomain would license spurious residual blocks.

This clarifies how to test a specified near-optimal Moore comparison record. It does not construct the 1,730-tie record or establish the Moore graph's existence.
