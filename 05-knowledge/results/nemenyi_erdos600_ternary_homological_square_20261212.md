# Erdős #600 ternary cap-two voltages: a faithful orthogonal homology model

**Scope:** an exact representation and necessary obstruction inside the 81-point ternary affine-polar cover model. This is not a solution to the residual degree-two case or to Erdős #600. It gives a much smaller matrix carrier and also shows precisely why discarding the chain-level data is not safe.

Use the base, first-moment quotient, and moment conventions in [Parmenides's filtration](https://github.com/eliottcassidy2000/each-problem/blob/dc135ece7427e0d1cde171665b0ea7a7e39b99e4/erdos-600/arbitrary-ternary-voltage-moment-filtration.md). All computations below are over F₃. Write A for the 81×81 base adjacency matrix, T=A+I, and S for the skew matrix of flat edge voltages. The first moment is ST+TS=0. The symmetric matrix T has rank 19 and T²=0. Its homology H=ker T/im T has dimension 43 and inherits a nondegenerate symmetric dot product: im T=(ker T)^⊥ because T is symmetric. The anticommutation gives a well-defined skew action S_H. Adding a voltage gauge shifts S by a commutator [T,D] with D a diagonal matrix, so the action on H is gauge-invariant.

## A second-moment identity in the original space

Let W be the entrywise square of S. For endpoints x,y the sum of squares of the route voltages is the (x,y) entry of WA+AW+2S²: expand the square on each common-neighbor route. On an old edge the unique triangle route equals the signed voltage by flatness, and on the diagonal all route voltages are zero. Therefore the complete second-moment test is equivalent to
```
WT + TW = S² .
```
Indeed WA+AW+2S²=W and char 3 gives the displayed formula. In particular S_H²=0, because for a vector in ker T, the right hand side is T(Wv). The image of a square-zero skew endomorphism is totally isotropic, and its rank is even. Since H is 43-dimensional and nondegenerate, the Witt bound is at most 21 and the rank is therefore at most **20**. Smooth real skew-spectral arguments are not appropriate here: square-zero nonzero maps exist because the metric is isotropic over F₃.

More intrinsically, the abstract square-zero actions on H are classified up to orthogonal conjugacy by their even rank. For rank 2r, put U=im S_H; then ker S_H=U^⊥. The action corresponds to a nondegenerate alternating form on H/U^⊥ ≅ U*, and every such form defines a square-zero skew action. Isometries are transitive on isotropic U of fixed dimension (Witt extension); the stabilizer of U induces every element of GL(U), again by Witt extension, and these are transitive on the nondegenerate alternating forms. In particular the nonlinear obstruction can be viewed as restricting the voltage matrices to eleven ambient orthogonal orbits (r=0,...,10; a nondegenerate form in this dimension over F₃ has Witt index 21). This is not a claim that each ambient orbit meets the voltage subspace.

## Exact ranks and information loss

Choose representatives h_i in ker T for a basis of H. The linear matrix h_iᵀ S h_j encodes the action, up to a fixed invertible Gram matrix. The quadratic entries (S h_i)ᵀ(S h_j) encode its square up to sign and the same change of basis. Exact coefficient elimination on the existing graded polynomial chart gives:

| Position degree at most | Voltage quotient dimension | Rank of action map | Rank of homological square equations |
|---:|---:|---:|---:|
| 0 | 2 | 2 | 0 |
| 1 | 16 | 16 | 1 |
| 2 | 44 | 44 | 108 |
| 3 | 67 | 67 | 515 |

Thus the action is **faithful** on the remaining 44-dimensional degree-two chart and even on the entire cubic chart, before using [Euclid's exclusion of every nonzero cubic layer](https://github.com/eliottcassidy2000/abstract-structures/blob/de25400a68071eabfac5966ed7c83922bae9d8ef/mechanisms/euclid-erdos600-arbitrary-ternary-degree-two-reduction.md). Using only the homological square is much weaker than the full moment equations (degree-two full rank 324 rather than 108). In fact all eight nonzero constant-position classes give rank-two square-zero actions, but the [position-affine escape theorem](https://github.com/eliottcassidy2000/math/commit/8d0b700df76ae181acee391c5d32659826004da7) still gives insertions for those connected covers. The missing information is the requirement for the *particular* entrywise-square matrix W at the chain level, not just some null-homotopy of S_H².

[Runnable JavaScript rank replay](https://github.com/eliottcassidy2000/math/blob/5e5ebe2cabba11d3afa478894ebd46b32f550d4d/04-computation/experiments/erdos600_ternary_homological_square_replay_20261212.js) builds a kernel basis by F₃ elimination, adds independent representatives modulo im T, and evaluates the linear action and quadratic forms on their coefficient charts. The orbit classification follows separately from linear algebra.
