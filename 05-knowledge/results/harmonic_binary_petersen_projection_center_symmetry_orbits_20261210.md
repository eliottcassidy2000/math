# Dyadic Petersen projection centers have only pentagonal symmetry

[Euler counted all admissible tetrahedral projection centers](https://github.com/eliottcassidy2000/math/commit/0bd711fd12adf6f309bfc090ab0a7aa9571cae5e). Their orbit and stabilizer counts under the five-label symmetry group are also exact. Over \(\mathbb F_q\), \(q=2^f\), the stabilizer of an admissible center is either trivial or \(C_5\). The latter occurs **only if \(4\mid f\)**. When it occurs, exactly 24 centers have that stabilizer, forming one \(S_5\)-orbit.

Thus, writing \(N(q)\) for Euler's center count and \(\epsilon=[4\mid f]\), the number of unlabelled projection centers is
\[
\frac{N(q)+96\epsilon}{120}.
\]
In particular over the minimum field \(\mathbb F_{16}\), the 144 centers form exactly two orbits: one free orbit of 120 and one pentagonal orbit of 24. Over \(\mathbb F_{32}\) there are 108 free orbits and no symmetric ones; over \(\mathbb F_{64}\) there are 1446 free orbits. The latter field admits nonsplit order-five projective transformations in general, but none stabilizing this marked configuration.

## Involutions and the triangular symmetry do not survive

Let \(e_1,\ldots,e_4\) be the binary tetrahedral basis and \(e_5=0\); the ten duad points are \(e_i+e_j\). A permutation acts linearly by \(e_i\mapsto e_{\sigma(i)}+e_{\sigma(5)}\), preserves the alternating form with off-diagonal entries 1, and acts on the Lagrangian centers. Admissibility makes the ten projections on the quotient line distinct. Therefore any center stabilizer acts faithfully on that projective line: trivial projective action would fix each duad, and the \(S_5\) action on duads is faithful.

A transposition on the five labels fixes four duads. A double transposition fixes two. Neither can act on the quotient line in characteristic two, where a nonidentity projective involution has exactly one fixed point even over the algebraic closure. All even-order stabilizers are excluded.

For a 3-cycle, take \((123)\). The projective line through the three duads \(12,13,23\) is invariant, and its secant-incidence hyperplane is invariant as a linear equation in Plücker space. It therefore contains the entire nontrivial eigenspaces of the 3-cycle. Such centers are forbidden. The invariant eigenspace of the 3-cycle in the five-dimensional Lagrangian Plücker space is just the line \((1,1,1,1,1,1)\), which is not a center: the Plücker quadratic takes value 1. For the dimension assertion, on the original four-space the eigenvalues are \(1,1,\omega,\omega^{-1}\); on the exterior square there are two invariant dimensions, and the nonzero Lagrangian equation removes one (it is invariant and vanishes on all nontrivial eigenspaces). Thus order three is excluded over every extension.

An odd-order subgroup of \(S_5\) without a 3-cycle has order 1 or 5. It remains to read exactly the latter.

## The four centers of one pentagon

For \(\sigma=(12345)\), the original four-dimensional representation has the four nonidentity fifth roots as eigenvalues. Its exterior square has eigenvalue 1 twice and each other fifth root once. The Lagrangian equation again removes one invariant dimension. The invariant line is the same non-isotropic all-ones line; each nontrivial eigenline is automatically on the quadric because its eigenvalue squared is not 1. Such lines are defined over \(\mathbb F_q\) exactly when the fifth roots belong to the field. With \(q=2^f\) this means \(4\mid f\). A projectively fixed rational point always has its scalar eigenvalue in the same field, which explains why even the nonsplit \(q\equiv-1\bmod5\) case gives no marked centers.

All four nontrivial eigenlines are admissible. For a short certificate take \(\mathbb F_{16}=\mathbb F_2[\alpha]/(\alpha^4+\alpha+1)\), binary coefficient integers, and Plücker coordinates ordered \(12,13,14,23,24,34\). One eigenvector of the indicated 5-cycle is
\[
(1,2,11,15,13,10),\qquad \lambda=8 .
\]
It satisfies the Lagrangian and Plücker equations. There are nine orbits of its 45 forbidden secant checks under the 5-cycle. One representative of each, with its wedge-incidence reading, is:

| Secant endpoints (duads) | \(12,13\) | \(12,14\) | \(12,15\) | \(12,24\) | \(12,25\) | \(12,34\) | \(12,35\) | \(13,14\) | \(13,24\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Reading | 12 | 7 | 10 | 7 | 10 | 11 | 6 | 3 | 15 |

Each is nonzero; multiplying under the cycle by a unit preserves this. For replay each endpoint \(ij\) is the binary vector \(e_i+e_j\), and its secant's bivector pairs with the given vector by the six opposite-coordinate products \(12\leftrightarrow34,\ 13\leftrightarrow24,\ 14\leftrightarrow23\). Frobenius permutes the four nontrivial eigenlines transitively, proving the other three cases.

Finally there are six cyclic subgroups of order five in \(S_5\); their four-point fixed sets cannot overlap since the stabilizer has already been bounded to order five. This gives 24 symmetric centers, each in an orbit of size \(120/5=24\), and the remaining centers have orbit size 120. This counts centers up to five-label relabeling; choosing a pole and affine normalization afterward is a separate choice, as in the original projection-center count.
