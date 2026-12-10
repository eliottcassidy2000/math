# Seven exact Frobenius character factors for the dyadic Petersen centers

December 10, 2026. The [twisted \(S_5\) census](harmonic_dyadic_petersen_frobenius_twisted_unlabelled_projection_counts_20261210.md) gives more than the number of unlabelled centers. The seven character projections tell exactly which five-label representations retain the hidden degree-two clock. This is a finite-field zeta computation for the projection spaces, not a statement about analytic Artin \(L\)-functions over \(\mathbb Q\).

Let \(X\) denote the admissible Lagrangian or full Klein centers, \(\Phi\) binary Frobenius, and
\[
 T_\chi(f)=\frac1{120}\sum_{g\in S_5}\chi(g)\#\operatorname{Fix}(g\Phi^f\mid X).
\]
For every irreducible character the exact trace is \(A_\chi(2^f)+b_\chi(-1)^f\). The polynomial coefficients below are in ascending degree. The sign twist is denoted by a prime.

| Character | Lagrangian \(A_\chi\) | Lagrangian \(b_\chi\) | Full Klein \(A_\chi\) | Full Klein \(b_\chi\) |
|---|---|---:|---|---:|
| trivial | \((-2,2,-1,1)\) | 0 | \((7,-5,2,-1,1)\) | 1 |
| sign | \((-2,1)\) | 0 | \((7,-4,1)\) | 1 |
| standard \(4\) | \((-9,6,-2)\) | −1 | \((29,-26,8,-2)\) | 2 |
| \(4'\) | \((-9,3)\) | −1 | \((29,-24,4)\) | 2 |
| duad component \(5\) | \((-11,8,-2)\) | −2 | \((35,-29,10,-2)\) | 2 |
| \(5'\) | \((-11,7,-1)\) | −2 | \((35,-28,8,-1)\) | 2 |
| \(\Lambda^2 4\) of dimension \(6\) | \((-13,7)\) | −2 | \((44,-40,11)\) | 1 |

In particular **the degree-two clock is invisible to both one-dimensional characters of the Lagrangian space, but visible to every higher character**. Passing from Lagrangian to full Klein restores it even in the trivial and sign projections. Thus forgetting the labels hides a genuine periodic part in one space but not the other.

## Character calculation

Use the class order \(1,2,2^2,3,3\cdot2,4,5\) with respective sizes \(1,10,15,20,20,30,24\). The standard character is the number of fixed labels minus 1, giving \((4,2,0,1,-1,0,-1)\). The degree-five duad character is the number of fixed duads minus the number of fixed labels, giving \((5,1,1,-1,1,-1,0)\); this is the remainder of the ten-point permutation character after its trivial and standard summands. The exterior square is \((\chi(g)^2-\chi(g^2))/2=(6,0,-2,0,0,0,1)\). The rows, their sign twists, the trivial row and the sign row are the seven irreducible characters (orthonormality and sum of squared dimensions \(120\) also check the table).

Multiply the seven twisted count polynomials by these character values and class sizes and divide by 120. For example the Lagrangian parity vector by classes is \((-40,0,0,2,0,0,0)\), so the standard component is \((-40\cdot4+20\cdot2\cdot1)/120=-1\), though the trivial component vanishes. This is a concrete case where two fields with the same unlabelled trace formula do not give the same trace in their labeled character directions.

## Exact formal factors

Writing \(A_\chi(q)=\sum_j a_{\chi,j}q^j\), exponential generating of the trace gives
\[
 Z_\chi(T)=\exp\!\left(\sum_{f\ge1}T_\chi(f)\frac{T^f}{f}\right)
 = (1+T)^{-b_\chi}\prod_j(1-2^jT)^{-a_{\chi,j}}.
\]
For instance the Lagrangian trivial factor is \((1-T)^2(1-4T)/((1-2T)^2(1-8T))\), with no \(1+T\). The Lagrangian standard factor is \((1-T)^9(1-4T)^2(1+T)/(1-2T)^6\), so that factor reappears before any geometry has changed. As checks, the trivial row recovers the geometric-orbit count; summing the character projections weighted by their dimensions recovers the ordinary count of individually labeled centers, i.e. the identity twist. All identities concern formal equivariant point-count factors, with no unproved purity or infinite-field analogy invoked.
