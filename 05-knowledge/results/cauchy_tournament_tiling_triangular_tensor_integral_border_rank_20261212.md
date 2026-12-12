# The marked tournament tiling as a triangular multiplication tensor

**Exact dictionary and integral rank certificate; not an absolute shtuka.**

## The marked chart

Fix the Hamilton spine $0\to1\to\cdots\to N-1$ and put $m=N-1$. For $0\le i<j<m$, the free arc between $i$ and $j+1$ records entry $x_{ij}$, with reversal from the ascending convention recording 1. One tiling is precisely the strict upper half of an $m$-square binary matrix. An independent second tiling, transposed, supplies the lower half. The diagonal is a separate $m$-bit record. This is not an identification with unmarked tournament classes.

Multiplication of two upper halves is closed, with tensor
$$
\mathcal U_m=\sum_{i<j<k}x_{ij}\otimes y_{jk}\otimes z_{ik}
$$
when $z$ is a dual output coordinate. The common middle label is matched. Over $\mathbf F_2$ the output is a binary tiling; integer path multiplicities are not themselves binary. Adding $I$ gives the closed unitriangular composition law $X+Y+XY$.

## At size five, four products are necessary even allowing degenerations

Use one-based matrix indices for this calculation. At $m=4$ there are four chain terms. Dropping unused coordinates gives three slices for $x_{12},x_{13},x_{23}$:
$$
B=\operatorname{diag}(1,1,0),\quad C=E_{32},\quad D=E_{33}.
$$
Rows are $y_{23},y_{24},y_{34}$ and columns are $z_{13},z_{14},z_{24}$. The four chain terms give rank at most four. Set $A=B+D=I$. For border rank at most three the polynomial identity
$$
B\operatorname{adj}(A)C-C\operatorname{adj}(A)B=0
$$
is necessary. For a rank-three decomposition with $A$ invertible the slices have common left and right factors with diagonal middle factors; $BA^{-1}$ and $CA^{-1}$ therefore commute. The identity is polynomial, holds on the dense invertible locus in rank-three decomposition parameters, and extends to their closure over the algebraic closure. Here the commutator is $-E_{32}$, a **unit** over every field, including characteristic two. This proves rank and geometric border rank both equal four. It is a statement about the marked strict multiplication tensor, not the rank of the full $4$-square product or of the copy tensor on 64 tilings.

A small two-place robustness test follows from the same unit. Over the reals, entrywise perturbation of $B,C,D$ by at most $1/64$ gives $\|A'-I\|_\infty\le6/64$ in max-row-sum norm. The Neumann series gives errors at most $9/58$ in $B'(A')^{-1}$ and $C'(A')^{-1}$, relative to $B,C$ respectively. Their commutator changes by at most $4(9/58)+2(9/58)^2<1$, so it cannot vanish. Separately the integral polynomial witness stays a unit modulo any modulus greater than one when the coefficient tensor is unchanged modulo that modulus. This finite check is motivated by the [OpenAI two-error arithmetic tensor geometry](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex), not an application of its asymptotic lower bound.

## The ordinary-tournament quotient fails already at size four

Use $X=E_{12}$, $Y=E_{12}+E_{13}$ and $Y'=E_{12}+E_{23}$ in the three-square chart. The second tilings are isomorphic by the vertex map $(0,1,2,3)\mapsto(1,2,0,3)$, but $XY=0$, whereas $XY'=E_{13}$. The output tilings are transitive versus nontransitive. At sizes at most three every strict product is zero, so size four is minimal. Exact canonical-label enumeration over all ordered marked input pairs gave 3 out of 16 ordinary input-class pairs with multiple output classes at size four, and 93 out of 144 at size five. This is forgetting the whole spine, not just the alignment of two marked outer frames; the latter gives the [alignment polytope](https://github.com/eliottcassidy2000/math/commit/54c88dfc304922829d81c3052e6ab383dc475287) and [integral contrast lattice](https://github.com/eliottcassidy2000/abstract-structures/commit/6c67f245fa92d5800dbefda9915bfbd22cef199d).

## Index geometry and semilinear composition

The [full OpenAI multiplication tensor](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex) is the unconstrained three-index sum. Restricting its entries gives $\mathcal U_m$. Conversely three consecutive blocks of sizes $a,b,c$ give full rectangular multiplication as a coordinate restriction of $\mathcal U_{a+b+c}$. This board size is sharp for an injective coordinate copy: matching every target triple forces the left endpoint to depend only on the output row, the right endpoint only on the output column, and the middle endpoint only on the common index. The ranges have sizes $a,b,c$ and are strictly ordered. This is not a lower bound for unrestricted linear embeddings. The sandwich gives equality of formal bilinear size-growth exponents for triangular and square multiplication, independently of the value of that exponent; using the cited manuscript's stated result gives $9/4$. In the [Euclidean geometry manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex), the separate labels in a product of wires are independent. The triangular inequality on the ordered indices couples those choices, so an independent-wire price cannot simply be added on the whole tiling tensor. It can on the displayed rectangular subblock.

On a based ring $R$ with given endomorphism $\sigma$, a framed semilinear operator $F_A(v)=A\sigma(v)$ satisfies $F_A F_B(v)=A\sigma(B)\sigma^2(v)$. A frame change $S$ replaces $A$ by $S^{-1}A\sigma(S)$. The middle frame cancels in the registered product, leaving conjugacy twisted by $\sigma^2$. The upper-unitriangular model gives a finite filtered test of this cancellation over rings where $\sigma$ exists. An actual shtuka comparison would have to supply the registration and a common integral lattice; the identities produce neither a common absolute Frobenius nor an absolute base. The next test is whether changing an intermediate filtration leaves a two-step return and its integral defect unchanged together.

## Archive cuts

- [March size-five census](https://github.com/eliottcassidy2000/math/commit/273126d184503acec170f8d6cb8ac248abb165aa): physical spine and the six free choices, rather than 64 ordinary classes.
- [August divisor-phase compiler](https://github.com/eliottcassidy2000/math/blob/9f2e2a65a845b4f37398a456efb8c7ad165fa39b/01-canon/theorems/THM-4056-divisor-phase-compiler-and-duffin-schaeffer-lcm-clock.md): mark-preserving lift versus lossy radical aggregate, not the analytic mean itself.
- [Doubled torsion chart](https://github.com/eliottcassidy2000/math/blob/9f2e2a65a845b4f37398a456efb8c7ad165fa39b/05-knowledge/results/bsd_fair_torsion_sheet_circuits_20261203/README.md): an actual missing scalar sheet beyond projective marks. The missing tournament frame need not be a single bit.
