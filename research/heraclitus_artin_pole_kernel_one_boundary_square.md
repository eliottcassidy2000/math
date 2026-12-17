# Artin explicit-formula pole terms: one boundary square minus tail energy

Reading edition [#1047](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/7f7be0e6efacb2086eb53dffd8def25a167a6851), checked against its [current pinned guide](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/42c14b6b850563f3ebbe22978c8aaa9965999cd9/Guides/ArtinHolomorphy.md), explains why translating the pole and translating the logarithmic derivatives are separate moves. The original pole term has a further exact split: one positive boundary square minus a nonnegative quadratic tail integral. This exposes what a single aggregate mark does and does not preserve.

## Original edges and conventions

- [P.M46169:139–197](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M46169.lean#L139-L197), w178268, relates the two lines by splitting the real correlation at zero. The line to the right of the pole equals the positive half-line integral; the line to the left equals minus the negative half-line integral. Their difference is K_σ(1−b).
- [P.M50667:43–64](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50667.lean#L43-L64), w605997 and w195506, sums the group-indexed transforms to the product A(z)A(−z), where A(z)=∫_0^T H(u)e^(zu)du and H=Σ_σ F_σ. On z=it it is |A(it)|². The real-axis Laplace sign is checked separately at [P.M50667:74–80](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50667.lean#L74-L80), w178739.
- [P.M50667:135–196](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50667.lean#L135-L196) shows in hC that the residue and the pole integral on Re s=b enter with positive signs **as terms in the assembly**, while the moved logarithmic derivative carries a minus sign. This does not mean that the combined pole contribution is a positive quadratic form. The proof below leaves [the distinct interior-strip log-derivative argument](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M13286.lean#L90-L139) unchanged.

## Recover the combined quadratic form

Let b=1/2+δ as in the source, a=1−b>0, and extend H by zero outside [0,T]. The finite-group sum of shifted correlations is the autocorrelation C(y)=∫ H(u)H(u+y)du, since its Laplace transform is A(z)A(−z); C is even. The **sum** of the explicit formula's residue and remaining pole-line term, including its normalization by |G|, therefore equals the unchanged right-line value

    P = (1/|G|) ∫_(y>0) C(y) e^(a y) dy
      = (1/(2|G|)) ∫_[0,T]^2 H(u) H(v) e^(a|u−v|) du dv.

The factor 1/2 comes from the two triangles away from the measure-zero diagonal. On the entire square,

    e^(a|u−v|) = e^(a(u+v)) − 2a ∫_0^min(u,v) e^(a(u+v−2t)) dt.

Indeed the last term evaluates to e^(a(u+v))−e^(a|u−v|). Define F_a(t)=∫_t^T e^(a(u−t))H(u)du. On this finite box, Fubini gives the **exact identity**

    P = [ F_a(0)^2 − 2a ∫_0^T F_a(t)^2 dt ] / (2|G|).

Thus the exponential moment F_a(0)=0 forces P<0 unless H=0 almost everywhere: vanishing tail energy would make the continuous F_a identically zero, and F_a′=−H−aF_a almost everywhere. A nonzero H≥0 gives P>0, so the single positive direction is real, not an upper bound artefact. The form is strictly negative on the codimension-one boundary-moment hyperplane and has exactly one positive dimension. When a=0 the same formula degenerates to rank one; that is a property of this isolated kernel, not a new boundary assertion about the analytic package.

Because H is a signed sum, this identity is a test of the **aggregate** unweighted pole term only. It does not collapse the sigma-dependent weighted log-derivative term or make any positivity statement for the whole explicit formula. No standalone Lean proof or last absolute-shtuka reconstruction is claimed.

## Named finite comparison

For distinct x_1<…<x_n, the matrix R_ij=e^(a|x_i−x_j|) has exact LDLᵀ with L_ij=e^(a(x_i−x_j)) for j≤i and L_ij=0 otherwise, D_11=1, and D_jj=1−e^(2a(x_j−x_(j−1))) for j>1. The telescoping product from j≤min(i,k) gives R_ik. At a>0 the inertia is one positive and n−1 negative, with no zero. The boundary mark is not arbitrary: its line version uses the same exponential at every coordinate, and the negative energy depends on all suffixes attached to it. Exact integer regression with e^a in {2,3,4,5}, 1≤n≤20, and gaps cycling through 1,2,3 checked 11,480 matrix entries. This finite comparison is independent of numerical quadrature and not a claim that samples establish the integral identity.
