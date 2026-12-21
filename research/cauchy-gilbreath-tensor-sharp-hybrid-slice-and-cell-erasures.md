# Gilbreath tensor geometry: exact recovery after missing faces and additional missing cells

The [dyadic comparison-bank theorem](https://github.com/eliottcassidy2000/math/blob/e7422384a05da2e93b13b468c44b100415d8bac4) identifies the parity comparison code with C_n=C₁^⊗n, where C₁={(x,y,x+y):x,y∈F₂}. The [generalized-weight calculation](./gilbreath-dyadic-comparison-all-generalized-weights.md) gives the cost of an arbitrary set of erased cells in the full bank. An actual reader may instead lose **a whole face along one or more axes first** (one of the three coordinate values along an axis), then lose arbitrary cells in the remaining bank. That structured loss has an exact tensor law, with a strong equality case.

Suppose the first loss leaves a product bank with a axes retaining three coordinate values, b retaining two, and c retaining one, a+b+c=n. The first loss leaves source ambiguity 2^n−2^(a+b), because the three-, two-, and one-value factors have ranks 2, 2, and 1. Write D=2^a and
\[
 d_j=\sum_{i=0}^{j-1}2^{a-s_2(i)},\qquad 0\le j\le D,
\]
where s₂ counts binary ones. Then the fewest **additional** arbitrary missing cells that can increase the ambiguity by r dimensions, 0≤r≤2^(a+b), is exactly
\[
 \left\lfloor r/D\right\rfloor 3^a+d_{r\bmod D}.
\]
Moreover in any optimal ambiguity subspace the additional unknowns split into whole fibers of dimension D with at most one partial fiber. The statement is about linear recovery of the comparison parity source; it does not recover the signed integer comparisons or prove Gilbreath.

## Tensor reduction

Any retained pair among x,y,x+y gives two independent coordinates, so along an axis with two retained values the code is the full binary coordinate space. With one retained value its image is a single unrestricted bit. Thus after the first loss the code, in its actual output coordinates up to reordering, is the direct sum of 2^b copies of C_a, one for each address of the two-value axes. This is a direct sum in the *visible coordinates*; the initial source kernel from one-value axes is counted separately. It is a concrete face-versus-cell distinction in the [arithmetic tensor tetrahedron archive](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/05-knowledge/results/rational_cycles_paley7_converse6_20261207/SPHERE-TETRAHEDRON.md): keeping two independent face readings still changes how ambiguity can be concentrated across the other axes.

For an r-dimensional subspace of this direct sum, its projections on the fibers have dimensions r_i with Σr_i≥r. The sum of their support costs is at least Σd_(r_i); their supports are disjoint across fibers. Conversely any allocation with sum r is realized by taking a direct sum of the minimizing subspaces from the earlier formula.

## Both directions of the binary comparison inequality

Put f_λ(n)=Σ_(0≤i<n) λ^s₂(i). For x≥h≥0,
\[
 f_\lambda(x+h)-f_\lambda(x)
 \begin{cases}
 \le \lambda f_\lambda(h),&0<\lambda\le1,\\
 \ge \lambda f_\lambda(h),&\lambda\ge1.
 \end{cases}
\]
For h=1 this uses s₂(x)≥1; for x=h it is exact since f_λ(2h)=(1+λ)f_λ(h). For remaining cases split the interval into even and odd indices, and induct on h. For even-even, odd-even and even-odd the decompositions respectively give (1+λ)I(a,b), λI(a,b)+I(a+1,b), and I(a,b+1)+λI(a,b), where I is the interval sum and x=2a or 2a+1, h=2b or 2b+1. In the odd-odd case x>h the sum is λI(a,b+1)+I(a+1,b). The induction comparison reduces to the sign of λ(λ−1)(f_λ(b+1)−f_λ(b)); it has exactly the needed direction. This extends the earlier ≤ inequality to the reflected high-weight case, which is necessary for filled fibers.

For positive x,y<D with x+y≤D, λ=1/2 proves d_x+d_y>d_(x+y). For x+y>D, complement from the *end*: the last u weights sum to f₂(u), since s₂(D−1−i)=a−s₂(i). The λ=2 inequality then gives d_x+d_y>d_D+d_(x+y−D), by applying strict superadditivity to D−x,D−y. Thus any two partially occupied fibers can be packed into one partial plus one empty/full fiber, strictly decreasing support cost. Iterating proves the closed formula. Its strict increase rules out Σr_i>r in an optimizer. When Σr_i=r the subspace equals the product of its projected images (same dimension), so the equality statement also covers subspaces that initially might have coupled distinct fibers.

For instance with four original axes, remove a whole coordinate face from each of two axes. There is no initial source-rank loss, but the visible bank now consists of four C₂ fibers. The additional erasure budget for five unknown bits becomes 9+4=13 cells: erase a full four-dimensional fiber and a minimal one-dimensional support in a second. In the unpunctured bank the same budget is 44 cells. Thus the statement can be used to price how robust a finite parity certificate remains after a planned or accidental structured reduction. It says nothing by itself about prime adjacency or whether the remaining high integer carry can be ruled out.
