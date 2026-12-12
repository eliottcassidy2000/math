# The zero-seam tournament multiplication tensor: exact subrank and gauge rigidity

This uses the two pointwise-marked triangular tiles of the [binary board dictionary](https://github.com/eliottcassidy2000/math/commit/0490917049785cba1ba047569c4258e9c4c4d7bc) and the [marked three-bank contraction](https://github.com/eliottcassidy2000/math/blob/fb98aa8e6d61dbbf06ab6a37fd643b228b627d22/research/tournament-gluing-binary-matrix-dictionary.md). We work on the labeled zero-diagonal board, not an ordinary unmarked adjacency matrix; the literal bits work in characteristic two without dividing by four.

For a board of side m=N−1, let V be the off-diagonal matrices over a field K. Define A star B=offdiag(AB). Its tensor, pairing the output with the transposed slot, is
```
T_m = sum over pairwise distinct i,j,k of X_ij ⊗ Y_jk ⊗ Z_ki .
```
The same middle label occurs in both input terms. The full associative product additionally keeps the diagonal channel.

## Exact asymptotic subrank, over every field

For m≥3, the asymptotic monomial subrank of T_m is **m(m−1)**, also its ordinary asymptotic subrank. Monomial subrank counts how many independent diagonal scalar channels one can extract by deleting and rescaling coordinates; the asymptotic value takes the growth per tensor copy. Each of the three modes has dimension m(m−1), giving the upper bound under all restrictions, even after taking powers.

For the lower bound use [Strassen's tight-support theorem, in Christandl–Vrana–Zuiddam §1.3](https://ir.cwi.nl/pub/28609/28609.pdf): for a tight three-tensor, the log asymptotic monomial subrank is bounded below by the minimum marginal entropy of any distribution on the support. The three weights
```
i − Mj,    Mj − M²k,    M²k − i
```
are injective in their own ordered pairs for M>2m, and sum to zero on every support term. Use the uniform distribution on all ordered triples of distinct labels. Each given pair appears in m−2 terms, so every marginal is uniform on m(m−1) pairs. This attains the upper bound with no characteristic restriction. At m=3, each mode coordinate occurs in exactly one term already, giving six independent channels in a single copy. At m=2 the off-diagonal tensor itself is zero.

There is also an exponent equivalence, independent of any claimed numerical exponent: T_m is a coordinate restriction of square matrix multiplication of side m. Conversely, use disjoint index sets I,J,K of n labels apiece in T_(3n); keep exactly the blocks I×J, J×K, K×I. This is ordinary full n-by-n matrix multiplication. So throwing away all equal-label contractions changes the finite tensor, but not its size-family arithmetic exponent. These are restrictions of formal tensors, not claims about reconstructing labels from an unmarked board.

## All diagonal rescalings of the three tensor modes

Let the nonzero entry scalars in the three modes be λ_ij, μ_jk and ν_ki. They preserve T_m precisely when λ_ij μ_jk ν_ki=1 for all distinct i,j,k. For m≥5 these are **exactly** the vertex gauges
```
λ_ij=a_i/b_j,    μ_jk=b_j/c_k,    ν_ki=c_k/a_i.
```
This holds over any multiplicative abelian group (and hence gives no hidden characteristic-dependent diagonal symmetries).

Proof: for distinct rows i,i' and columns j,j' with all four labels different, choose k outside them. Dividing the four triangle equations yields λ_ij λ_i'j'=λ_ij' λ_i'j. The same applies to μ and ν. On the bipartite graph of allowed pairs (complete minus the diagonal matching), these four-cycle relations imply a row-column factorization. Indeed longer chordless cycles cannot have length ≥8, because a row then has at least two nonconsecutive columns and misses at most one. A chordless six-cycle uses the same three row and column labels: each row misses exactly its own nonconsecutive column. Add an external row and use three four-cycle identities, one for each original row, to telescope around that six-cycle. Hence all cycle products are consistent, so factorization follows by propagating from a base vertex.

Write the three factorizations as λ_ij=u_i v_j, μ_jk=w_j x_k, ν_ki=y_k z_i. On distinct triples, (u_i z_i)(v_j w_j)(x_k y_k)=1. Comparing two choices in one index while fixing the other two outside them shows the corresponding product is constant. The three constants multiply to one, so absorbing constants gives exactly the displayed gauges. Common overall scaling of a,b,c acts trivially.

At **m=4**, there are two extra multiplicative parameters: the diagonal stabilizer is a split torus of dimension 13 rather than the vertex-gauge dimension 11. Each of the 36 mode coordinates occurs in two of the 24 triangle equations. Regard the equations as ordered quadruples (i,j,k,l) with l unused. Each coordinate connects two quadruples by swapping the fourth position with one of the first three. The resulting graph is a connected bipartite Cayley graph of S4. After changing the signs on one bipartition its vertex-edge incidence matrix has rank 23 and all nonzero Smith factors one (take a spanning tree). Thus the equations leave 36−23=13 torus parameters, without a hidden torsion factor. At m=3, each coordinate occurs in one equation, leaving 18−6=12.

## What is lost at a composition seam

Let D(A) extract the diagonal. Direct expansion gives
```
(A star B) star C − A star (B star C)
 = offdiag(A D(BC) − D(AB) C).
```
For m≥3 take A=E_12, B=E_21, C=E_13. The left parenthesization is zero and the right is E_13. Over F_q, exactly m field symbols of auxiliary state are needed in the worst case to continue arbitrary products from the off-diagonal read; in characteristic two this is **m bits**. Indeed fix a cyclic derangement permutation P. Every diagonal D arises as (D P)P^(-1), with both input boards zero-diagonal and the visible product uniformly zero. Appending P distinguishes all q^m hidden D by their distinct off-diagonal outputs D P. Keeping the diagonal is sufficient. This seam result concerns storage of the compressed *intermediate state*, not the arithmetic cost of computing it. The discarded diagonal bilinear tensor has exact ordinary and border rank m(m−1) by flattening: its m(m−1) first-mode coordinate slices are independent, and its m(m−1) displayed terms attain that bound.

## Which basis changes stay inside the atlas?

There is also an exact condition before one composes. A two-sided basis change A↦X A Y^(−1) preserves the entire off-diagonal space precisely when X and Y are monomial with the **same** permutation (diagonal factors may differ). Using the trace pairing, the adjoint sends the annihilator of the off-diagonal space into itself: Y^(−1) D X must be diagonal for each diagonal D. Taking D=E_ii gives a nonzero rank-one diagonal matrix. Its sole supported coordinate forces the i-th column of Y^(−1) and i-th row of X to each have exactly one entry, at the matching positions. Invertibility makes the resulting positions a permutation, shared by X and Y. Conversely these simultaneous monomial changes preserve zero diagonals. The three legs of a seam therefore do not inherit arbitrary independent GL basis changes from the full matrix space. Over F₂ the nonzero diagonal factors are trivial; there are just the simultaneous permutations in this two-sided class.

Over a finite field the full product is compatible with entrywise Frobenius. Under basis changes A:H_1→H_0, B:H_2→H_1, ordinary gluing cancels the common middle basis. For semilinear gluing the rule is (A,σ)(B,τ)=(A σ(B),στ); the two middle changes cancel after applying the same σ. The coordinate seams here do not supply an absolute shtuka or global descent datum.

## Reading the linked release

The pinned [OpenAI matrix-multiplication manuscript](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026) reports a numerical exponent and links its Lean scope; neither is needed above or independently rebuilt here. The [arithmetic tensor geometry source, planar two-error bound](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) separates a large congruence error from a small Euclidean error in shared-index copying; it specifically warns that equal cut ranks need not detect the full wire cost. The [adelic comparison source, shared-bits subsection](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex) uses local parity checks in opposite Gaussian sweeps to keep track of which copies cross a cut. Here our analogous check is literal: a missing diagonal channel cannot be reconstructed from the compressed matrix, even with no numerical errors. That is a finite obstruction, not a use of an adelic comparison theorem.
