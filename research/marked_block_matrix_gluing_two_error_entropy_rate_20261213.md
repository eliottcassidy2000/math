# A two-error entropy formula for block-masked matrix multiplication

Read the primary [Arithmetic tensor geometry preprint, Theorem 1.1 and its per-copy corollary](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269ca/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L305). Its two-error theorem is for a product of shared indices, not an arbitrary disjoint sum. A type-class restriction transfers it to these disjoint sums and applies to actual marked matrix multiplication with a block mask. This uses the stated preprint result, not a new proof of that result or of its global arithmetic/trace conclusions.

## The exact asymptotic rate

At a fixed finite planar placement S with half-perimeter Δ>0, let Y=⊕_i Y_i with disjoint local coordinate blocks at every site. Suppose each nonzero Y_i is a product of shared indices in standard bases. Put w_i=w(Y_i), m_i=‖Y_i‖_F², and p_i=m_i/Σ_j m_j. Let P denote the preprint's supremum over compatible planar spectral functionals. Consider sequences of decompositions
[
 Y^{\otimes n}=Z_n+G_n+L_n,\qquad Z_n\in2^{-b_n}\mathbb Z,\quad
 G_n\in2^{q_n}\mathbb Z,\quad b_n/q_n\to0,\quad
 \|L_n\|_F/\|Y\|_F^n\to0
]
(entrywise integrality conditions; q_n≥1). Then every such sequence satisfies
[
 \liminf \frac{\mathcal P(Z_n)}n\ \ge\ R(Y):=\sum_i p_i w_i+\Delta H_2(p).
]
The rate is attainable by dyadic Z_n even with G_n=0. If in addition each Z_n is a sum of 2^{o(n)} local restrictions of wire products, some summand must have length at least nR(Y)−o(n). No matching wire-product construction is asserted.

**Proof.** Under tensor powers, each common sequence of block labels is still a disjoint local coordinate block. Group them by their type t=(t_i), Σt_i=n. Restrict at every site to the same type. The remaining target, after independent local basis permutations, is exactly the shared S-index of dimension \(\binom{n}{t_1,\ldots,t_s}\) tensored with the product of t_i copies of each Y_i. Its weight is \(W_t=\Delta\log_2\binom{n}{t}+\sum t_iw_i\). The projection preserves divisibility and dyadic precision.

The squared-norm masses of the type tensors, divided by the full mass, form the multinomial law of n independent labels with probabilities p. Choose the typical types \(\|t/n-p\|_\infty\le n^{-1/4}\); their total mass tends to one. Their restrictions of the error L_n have disjoint coordinate supports. Thus one typical type has squared relative norm error at most the global squared relative error divided by the typical mass, tending to zero. The preprint's finite two-error inequality applies to this type, since it is a product of shared indices. Its number of entries has log O(n) and W_t/n tends uniformly to R(Y) on typical types by Stirling. Monotonicity gives the stated lower bound on the original Z_n. The wire assertion then follows by the same direct-sum estimate as in the preprint: Δ log of the summand count is o(n).

Conversely, keep all typical types exactly and discard the rest into L_n (G_n=0 and b_n=0). The relative Frobenius loss tends to zero. The typical type tensors are locally disjoint, hence every compatible functional evaluates their union by Δ times the log of the sum of their values exponentiated in units of Δ. There are only polynomially many types and all retained W_t/n tend to R(Y), proving achievability of the spectral rate.

The untrimmed exact value is \(\mathcal P(Y)=\Delta\log_2\sum_i 2^{w_i/\Delta}\). Its difference from R(Y) is exactly \(\Delta D_{KL}(p\|s)\), where s_i is proportional to \(2^{w_i/\Delta}\). Thus ignoring a vanishing fraction of norm can change the leading spectral rate for an irregular packet; it costs nothing precisely when these distributions match.

## Marked square-matrix example: every cut rank agrees

Put input A, input B and output C at the vertices of a unit equilateral triangle. Partition the output row labels and column labels into matching paired blocks, with sizes (u_i,v_i); keep (row,column) if and only if its two block labels agree. The shared inner dimension j is unchanged. As a trilinear tensor the marked masked product is the local direct sum of the ordinary rectangular multiplication tensors of sizes (u_i,j,v_i). Each summand is the product of the row wire, column wire, and inner wire. Thus m_i=j u_i v_i and w_i=log₂(m_i). The robust rate simplifies to
[
                  R(Y)=\log_2\bigl(j\sum_i u_iv_i\bigr)+\tfrac12H_2(p).
]

Take j=9 and symmetric paired blocks of widths (1,4,4) or (2,2,5), within two 9×9 inputs. Both masks keep 33 marked output cells, have squared Frobenius norm 297, and have the three cut ranks (81,81,33): directly the ranks are \(j\sum u_i,j\sum v_i,\sum u_iv_i\). But their robust rates are different: about **8.79712** and **8.73506** bits per copy. The difference is strict without numerical estimation: the normalized product weights are (1,16,16)/33 versus (4,4,25)/33, and \(16^{32}<4^8 25^{25}\) follows from \(5^{50}>2^{112}\). Their exact untrimmed spectral rates are about 8.83396 and 8.81657, respectively.

This construction uses the marked row/column registrations of the block masks and exactly the ordinary summation over the inner address. It uses neither a normalized cyclotomic contraction nor an unmarked tournament trace. It also does not assert a tensor model for the named path-layer count, produce the uniform complex polynomial certificate of the later trace theorem, or give absolute descent.
