# A sharp spectral ceiling for the second scale of regular tournament extensions

This complements [the binary n^(3/2) gain for every fixed even fan size](https://github.com/eliottcassidy2000/math/commit/3ce0d6d765d9ae155a56cc5675f126d317530cc0) and [Cauchy's four-port population control](https://github.com/eliottcassidy2000/math/commit/eabcb74094e32b954b46e609daf95acb54b17c98). The second-scale constant below is exact for an explicit *real relaxation*. For literal tournament signs it is a ceiling on the possible gain, not a claim of equality.

Let S be any doubly regular skew-sign tournament of size n and D any skew-sign tournament of fixed even size t. Write C for the old-to-new block, with C1=0 and C^T1=D1=w. For binary signs, ||C||_F²=nt. Let P be projection onto the zero-sum new-port space, D_0=PDP, and ||·||_* be the sum of singular values. With E the full squared triangle-pair defect of the extension, define
```
L_t = t(3t−1)/(32(t−1)),
Γ(D) = t ||D_0||_* / (8(t−1)).
```
Uniformly over old cores and new tournaments,
```
E ≥ L_t n² − Γ(D) n^(3/2) − O_t(n).
```
If one instead allows real C with only the two displayed regularity constraints and the Frobenius norm constraint, the minimum of the same block-norm functional is exactly L_t n²−Γ(D)n^(3/2)+O_t(n).

## Why a nuclear norm appears

Let H=C^TC, α=nt/(t−1), and H_0=H−ww^T/n. The known skew-block expansion gives, uniformly under these constraints,
```
32E = 2||H||_F²+t n²−4 tr(C^T S C D_0)+O_t(n).
```
For real C this defines the same functional by ||Q||_F²/32, where Q is the full skew square plus (n+t)I−J. The expansion uses regularity and ||C||_F²=nt, not individual sign entries: the Gram identities use its trace, the residual new block is bounded, and ||CD−J||_F²=O_t(n). Also S1=0, and C1=0 lets us replace D by D_0 in the cross term.

On the zero-sum old space S/√n is an orthogonal complex structure. Remove the column means from C and polar-factor the result as U H_0^(1/2), where U is a partial isometry. Trace duality bounds the flux in absolute value by
```
√n ||H_0^(1/2) D_0 H_0^(1/2)||_* ≤ √n tr(H_0 |D_0|).
```
For the inequality, polar-factor D_0 as V|D_0| with V extended to an orthogonal operator commuting with |D_0|. Apply the product inequality ||AB||_*≤||A||_F||B||_F to H_0^(1/2)V|D_0|^(1/2) and |D_0|^(1/2)H_0^(1/2). Both squared norms are tr(H_0 |D_0|).

Since H_0≤H, this is at most √n tr(H |D_0|). Now tr H=nt and H1=0 imply ||H||_F²=α²(t−1)+||H−α P||_F² exactly. Write tr(H |D_0|)=α||D_0||_*+〈H−α P, |D_0|〉. Completing the square absorbs the last term against 2||H−α P||_F² at a cost at most 2n||D_0||_F² in 32E. This is why the remainder is O_t(n), rather than an uncontrolled loss at the second scale.

## Equality in the real relaxation

Put α'=(nt−||w||²/n)/(t−1). Embed the zero-sum new space isometrically into the zero-sum old space (for fixed t and sufficiently large n). Choose the embedding U so that on each nonzero singular plane of D_0, the old complex structure pulls back to the negative of the polar complex structure of D_0. This is possible by choosing separate orthogonal old complex planes with the needed orientations. Put any zero modes of D_0 in the unused real directions.

Take C=√α' U P+1w^T/n. It satisfies both regularity constraints and ||C||_F²=nt. Its Gram is α P+O_t(1/n) and tr(C^T S C D_0)=√n α'||D_0||_*. This attains the claimed coefficient. This construction does not generally have sign entries.

## Small fans and the staircase gap

For t=2 the zero-sum new space has dimension one, D_0=0, and there is no n^(3/2) flux. For t=4 the largest possible value of Γ(D) is **√5/3**, attained in the real relaxation on every near-regular four-port D. Indeed ||D_0||_F²=12−2||w||²/4≤10, since the four row sums are odd. A nonzero skew form in the three-dimensional hyperplane has exactly two equal nonzero singular values. Near-regularity makes ||w||²=4, giving ||D_0||_*=2√5. This provides a numerical upper limit on the binary four-port gain regardless of how the underlying fan signs are optimized.

For any even t, rank D_0≤t−2 and ||D_0||_F²=t(t−1)−2||w||²/t≤t(t−1)−2. Hence Γ(D)≤t(t−2)√(t+1)/(8(t−1)). If a doubly regular tournament of size t+1 exists, deleting a vertex gives equality in this bound: in the resulting D, w=D1 is balanced, Dw=−1, and D²=−(t+1)I+J+ww^T. The induced skew form is zero on w and has singular value √(t+1) on the orthogonal complement of 1,w. This equality concerns the new-port spectral factor, not the original sign optimization.

The Gram sees how balanced the fan populations are; the trace sees the relative orientation of their skew planes. In the real problem that relative orientation can be chosen freely. The remaining discrete question is how close selected binary fan types can come to the same plane alignment. No exact binary second-scale constant is asserted.
