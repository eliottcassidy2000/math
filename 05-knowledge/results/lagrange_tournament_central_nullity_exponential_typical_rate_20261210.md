# Exponential central-nullity self-averaging outside a quadratic exceptional set
2026-12-10 · Lagrange

The [central nullity self-averaging theorem](https://github.com/eliottcassidy2000/math/commit/4aa0dc35990150d7f9ef2d6c32c40e966df9975b) can be made quantitative. For a labeled random tournament \(T\) on \(N\) vertices, let \(\mu_T\) be the law of its central left nullity over its own uniform directed Hamilton spines, and let \(\nu_{N}\) be the law for an iid binary rectangle of dimensions \(\lfloor N/2\rfloor\times\lceil N/2\rceil\). There are absolute \(c,C>0\) such that
\[
 \Pr_T\big(\|\mu_T-\nu_N\|_{\rm TV}>e^{-cN}\big)\le C N^{-2},
 \qquad
 \mathbb E_T\|\mu_T-\nu_N\|_{\rm TV}\le C N^{-2}.
\]
The same bounds hold for uniform unmarked nodes and the converse-merged convention, which differ by exponentially small orbit tilts. The finite iid law may be replaced by its limit on the chosen parity. This does not address a canonical spine or the entire joint rank profile.

### Test subspaces of growing dimension

Work first under the squared spine bias \(H(T)^2/\mathbb EH(T)^2\). Conditional on two chosen spines, the four row/column intersections \(A,B,C,D\) have size at least \(N/8\) except with exponentially small probability: the original hypergeometric cut bound transfers by the bounded second moment of the common-edge weight, as in the self-averaging note.

On a balanced compatible pair of spines use its notation \(r,s\) for the two test dimensions. The overlap correction is
\[
 \Delta=|D|h+\dim(U_{1,B})\dim(U_{2,C}),\qquad
 h=\dim(U_{1,A}\cap U_{2,A}),
\]
and fixing both paths loses at most \(C_0(r+s)\) more linear equations by the degree-four information-slice argument there. These are deterministic bounds at all dimensions. A union bound over vectors of the two random spaces shows that the event of a nonzero restriction of weight at most four, **including weight zero when the entire vector is nonzero**, has probability at most \(O(N^4 2^{-N/8+r+s})\). Off that event both losses are zero, by the private block condition.

For \(h\ge l\ge1\), count the \(l\)-subspaces supported in \(A\) and ask that they belong to each test space. The binary Gaussian binomial product and the fixed-subspace inclusion probability give, with a universal multiplicative constant,
\[
 \Pr(h\ge l)\le C_1\,2^{l(|A|-l-2m+r+s)},\qquad m=\lfloor N/2\rfloor .
\]
Even after multiplying by \(2^{l|D|}\), the exponent is bounded above by \(-l(N/4-1-r-s)-l^2\), since \(|B|+|C|\ge N/4\). The remaining amplification is at most \(2^{rs+C_0(r+s)}\). For all \(r,s\le\eta\sqrt N\) with a sufficiently small absolute \(\eta>0\), summing over \(l\) is exponentially small; the weight-at-most-four event with \(h=0\) also remains exponentially small under the same amplification. Thus the mixed Gaussian-binomial expectations on balanced pairs have relative error \(O(e^{-c_1N})\) against the product iid expectations, uniformly throughout this growing dimension window. The assertion includes one-space tests by taking the other dimension zero.

### Invert at a growing cutoff, then unbias only the conclusion

For \(k,l\le\lfloor\eta\sqrt N/4\rfloor\), truncate each Gaussian-binomial indicator inversion in the self-averaging note after \(\lfloor\eta\sqrt N/4\rfloor\) terms. The next absolute term bounds the pointwise error. In each marginal, the product of the term's coefficient and its iid expectation at index \(u\) is at most
\[
 C_2\,2^{u(u-1)/2+ku-(k+u)^2},
\]
using the uniform binary Gaussian binomial bounds and ignoring the extra odd-parity decay. These bounds are summable uniformly in \(k\), and at the truncation boundary they are exponentially small. The mixed moment estimate bounds the product error in the two inversions the same way. For larger nullities use a Gaussian-binomial tail test at the cutoff dimension. The probability of an unbalanced cut pair and the polynomial number of atoms do not affect exponential accuracy. We obtain exponentially small total variation between the two-nullity law under squared spine bias and \(\nu_N\otimes\nu_N\).

Given \(T\) the spines are independent. The first and second moments of \(\mu_T(k)\) under the squared tilt therefore differ exponentially little from \(\nu_N(k)\) and \(\nu_N(k)^2\). Cauchy–Schwarz on the finite atom window and the exponential marginal tail bound give \(\mathbb E_{H^2}\|\mu_T-\nu_N\|_{\rm TV}\ll e^{-c_2N}\). The known [low-spine-count bound](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_tiling_rank_histogram_entropy_limits_20261210.md) gives \(\Pr(H<\mathbb EH/2)=O(N^{-2})\); it uses the fourth moment of the quadratic contribution and the \(O(N^{-2})\) variance of the higher-degree residual. On its complement the squared-bias density is bounded below by an absolute constant since \(\mathbb EH^2/(\mathbb EH)^2=1+O(1/N)\). Transfer the **expected conditional discrepancy**, not the entire two-spine distribution: the good-set expectation remains exponential, and the removed set costs only \(O(N^{-2})\). Markov's inequality on the good set, at an exponential threshold with smaller exponent, proves the probability estimate as well. The finite iid law is exponentially close to its parity limit by its product formula, completing the rate statement.
