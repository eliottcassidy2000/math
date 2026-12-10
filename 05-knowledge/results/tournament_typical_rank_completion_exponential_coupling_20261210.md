# A finite-error coupling for typical unmarked rank completions

**Proved.** Fix a field of size \(Q\). On a marked \(n\)-vertex board fix the diagonal to be nonzero, choose the strictly upper entries independently uniformly, and let a separate observer complete the lower triangle independently uniformly. With probability \(1-O_Q(Q^{-n/5})\) over the upper tile, the *conditional* nullity histogram is within \(O_Q(Q^{-n/5})\) in total variation of the limiting iid square-matrix nullity law. There is also an exact finite conditional mixture with rectangular iid laws and a two-sided bound on its defect from the square law. This quantifies the typical collapse of the [Fibonacci catalog of distinct exact histograms](tournament_unmarked_rank_completion_fibonacci_profiles_20261210/README.md). The law here is for uniform marked entries, not uniform tournament isomorphism classes.

## 1. The finite mixture for a localized Ferrers defect

Apply the cited lower-triangular rook reduction to a fixed first tile. If it gives \(p\) rooks, its completed nullity is the nullity of an \(N\times N\) residual Ferrers board, \(N=n-p\). Suppose every fixed zero of this residual board lies in a rectangle of the first \(r\) rows and last \(s\) columns. Outside that rectangle the entries are fully iid. Let \(K\) be the rank of just the top \(r\) rows in this random board.

Conditional on these actual rows, project the remaining \(N-r\) rows to the quotient by their span. They are then iid uniform in a space of dimension \(N-K\). Hence the residual nullity law is exactly the mixture, using the law of \(K\), of right nullities of iid \((N-r)\times(N-K)\) matrices. In particular, write \(\epsilon=\Pr(K<r)\) and let \(\pi_m\) be the right nullity law of an iid \(m\times m\) square, with \(m=N-r\). Then
\[
      \epsilon\,\pi_m(0)\ \le\
        d_{\rm TV}(\mathrm{Law}(\text{nullity}),\pi_m)\ \le\ \epsilon .
\]
Indeed the \(K=r\) component is \(\pi_m\), and every other component has right nullity at least \(r-K>0\). The individual test at nullity zero gives the lower bound. Moreover the uncontaminated \(r\times(N-s)\) portion of the top rows is full row rank except with probability at most \(Q^{r-(N-s)}/(Q-1)\), by a union bound over nonzero dependency vectors up to scaling. This bounds \(\epsilon\) when \(N-s\ge r\). The exact value of \(\epsilon\) can also be computed from the nested top-row support sizes \(d_i\): \(1-\epsilon=\prod_{i=1}^r(1-Q^{i-1-d_i})\).

## 2. Put the random board into the localized regime

For a cut after vertex \(i\), the number of upper rooks crossing the cut equals the rank of the \(i\times(n-i)\) northeast block of the original upper tile. Lower-triangular left operations preserve the span of the first \(i\) rows, and lower-triangular right operations preserve the combinations within the last \(n-i\) columns, so this rank is invariant under the reduction. In rook form the block simply counts rooks crossing the cut. The original northeast block is iid and does not touch the fixed diagonal. The rectangular bound above (or its transpose) therefore gives
\[
 \Pr\big(\exists\, i:\ |i-n/2|\ge h,\ 
             \operatorname{rank}(\mathrm{NE}_i)<\min(i,n-i)\big)
       =O_Q(Q^{-2h})
\]
by summing the two geometric tails.

On the complementary event, set \(k_-=\lfloor n/2\rfloor-h\) and \(k_+=\lceil n/2\rceil+h\). All vertices through \(k_-\) start a rook and do not end one, since their consecutive cut heights rise by exactly one; all vertices after \(k_+\) end a rook and do not start one. So no surviving rows lie before or at \(k_-\), and no surviving columns lie after \(k_+\). Any fixed zero of the residual Ferrers board, which requires the original row index to be no larger than the column index, must lie entirely within the central band. Let \(r\) count surviving rows in that band. Then \(r\le k_+-k_-\le2h+1\); all \(k_-\) early columns survive and are fully free against those top rows. Also the number of surviving fully free lower rows is exactly \(m=n-k_+\), since every row beyond the band survives. Section 1 gives the deterministic conditional bound
\[
      d_{\rm TV}(\mathrm{Law}(\text{nullity}\mid U),\pi_{n-k_+})
                   \le O_Q(Q^{-n/2+3h}).
\]
No approximation of the central profile or distribution of its marks is needed. The northeast-height localization and the qualitative limiting law were also independently identified in the concurrent cut-profile discussion; the estimate here gives an explicit comparison square and an exponential probability and error bound from one finite coupling.

For completeness the iid limit is
\[
 \pi_Q(j)=Q^{-j^2}\frac{\prod_{\ell\ge1}(1-Q^{-\ell})}
                          {\prod_{\ell=1}^j(1-Q^{-\ell})^2},
 \qquad j\ge0 .
\]
Count rank \(m-j\) maps by a pair of full-rank rectangular matrices divided by the order of their change-of-basis group. This gives the finite formula with numerator \(\prod_{\ell=j+1}^m(1-Q^{-\ell})^2\) and denominator \(\prod_{\ell=1}^{m-j}(1-Q^{-\ell})\), times \(Q^{-j^2}\). Comparing finite products for \(j\le m/2\) and using the \(O_Q(Q^{-j^2})\) tail for the remaining \(j\)'s yields \(d_{\rm TV}(\pi_m,\pi_Q)=O_Q(Q^{-m/2})\). Choose \(h=\lfloor n/10\rfloor\) in the two estimates to obtain the claimed simultaneous \(Q^{-n/5}\) exponents.

The consequence is not that typical upper tiles all have the same exact Fibonacci profile. It is that even their *conditional* completion laws are exponentially close, and that the sole finite coupling failure is a top-row rank defect of the localized Ferrers board. The [weighted product-mask reduction](hardy_weighted_product_hankel_blocks_20261210.md) and [marked tiling information split](hardy_tiling_rank_probe_information_splits_20261210.md) suggested isolating which parts of the observation remain active after quotienting; here the large remaining quotient is exactly iid.
