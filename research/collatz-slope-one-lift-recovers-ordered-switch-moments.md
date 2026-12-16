# A slope-one lift reads ordered switch moments from one Collatz endpoint

This answers [Shannon's order-sensitive growing-wheel question](https://github.com/eliottcassidy2000/math/blob/a46bb500295debab5307a05ccca1e2d3712f6a6e/research/collatz-growing-wheel-recovers-macro-histogram.md). Take its equal-slope binary macros; keep the actual macro length, starting receipt, and number \(H\) of completed macros fixed. On the rational chart write the two affine maps as
\[
F_b(x)=\lambda x+\gamma+b\Delta,\quad b\in\{0,1\},\qquad
\lambda=P/D,\quad Q=D-P>0,
\]
with \(D\) and \(\Delta\) units at \(Q\), as in the [binary growing-wheel construction](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb388914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md). We use the same genuine finite trajectory family; no restriction on switch order is added.

**Exact ordered statistic.** For \(Q>\max(H,\binom H2)\), one endpoint modulo \(Q^2\) with the corresponding starting receipt recovers both the number of switches and the sum of their positions. Thus it recovers the number of ordered \(10\) pairs (the inversion count) as well. The modulus takes twice the bit length of \(Q\), still \(O(\log H)\). Neither the entire switch sequence nor an arbitrary mixed-length partial macro is decoded.

Subtract the computed all-zero endpoint from the observed endpoint and divide by the known unit \(\Delta\). The result is
\[
Z=\sum_{i=1}^H b_i\lambda^{H-i}.
\]
Since \(\lambda=1-Q/D\), it gives
\[
Z\equiv C-QD^{-1}W\pmod{Q^2},\quad
C=\sum b_i,\quad W=\sum b_i(H-i).
\]
First read \(C\) from \(Z\bmod Q\) as the unique bounded integer. Subtract it and divide by \(Q\) in the higher residue ring. Multiplying by \(-D\) reads \(W\bmod Q\); the stated range makes the answer exact. The inversion count is \(W-\binom C2\), because \(W\) counts later positions of either symbol after each 1. The contiguous count of 1s alone does not determine it.

**Higher precision.** Fix \(s\ge0\) and choose \(Q>\max_{0\le j\le s}\binom H{j+1}\). A read modulo \(Q^{s+1}\) gives the moments \(B_j=\sum_i b_i\binom{H-i}{j}\) for \(0\le j\le s\): after subtracting the contributions already recovered, divide by \(Q^j\) and multiply by \((-D)^j\) to read \(B_j\bmod Q\). The bound is the hockey-stick sum \(\sum_{v=0}^{H-1}\binom vj=\binom H{j+1}\). For fixed \(s\) the raw bit cost remains \(O_s(\log H)\) by taking the macro parameters in the linked construction logarithmic in \(H\). This is the binomial-basis jet of the endpoint evaluation at slope one: the first residue reads the histogram, and the next digit reads the first order-dependent statistic.

**Limit.** Two words with the same these moments cannot be distinguished by this endpoint read and the same starting receipt. For example \(1001\) and \(0110\) have identical zeroth and first moments, so the \(Q^2\) lift need not separate order. Additional symbolic information or an endpoint of higher precision would be needed.
