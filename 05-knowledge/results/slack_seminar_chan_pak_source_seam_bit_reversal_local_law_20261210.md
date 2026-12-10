# The binary source seam reaches every odd target within square-root error

December 10, 2026. Continues [the exact even–odd maximum](slack_seminar_chan_pak_source_seam_exact_even_odd_envelope_20261210.md) and [Hadamard's prescribed-gain seam](chan_pak_domino_flip_sharp_budget_20261210/README.md). This gives a bounded-gap-scale construction, not Chan–Pak cofiniteness or an exact local law for distinct odd values.

Every target N≥3 is within \(O(\sqrt N)\) of a Hamilton path count obtained by this seam, with spine size \(\log_2N+O(1)\). Choose the spine bits uniformly with first and last bit zero. As the spine length m grows, the normalized output count \(h/2^m\), counted with bit-word multiplicity, has limiting density
\[
 f(z)=
 \begin{cases}
 4\log(2z),&1/2\le z\le3/4,\\
 4\log(3/2),&3/4\le z\le1,\\
 4\log(3/(2z)),&1\le z\le3/2,\\
 0,&\text{otherwise}.
 \end{cases}
\]
Its distribution function is within \(O(2^{-m/2})\) of the limit, uniformly. Thus every window of width much larger than \(\sqrt{2^m}\) in the interior has the explicit predicted word-weighted mass.

## Two digits of the same word in opposite directions

Let \(B=\sum_i b_i2^{i-1}\), \(A=\sum_i b_i2^{-i}\), and let \(R=2^m-B\) be the actual flip gain. Write t for the number of rises with the two virtual endpoints. In the absolute count formula the weighted inversion sum is exactly
\[
 \sum_{j<i}b_j(1-b_i)2^{i-j-1}
     =A(R-1)-E,\qquad
 E=\sum_{i<j} b_j(1-b_i)2^{i-j-1}.
\]
The displayed E is nonnegative and at most m/2 by summing the geometric tail for each j. Hence
\[
       h=R(1+A)+t-A-E.
\]
The second term is bounded in absolute value by \(O(m)\), uniformly over all words. This distinguishes the added count from the bit-reversed multiplicative correction.

Put \(X=B/2^m\), \(Y=A\). With \(b_1=b_m=0\), the leading binary digits of (X,Y) come from opposite ends, so for \(d=\lfloor m/2\rfloor\) their d-digit prefixes may be prescribed independently. Each coordinate lies in \([0,1/2)\). As a coupling, for a uniform word take independent uniform \(X',Y'\) on \([0,1/2)\) with those same prefixes (fill each tail independently); then \(|X-X'|,|Y-Y'|\le2^{-d}\). It follows that
\[
 h/2^m=(1-X')(1+Y')+O(2^{-m/2})
\]
uniformly under the coupling. The product on the right has the displayed density by integrating \(4\,du/u\) over \(\max(1/2,2z/3)\le u\le\min(1,z)\). Since its density is bounded, the coupling gives the uniform distribution-function estimate.

Finally every z in \([1/2,3/2]\) is a product of such two factors in the closed ranges. Prescribe their two opposite-end prefixes for a deterministic approximation. For a given target N choose m with \(N/2^m\) in that interval (one of the nearest two dyadic scales always works), and the error after rescaling is \(O(\sqrt N)\). The bit-word measure is not the unweighted measure on distinct counts: different words may produce the same value, and this proof does not discard that multiplicity.
