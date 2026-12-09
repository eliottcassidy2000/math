# The triangular probe boundary is optimal within the three-tap model

For the uniform [simplex probe codes](slack_seminar_sparse_simplex_probe_codes_all_fields_20261209.md), the three-tap encoder multiplies by \(1+X+Y\). Among **all** choices of \(r\) input sites in the integer lattice, its least output overhead is exactly
\[
 \left\lceil\frac{1+\sqrt{1+8r}}2\right\rceil.
\]
Thus the triangle with a partial next diagonal is optimal for this geometric encoder. This does not constrain other three-sparse encoders; the [shortened Hamming witnesses](slack_seminar_three_sparse_shortened_hamming_8_20261209/README.md) can do better by leaving the planar convolution model.

## The two Ferrers compressions

For \(S\subset\mathbb Z^2\) finite and \(T=\{(0,0),(1,0),(0,1)\}\), the output sites are \(S+T\); each appears with a nonzero coefficient for some input. Compress each horizontal row to an interval starting at zero, preserving its cardinality \(l_i\). In row \(i\), the original output contains \(S_i\cup(S_i+1)\) and the incoming row \(S_{i-1}\), so has size at least
\[
 \max(l_i+\mathbf1_{l_i>0},\,l_{i-1}).
\]
This bound is exact for the compressed intervals. Thus horizontal compression does not increase the output size. The same applies vertically. After the first compression column heights are nonincreasing in the horizontal coordinate, so the second compression produces a Ferrers downset and does not increase the output.

## The boundary bound for the downset

Write its positive row lengths as \(l_0\ge\cdots\ge l_{t-1}>0\), and put \(l_t=0\). Let \(b=|S+T|-|S|\). The exact compressed expansion formula gives
\[
 b=1+\sum_{i=1}^{t}\max(1,l_{i-1}-l_i).
\]
The first row contributes 1; the final row \(i=t\) has positive difference \(l_{t-1}\), so the same summand convention works there. For each \(j\),
\[
 l_j=\sum_{i=j+1}^{t}(l_{i-1}-l_i)
 \le b-1-\sum_{i=1}^{j}\max(1,l_{i-1}-l_i)
 \le b-1-j.
\]
Hence \(r\le b(b-1)/2\). The full triangular rows plus a contiguous prefix of the next diagonal attain the resulting bound, as counted in the simplex construction.

This is a literal Ferrers extremal law: if one only knows the count of output sites in a fixed local three-tap rule, the triangular boundary determines what is possible. The smaller logarithmic overhead of algebraic Hamming probes is a genuinely different geometry, not a better packing in the same plane.
