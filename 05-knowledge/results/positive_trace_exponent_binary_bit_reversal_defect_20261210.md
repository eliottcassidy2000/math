# Bit reversal controls the defect in the positive determinant exponent
December 10, 2026. The [sharp chart exponent](https://github.com/eliottcassidy2000/math/commit/07da6c9497367dcd1b1d73b4eedb9902f9b81221) obeys \(E(n)=\lfloor n/2\rfloor\lceil n/2\rceil+E(\lfloor n/2\rfloor)\). Its quadratic main term is \(n^2/3\), but the *linear* correction is not a constant coefficient. It is the bit-reversed address of \(n\).

Write \(n=\sum_j b_j2^j\), \(b_j\in\{0,1\}\), and \(v(n)=\sum_j b_j2^{-j-1}\), the van der Corput bit reversal. Then
\[
 \begin{split}
 3\bigl(n^2/3-E(n)\bigr)
 &=\sum_{j:b_j=1}\bigl(\lfloor n/2^{j+1}\rfloor+1\bigr)\\
 &=\sum_j b_j+\sum_{i>j}2^{i-j-1}b_i b_j\\
 &=n\,v(n)+r(n),\qquad 0<r(n)\le\sum_j b_j\quad(n>0).
 \end{split}
\]
In the middle expression the defect is literally a weighted pair sum over the marked bit positions: the orientation is their order, and the weight is a power of two determined by the gap.

To prove the formula, let \(D(n)=n^2-3E(n)\). The recurrence gives \(D(2k)=D(k)\), \(D(2k+1)=D(k)+k+1\). Iterate through the digits. Expanding the floor yields the pair sum, and writing the floor as its argument minus its fractional part gives \(r(n)=\sum_{j:b_j=1}(1-\{n/2^{j+1}\})\).

## Extremes and distribution

For all positive \(n\), \(1\le D(n)\le n\). The first equality holds exactly at powers of two, since each marked bit contributes at least one and any single bit gives one. For the second, sum \(\lfloor n/2^{j+1}\rfloor+1\) across all digit positions up through the highest bit. The floors sum to \(n-\sum b_j\). Subtracting the missing zero-bit positions removes at least their count, and strictly more if any such position exists below the highest bit. Thus equality \(D(n)=n\) holds exactly at \(n=2^k-1\). The two extremal families have exponents \((n^2-1)/3\) and \((n^2-n)/3\), respectively.

If \(n\) is uniform on \(1,\dots,2^k-1\), then \(D(n)/n\) tends to the uniform distribution on \([0,1]\), with Kolmogorov discrepancy \(O(k^2/2^k)\). On each band \(2^h\le n<2^{h+1}\), the lower \(h\) bits range freely, and \(v(n)\) runs over the midpoints of the \(2^h\) equally spaced subintervals. The error \(|D(n)/n-v(n)|\le(h+1)/2^h\) changes any threshold count on that band by at most \(O(h+1)\) relative to a uniform grid. Sum over \(h<k\). Equivalently, the normalized positive-determinant saving \((n^2/3-E(n))/n\) becomes uniform on \([0,1/3]\), even though the exact exponent is deterministic.

This is the address-level correction to the exponent theorem; it does not estimate the leading determinant constant, which also depends on the optimal integral sign pattern.
