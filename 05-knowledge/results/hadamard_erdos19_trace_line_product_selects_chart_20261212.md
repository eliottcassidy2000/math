# The prescribed product selects the trace line before taking logarithms

This follows the seminar's trace-line reading of the Bose–Chowla clock. Let q be an odd prime power, K=F_(q²), and T={x∈K:Tr_(K/F_q)(x)=2}. The q²−1 affine F_q-lines in K not containing zero are exactly the multiplicative translates cT, each once. Moreover their products of points attain K* exactly once. In particular the contact compiler's requirement "offsets sum to one" can select its line directly in the field, without searching for an admissible shift later.

For uniqueness of cT, a scalar preserving its direction lies in F_q*, and preserving trace 2 then makes it 1. Alternatively each direction among q+1 has exactly q−1 parallel nonzero cosets, so the orbit already accounts for all lines. The points of T are the roots of x^q+x−2. Their product is 2, as q is odd. Hence the product of the points on cT is 2c^q. Frobenius c→c^q permutes K*, so a prescribed product u selects c=(u/2)^q. Taking u to be the chosen multiplicative generator g gives the unique trace line whose discrete logs sum to 1 mod q²−1. Every line still has the same ratio-difference rule, since scaling cancels in ratios.

There is a marked-versus-unmarked fixed-point contrast. On the raw trace line, base-field Frobenius fixes the mark 1 (and no other mark under raising to the q-th power). In the sum-one normalization the corresponding mark is c, whereas the multiplicative centroid is g^q=2c: indeed (g^q)^q=g and therefore it is the unique q-th root of the product. The centroid is **not** on the chosen line, since it pulls back to 2 whose trace is 4, not 2. It is nonetheless fixed by the transported Frobenius symmetry, because 2 is in the prime field. In exponents the affine transport is
```
k → p^j k + (1−p^j)q  mod q²−1,
```
where q=p^e: translation to the line adds b=log_g c=q−log_g 2, and p^j fixes log_g 2 modulo the clock. Thus the normalized chart visibly distinguishes the prescribed but unmarked centroid from the physical fixed mark, with field ratio exactly 2. This is a precise target-first selection in the Sidon-chart family, not a selector for arbitrary tournament counts.
