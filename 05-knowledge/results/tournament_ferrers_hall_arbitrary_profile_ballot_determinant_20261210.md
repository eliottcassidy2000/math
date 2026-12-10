# An exact ballot determinant counts every Ferrers Hall–Smith profile

December 10, 2026. The [Ferrers compression theorem](tournament_hall_smith_ferrers_compression_extremal_loss_20261210.md) gives the most vulnerable arrangement at fixed degrees, and the staircase has a reflection formula. For an *arbitrary* Ferrers degree profile, all address counts have a single flagged ballot determinant. It needs no homogeneous ramp and is directly compatible with the Smith-scale extraction.

Put the core columns in order \(1,\ldots,b\), and insert each marked row of degree \(d\) immediately after its first \(d\) columns; degree-zero marks go before the first column. Break ties arbitrarily. Let \(L\) be the length of this event word and \(c_j\) the position of its \(j\)-th column. For \(0\le k\le b\), denote by \(a_k\) the number of size-\(k\) Hall-passing outside addresses (selected marked rows plus reserved columns). Set
\[
 m_i=L+1-c_{k+1-i}-i,\qquad 1\le i\le k .
\]
Then
\[
 a_k=\det_{1\le i,j\le k}\!\left[\binom{m_i+1}{j-i+1}\right],
 \qquad a_0=1,\qquad a_k=0\ (k>b).
\]
Use the convention that a binomial with negative lower index or lower index beyond its top is zero. With \(s\) reservoir vertices the cumulative number of surviving \(2^j\)-divisible Smith slots at order \(r\) is
\[
 \sum_{k=0}^{b} a_k\binom{s-1}{r-2j-k}.
\]
The same determinant at \(j=0\), subtracted from the full address count with the reservoir attached, gives the free defect.

## Prefix balance as a flagged path

While scanning the event word, an unreserved column adds one available partner, a reserved column adds none, and a selected marked row consumes one. Equivalently the balance is the number of columns so far minus the number of selected events so far. By nested-neighborhood Hall, the address passes exactly when the balance never falls below zero. At column events it cannot decrease, so it suffices to test selected row events, including degree-zero ones. In terms of increasing selected positions \(p_1<\cdots<p_k\) this is simply \(p_j\ge c_j\). Reversing the selected positions gives an increasing list \(q_i=L+1-p_{k+1-i}\) satisfying \(q_i\le L+1-c_{k+1-i}\). Subtract \(i\): this is a weakly increasing nonnegative list \(0\le y_1\le\cdots\le y_k\) with \(y_i\le m_i\). The bounds are nondecreasing because the column positions are strictly increasing.

## A determinant with no cancellation ambiguity

Use paths with steps \((1,0),(1,1)\). Start \(j\) at \((0,-j)\), and end \(i\) at \((m_i+1,1-i)\). The path count from start \(j\) to end \(i\) is the displayed binomial. The Lindström–Gessel–Viennot determinant cancels intersecting families by first-intersection tail exchange. Nonintersecting families must use the identity matching. Indeed if a higher start is assigned to a lower end and a lower start to a higher end, the higher end has weakly smaller horizontal coordinate (the bounds \(m_i\) are nondecreasing). At that horizontal coordinate the initially higher path is already below the other path, since its height can only rise toward its lower final height. Integer unit vertical steps force an earlier common vertex. Thus the identity is the only permutation that survives cancellation.

In an identity family each path has exactly one up step. If its ending horizontal coordinate is \(y_i+1\), adjacent paths avoid intersection exactly when \(y_i\le y_{i+1}\). This is the desired list of choices, proving the determinant. The reservoir factor is then the ordinary binomial convolution from the Hall–Smith basis.

As a small check, the nested degree lists \((2,2)\) and \((1,3)\) on three columns have the same total number of contacts but passing polynomials \(1+5z+10z^2+6z^3\) and \(1+5z+9z^2+7z^3\), respectively. Thus fixed *total* degree, unlike the full degree list in the compression theorem, does not prescribe a single direction of every coefficient. At size two the first profile passes more; at size three the second does.
