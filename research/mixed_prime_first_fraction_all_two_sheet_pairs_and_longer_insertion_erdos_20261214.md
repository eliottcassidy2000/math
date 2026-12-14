# First fractional collision for every two-sheet bank, and a longer fresh-sheet window

Use the [normalized mixed-prime padding norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). Its unit is \(H=2^{t-1}\prod_{p\in S}p\) for a bank \(S\) of \(t\) sheet primes. Blocks at prime-free index \(b\) contribute independently; after stripping forced binary axes, the contribution of an array in \(s\) remaining axes is \(b/2^s\) times the sum of the sitewise maximum of the incoming-plus-outgoing absolute-prefix costs. Arrays have zero line sums and entries divisible by the prime powers of their high coordinates.

**Two sheets.** For **every** pair of distinct primes \(p<q\), the first fractional normalized cost is \(p+q+\tfrac12\), with a unique signed discrepancy up to global sign. This removes the hypothesis \(q>2p+1\) from the [separated-pair theorem](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md).

**Insertion.** Adding a fresh sheet prime \(r\ge3\) to a nonempty bank with smallest sheet prime \(p\) preserves the oriented normalized spectrum through \(r+J\) for any integer \(0\le J\le p\) with \(J<r/2\). For example with \(p=2\) and \(r\ge5\), the window extends through \(r+2\) rather than \(r+1\). All statements concern minimum padded realizability costs, not the raw discrepancy mass or an extremal result for Erdős #600.

## 1. Divisible zero-sum columns have an even packet count

For two sheets, fix a budget \(K=p+q+1/2<2q\). A block with \(b\ge2\) cannot use a high \(q\) exponent: that would cost at least \(2q\) by slice divisibility. Nor can exponent at least three occur on the \(q\)-axis. All blocks binary on the \(q\)-axis reduce to one-dimensional line costs and are integral.

In the remaining \(b=1\) block the high \(q\) column \(A_2\) has entries divisible by \(q\) and sum zero. Its positive mass is an **integer multiple of \(q\)**, and is at most \(K\), since the balancing columns must cancel it. Thus its positive and negative masses both equal \(q\), making it exactly two nonzero sites \(\pm q\). This is stronger than bounding support size based on entry magnitudes alone. The two sites cannot be at high \(p\)-exponents, because \(p\nmid q\). Orient so \(A_2=(q,-q,0,\dots)\).

If the first column \(A_0\) also stays on the binary \(p\) levels there is no fractional cost. Otherwise it has positive mass at least \(p\), by divisibility and zero sum, and the \(q\)-direction alone costs \(q+\|A_0\|_1/2\). The full cost is a half-integer: each sitewise maximum is congruent modulo 2 to that site's signed entry, and the array sums to zero. Thus no fractional value can precede \(p+q+1/2\).

At that target one must have \(\|A_0\|_1/2=p\). Hence \(A_0=(x,y,z,0,\dots)\), \(|z|=p\), \(x+y=-z\), and \(x,y\) have the same weak sign. In \(A_1=-A_0-A_2\), only the middle \(p\) position can add to the \(q\) direction. The two middle-site differences (columns 0 and 1) are
\[
 |x|+p-|y|=2|x|,\qquad
 q+x+p-(q+|y|)=x+|x|.
\]
The second identity uses \(q>p\), not a separation bound. The exact normalized excess is therefore \((|x|+\max(x,0))/2\). It equals \(1/2\) only for \(x=-1\), making \(y=1-p,z=p\). The resulting footprint is
\[
 \begin{pmatrix}-1&1-q&q\\1-p&p+q-1&-q\\p&-p&0\end{pmatrix}.
\]
All other blocks are absent at this cost. This proves existence, the threshold, and uniqueness.

## 2. The old length-r block trades for a high fresh slice

Under budget \(r+J<3r/2\), the only old prime-free index that disappears when inserting \(r\) is \(b=r\), since \(2r\) is above budget. At \(b=r\) the old shape is just a signed unit checkerboard (the local budget is below 2). A high new \(r\) slice must have \(b=1\) and exponent two. The minimum-support gap from the [fresh-sheet insertion proof](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) shows that it is \(rB\), with \(B\) an ordinary signed unit checkerboard on the binary rectangle of the old axes; otherwise its mass costs at least \(3r/2\). Any old-axis high coordinate is forbidden on a site of magnitude \(r\). There is no new high slice unless the old \(b=r\) block is represented; when there is none, insert the forced binary factor.

With the high slice present, the \(r\) direction alone costs \(r+\|A_0\|_1/2^k\), where \(A_0\) is the first slice and \(k\) is the number of old axes. Its remaining raw budget is at most \(J\le p\). If all old axes of \(A_0\) are binary, it is an integer multiple (including zero) of the unit checkerboard. Its value is exactly the compatible old \(b=1\) block, because no other directions add to the cost. All other prime-free blocks copy unchanged.

The only nonbinary case has \(J=p\) and a high slice on the smallest old sheet \(p\); every other old axis is binary and factors out, since its smallest high cost exceeds \(p\). Decreasing to the two retained axes gives \(A_0=(x,y,z)\) with \(|z|=p\), \(x+y=-z\) and the same weak sign at \(x,y\). To remain at total cost \(r+p\), the extra prefix amount from §1 must vanish, which happens exactly at \(x=0\). Thus \(A_0=(0,\mp p,\pm p)\), the old cost-\(p\) adjacent high-level checkerboard. No additional blocks are allowed in that equality case. Conversely these old configurations transport to those arrays and have exactly the asserted cost. This proves the preserving bijection.

The [marked register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) distinguishes actual collision fibers from mere counts. Here the two mechanisms are explicit: an even divisible packet count keeps the high column rigid for all prime gaps, and the single first-slice prefix mark distinguishes a true \(p\)-cost block from a fraction above it.
