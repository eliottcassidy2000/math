# How far an independent arc correction can move a perfect midpoint

**FINITE-EXACT over infinite families.** Take any of the 120 marked five-vertex squares, or any increasing physical gain-two square on **any** nine-vertex tournament. Choose any one of its original vertices as a fixed root. Append arbitrarily many new vertices in forward order, each beaten by every earlier vertex except that the arc to the root can be chosen independently. If both original gains remain two on every side of their square, its absolute lower Hamiltonian path count stays exactly where it started. In particular toggling an appended root arc cannot produce a third independent gain of two, even at unbounded order.

If just one side of a nine-site square is retained, three scalar inverse problems survive at \(E_{61}\). In any of those, an exact hit would force every appended contact reversal to change the lower endpoint by at least **1,530,706,713,540,146,179**. A sharp square-root-scale criterion explains the size of this isolation.

## Deciding all lengths of the fixed-root extension

Use the [fixed-root transfer](../chanpak_shared29_midpoint_20261129/ROOTED.md). Write \((h,e,u,g)\) for the ordinary Hamilton count, the number ending at the root, the number of ordered two-path covers whose second path starts there (the first can be empty), and the count after root deletion. The chronological bits of the root arcs are read from least significant to most significant in the integer \(x\). Final zeros leave the height unchanged. With \(p=x\bmod 2\), the exact readout is
\[
 H(x)=h-ep+ux-gQ(x),\qquad
 Q(x)=A_1+\sum_{j\ge1}2^{j-1}A_j,\qquad
 A_j=\operatorname{popcount}(x\mathbin{\&}(x\gg j)).
\]
At a single appended bit \(b\), the state becomes \((h+b(u-e),bg,2u-bg,g)\). Each required height difference therefore imposes an equation \(a x-bQ(x)=c_p\) with integer parameters from the seed registers and desired gain. Two independent equations determine \(x\) for each parity. If \(a\) and \(a-b\) have the same strict sign, then \(0\le Q(x)\le x\) bounds the possible addresses by \(|c_p|/\min(|a|,|a-b|)\).

**PROVED.** Suppose the constraints have rank one in \((x,Q)\), with nonzero coefficient \(b\) and dyadic slope \(a/b\in[0,1]\). For any prescribed gain the possible lower endpoint counts over *all* common words form a computable finite union of individual integers and rays \(A+B2^k\), \(k\ge0\). After finitely many exceptions the successful words come from finitely many patterns with only one run of equal bits allowed to change length.

To prove this let \(n\) be the bit length, \(r\) the integer obtained by reversing the \(n\) bits, and \(R\) the number of one-runs. The [autocorrelation inequality](../chanpak_shared29_midpoint_20261129/HIGH-HALF.md) gives \(0<xr/2^n-Q(x)\le 3R/4\). As \(x\ge2^{n-1}\), the displacement \(t=r-2^n a/b\) satisfies \(|t|\le2|c_p/b|+3R/2\). Write the slope with denominator \(2^s\) in lowest terms. For \(n\ge s\), the integer \(r\) is a dyadic prefix plus \(t\). Its bits consist of at most \(s\) high bits, a constant middle run, and at most \(\operatorname{bitlength}(|t|)\) low bits. This follows directly from carrying or borrowing, with the same run-count bound when the two end regions overlap. Thus \(R\le s+2+\operatorname{bitlength}(|t|)\), giving an effective bound on \(|t|\) independent of \(n\). For sufficiently large \(n\), fixing \(t\) leaves just the constant middle run available to lengthen. After one or more zero bits the state is affine in two to the power of that length. The same holds for a run of ones, since after the first one \(e=g\) and each subsequent one doubles \(u-g\). The fixed contexts on both sides act linearly. All requested readouts are affine in that one power of two. The gain condition is either automatic, impossible, or selects a single length. This proves the assertion and supplies a finite inverse. [Implementation](target_words.py)

The [five-site pentagon table](../hyperelliptic_kernel_catalan_20261129/WEDGES.md) gives 600 rooted squares. Of their three-equation systems, 260 have rank two. Among the other 340, only 50 have slopes in the permissible closed interval. They require \(x-Q(x)=p\). The only nonzero solutions are \(2^n-1\): in the sum for \(x-Q\), a set bit at site \(j\) contributes \(2^j-\operatorname{rev}_j(x\bmod2^j)-b_{j-1}\), with \(b_{-1}=0\). The first one contributes at least one and any skipped lower bit makes a subsequent contribution positive. On the 50 surviving rooted squares these words have the original lower count one. The other 550 allow only address zero.

Keep only one of the four edges. Across the resulting 2,400 rooted incidences, allow any word and record the smaller *final* count at every surviving physical flip of magnitude two. The sets in the table are exact. The initial edge is always oriented in the direction of increasing count. A minus sign in the first column means that extension reverses the direction in which the count increases.

| Final signed gain | Isolated smaller counts | Remaining smaller counts, \(k\ge0\) |
|---|---|---|
| \(+2\) | 1, 3, 9, 13, 29 | \(-1+12\cdot2^k,\ 29+66\cdot2^k\) |
| \(-2\) | 9, 13, 15, 17, 25, 27, 43, 49, 79, 117 | \(21+198\cdot2^k,\ 21+330\cdot2^k\) |

The only nonconstant slopes inside the unit interval are 1 and 1/2. The table follows by the all-length inverse above using exact subset-endpoint counts at the five-vertex seeds. Thus among **all** \(E_p=2^{p-1}(2^p-1)\), \(p\ge2\), precisely \(E_3=28\) occurs as a midpoint here. To see the upper exclusion, the ray of multiples of a power of two with fixed odd part 3 cannot give \(2^p-1\) for \(p\ge3\). The other midpoint rays are 2 modulo 4 for \(k\ge1\). Their initial terms and the isolated entries settle the small cases.

## Every nine-site square and the three surviving single edges

The [nine-vertex census](CUBE.md) gives 76 representatives of square incidences over the canonical lower tournaments; these need not be inequivalent marked squares. Reconstruct the four literal orientations and include all nine root choices per row. Of the resulting 684 systems, 522 have rank two. Among the other 162 only 32 have slope in the unit interval, all of them with the same \(x-Q(x)=p\) equation as above. The all-length inverse gives precisely the original lower count for every one of the 684. This proves the square obstruction in the opening paragraph. [76 input rows](cube_search_receipt.txt) · [All nine-site decisions](target_nine.py)

For an individual edge and both target orderings, put \(H_i(x)=t_i\), taking \(t_i=E_{61}\pm1\). At each parity this gives two linear equations for \(x,Q(x)\). The integer inverse from the [1701-fork study](../chanpak_1755_schoenfeld_torsion_20261129/ROOTS.md) yields 9,123 inconsistencies of sign, integrality or parity, 945 impossible singular systems (including the necessary parity-congruence sieve), and 869 integer candidates rejected by the actual word evaluation. The seven remaining parity incidences reduce to the following exact alternatives for the lower endpoint. The other endpoint then exceeds it by two.

| Lower state \((h,e,u,g)\) | Allowed parity of \(x\) |
|---|---|
| \((175,15,209,15)\) | Both |
| \((921,43,1005,43)\) | Both |
| \((1431,80,4166,313)\) | Even |

The two additional incidences in the computer output are the states \((175,0,418,15)\) at both parities, which come from appending a zero first to the first row. For the three remaining charts the single scalar equation \(H(x)=E_{61}-1\) remains **OPEN**. Across the 76 nine-site square representatives, every other rooted edge and parity is ruled out. Root choices and fixed-root continuations are common to both endpoints; arbitrary nonuniform exterior attachments are outside this theorem.

## The sharp square-root test for a third correction

**PROVED.** Fix a seed with \(0\le e\le g\) and \(u>g>0\). Let \(T=2^{p-1}\) and \(E_p=2T^2-T\). Allow a common address to vary with \(p\) and toggle any one address bit. Among sequences of placements with \(H(x)=E_p+O(T)\), the sharp asymptotic lower bound for the magnitude of the bit change, divided by \(T\), is
\[
 \kappa=\inf_{j\in\mathbf Z}\,\min_{(u-g)2^j\le z\le u2^j}
                 \left|z-\frac{g}{z}\right|.
\]
Every such sequence has limit inferior at least \(\kappa\), and there is a sequence attaining the limit. In particular a correction of size \(o(T)\) somewhere in this \(O(T)\) band exists exactly when some dyadic rescaling of \([u-g,u]\) contains \(\sqrt g\). The proof even gives a bounded correction in the latter case. Placing that correction at an exact absolute midpoint requires additional information.

At site \(i\), put \(s=2^i\), let \(v\in[0,s-1]\) be the reversal of the lower \(i\) bits, and let \(y\) be the higher suffix. Reversing a zero to one produces signed change
\[
 d=us-e[i=0]-g\{v+(v\bmod2)+y+(y\bmod2)\}.
\]
This follows by differencing the quadratic autocorrelation expression. At the start of the bit the split count is \(us-gv\). At the start of the suffix it is \(2(us-gv)-g b_i\), and the current height is \(O(s)\). The suffix thus gives
\[
 H(x)=2(us-gv)y+O(s+y+1).
\]
Constants depend only on the seed. The bounds \(0\le Q(y)\le y\) prove the estimate for both settings. In seeking bounded \(|d|/T\), the first formula gives \(y=(us-gv)/g+O(T)\). If \(s/T\to\infty\), then \(y\gg s\) in the sense \(y\ge c s\), and the height divided by \(T^2\) is unbounded. If \(s/T\to0\), then \(y=O(T)\) and the normalized height tends to zero. Therefore \(s/T=2^j\) stays in a compact subinterval of the positive reals. On a subsequence fix \(j\) and let \(z=(us-gv)/T\) converge. The height yields \(y/T\to1/z\) and the difference gives \(d/T\to z-g/z\).

Conversely, for any \(z\) in the displayed interval choose \(v\) nearest \((us-zT)/g\), clamped to \([0,s-1]\), and take \(y\) nearest \(T/z\). Reverse \(v\) on \(i\) digits to realize the prefix and set the gate to zero. These choices give \(H(x)=E_p+O(T)\) and \(d=(z-g/z)T+O(1)\). Only finitely many intervals compete at the minimum, since \(z-g/z\) diverges at both ends. This proves sharpness. Under a single fixed-root continuation step the two child intervals, rescaled by one half, are \([u-g,u-g/2]\) and \([u-g/2,u]\). Thus a surviving near-target interval can be narrowed by choosing its bit from the location of \(\sqrt g\).

**Explicit integer separation.** All three surviving charts above have \(u>2g\) and miss the square-root test. At the exact height \(L=E_{61}-1\), before the suffix the current height lies between \(h\) and \(h+2us\). This uses \(x-Q(x)\ge x\bmod2\) and the bound \(e\le g\), also valid at the start of a suffix. The suffix has effective upper slope at most \(2us\) and lower slope at least \(2(u-g)s-2g>0\). Therefore
\[
 Y_- =\max(0,\lceil(L-h-2us)/(2us)\rceil)\le y\le
 Y_+=\lfloor(L-h)/(2(u-g)s-2g)\rfloor .
\]
Inserting these bounds into the signed difference confines it to
\[
 (u-g)s-e[i=0]-g(Y_++1)\ \le d\le\ us-gY_- .
\]
For either setting of the bit these bounds apply to the same unsigned change. For \(i>\operatorname{bitlength}(L)\) the suffix vanishes, and the lower bound grows thereafter. The exact minima of the resulting lower bounds on \(|d|\) are given below. They are certified separations conditional on exact placement, with no assertion that an exact placement exists.

| Lower height of seed | Uniform lower bound on \(\lvert d\rvert\) | Bit index giving this bound |
|---:|---:|---:|
| 175 | 1,530,706,713,540,146,179 | 54 |
| 921 | 2,068,584,766,890,266,925 | 53 |
| 1431 | 3,413,062,598,830,930,843 | 52 |

To reproduce both censuses run `python3 -B target_words.py` and `python3 -B target_nine.py` in this directory.
