# How far an independent arc correction can move a perfect midpoint

**FINITE-EXACT over infinite families.** Take any of the 120 marked five-vertex squares, or any increasing physical gain-two square on **any** nine- or ten-vertex tournament. Choose any one of its original vertices as a fixed root. Append arbitrarily many new vertices in forward order, each beaten by every earlier vertex except that the arc to the root can be chosen independently. If both original gains remain two on every side of their square, its absolute lower Hamiltonian path count stays exactly where it started. In particular toggling an appended root arc cannot produce a third independent gain of two, even at unbounded order.

If just one side of a nine- or ten-site square is retained, three scalar inverse problems survive at \(E_{61}\). In any of those, an exact hit would force every appended contact reversal to change the lower endpoint by at least **1,530,706,713,540,146,179**. A sharp square-root-scale criterion explains the size of this isolation.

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

For an explicit 28 crossing, use pentagon word 32 with square directions in zero-based slots 7 and 8. Turn slot 7 on and point vertex 3. The resulting two endpoints on slot 8 have registers \((13,2,18,3)\) and \((15,3,15,3)\). One new vertex beating only the root changes these to 29 and 27 paths. The marked old arc is unchanged as an unordered pair, and the gain reverses direction.

## Every nine-site square and the three surviving single edges

The [nine-vertex census](CUBE.md) gives 76 representatives of square incidences over the canonical lower tournaments; these need not be inequivalent marked squares. Reconstruct the four literal orientations and include all nine root choices per row. Of the resulting 684 systems, 522 have rank two. Among the other 162 only 32 have slope in the unit interval, all of them with the same \(x-Q(x)=p\) equation as above. The all-length inverse gives precisely the original lower count for every one of the 684. This proves the square obstruction in the opening paragraph. [76 input rows](cube_search_receipt.txt) · [All nine-site decisions](target_nine.py)

For an individual edge and both target orderings, put \(H_i(x)=t_i\), taking \(t_i=E_{61}\pm1\). At each parity this gives two linear equations for \(x,Q(x)\). The integer inverse from the [1701-fork study](../chanpak_1755_schoenfeld_torsion_20261129/ROOTS.md) yields 9,123 inconsistencies of sign, integrality or parity, 945 impossible singular systems (including the necessary parity-congruence sieve), and 869 integer candidates rejected by the actual word evaluation. The seven remaining parity incidences reduce to the following exact alternatives for the lower endpoint. The other endpoint then exceeds it by two.

| Lower state \((h,e,u,g)\) | Allowed parity of \(x\) |
|---|---|
| \((175,15,209,15)\) | Both |
| \((921,43,1005,43)\) | Both |
| \((1431,80,4166,313)\) | Even |

The two additional incidences in the computer output are the states \((175,0,418,15)\) at both parities, which come from appending a zero first to the first row. For the three remaining charts the single scalar equation \(H(x)=E_{61}-1\) remains **OPEN**. Across the 76 nine-site square representatives, every other rooted edge and parity is ruled out. Root choices and fixed-root continuations are common to both endpoints; arbitrary nonuniform exterior attachments are outside this theorem.

**One arbitrary contact before the infinite word.** The exhaustive [one-vertex extension](CUBE.md) gives 272 ten-site squares retaining the gains of their nine-site parents. Apply the same inverse at each of the 2,720 choices of root, including the new vertex. Every admissible continuation still leaves the ten-site lower height fixed. For an individual edge, the target inverse leaves 19 singular parity incidences, and every one is among the same three scalar charts above, possibly after one or two forced initial zero bits. This does allow a free first contact to move the starting count from 1 to 11 in the six inherited cases. It also rules out undoing the square-root obstruction by freely choosing that first contact while keeping the old square. Precision about this intermediate requirement matters.

**All ten-site squares.** The [full order-ten search](CUBE.md) supplies 250 square incidences before removing repetitions under isomorphism. For all 2,500 corresponding rootings the fixed-root transfer leaves the lower count fixed whenever the square survives. On individual edges there are 34,444 integer rejections, 3,003 singular rejections, 2,540 actual word rejections, and 13 surviving parity incidences. The surviving incidences again reduce to exactly the same three scalar problems. Run `python3 -B target_nine.py --order-ten cube_search_ten_receipt.txt` for this extension.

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
Constants depend only on the seed. The bounds \(0\le Q(y)\le y\) prove the estimate for both settings. For bounded \(|d|/T\), the first formula gives \(y=(us-gv)/g+O(T)\). If \(s/T\to\infty\), then \(y\ge c s\) for some constant \(c>0\), and the height divided by \(T^2\) is unbounded. If \(s/T\to0\), then \(y=O(T)\) and the normalized height tends to zero. Therefore \(s/T=2^j\) stays in a compact subinterval of the positive reals. On a subsequence fix \(j\) and let \(z=(us-gv)/T\) converge. The height yields \(y/T\to1/z\) and the difference gives \(d/T\to z-g/z\).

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


For the ten-site extension, run the compiled program described in [the cube census](CUBE.md) with `--words`, saving its output, then pass that output file to `python3 -B target_nine.py --ten-lifts PATH`.

## Recovering a temporarily broken square at an exact target

**FINITE-EXACT with unbounded final word length.** Start with any upward gain-two square at order nine or ten. Attach one vertex with *any* contact row. Its attachment can destroy either old gain. Choose any root, including the new vertex, and append any fixed-root word. The two old directions cannot now form an affine square with signed independent gains of absolute value two and a side of midpoint \(E_{61}\). This includes every choice of upward or downward orientation for each old direction in the final square.

The four register states on the four free-contact extensions are quadratics in that contact row. In each path or pair of paths, at most two of the directed steps involve the new vertex. This is also true with the root prescribed or deleted. The exact degree-two interpolation therefore needs only the values at zero, the singletons, and the pairs. [Earlier interpolation lemma](../chanpak_1755_schoenfeld_torsion_20261129/ROOTS.md)

For each candidate row and root let \(M=n!\), where \(n\le11\) is the order after that attachment. All four registers are at most \(M\). For the split register concatenate the two paths: the specified root occurs first on the second path, so its position recovers the cut. Subtracting the base state from the three other states gives linear equations in \(x,Q(x)\). Their coefficients have absolute value at most \(M\) and the right-hand sides at most \(2M+4\), allowing either address parity. If two coefficient pairs are independent, Cramer's rule gives \(x\le 2M(2M+4)\). Consequently every final height is at most \(M(1+2M(2M+4))<E_{61}-3\).

For any remaining chart and any \(a,b\in\{-2,2\}\), the final corner differences relative to the base are \((0,a,b,a+b)\). The possible side midpoints relative to that corner are \(a/2,b/2,a+b/2,b+a/2\), with exactly two distinct values. Thus specifying a side at \(E_{61}\) fixes every target height. Apply the same two linear unknowns inverse and check every remaining integer candidate by reading its actual binary word.

| Old order | Free-row and root placements | Unconditionally too small by rank two | Integer, parity, or sign rejected | Actual word rejected | Singular equations inconsistent |
|---|---:|---:|---:|---:|---:|
| Nine | 389,120 | 366,791 | 163,824 | 2,432 | 191,008 |
| Ten | 2,816,000 | 2,708,835 | 469,213 | 4,627 | 1,240,800 |

The three decision columns count 16 configurations per remaining placement, allowing two parities, four sign choices, and two distinct placements of the midpoint. There are no unresolved cases in this square inverse. The three scalar single-edge exceptions above arise when only one old direction is demanded. [Contact interpolation](target_recovery.cpp) · [Exact target inverse](target_nine.py)

~~~
c++ -std=c++17 -O3 target_recovery.cpp -o /tmp/target-recovery
/tmp/target-recovery < cube_search_receipt.txt > /tmp/nine-recovery-states
python3 -B target_nine.py --free-states /tmp/nine-recovery-states
/tmp/target-recovery < cube_search_ten_receipt.txt > /tmp/ten-recovery-states
python3 -B target_nine.py --free-states /tmp/ten-recovery-states
~~~

The inverse also has a finite symbolic form at other target values. In systems with rank two the gain equations alone select at most one address for each parity. Among ranks zero and one, imposing the compatibility of the three signed gain equations, without prescribing any absolute target, leaves no flat system. All physically admissible rank-one slopes in the closed unit interval are 1 at order nine (1,664 configuration incidences) or 1 and 0 at order ten (5,248 and 24). All other consistent slopes have the finite magnitude bound above. By the dyadic slope theorem, the possible lower counts of all recovered squares throughout these free-contact and fixed-root families thus form a computable finite union of integers and dyadic rays.

## A third appended contact is impossible at every midpoint, even after one unrestricted contact

**PROVED from the finite register table.** Choose any physical increasing gain-two square at order nine or ten. Allow one free vertex with arbitrary contacts, choose any root of the enlarged tournament, and append any fixed-root word. The two original arc directions and a third arc to any vertex of the fixed-root word never form a cube with signed independent gains of absolute value two. This result permits the old two directions to fail at intermediate stages. It covers every order in this grammar and every absolute midpoint. The third arc in this statement is an appended root contact.

Indeed, at a bit in position \(i\), the zero-to-one gain on corner \(k\) is
\[
 u_k 2^i - e_k[i=0] - g_k Z,\qquad
 Z=v+(v\bmod2)+y+(y\bmod2),
\]
with the same nonnegative even integer \(Z\) at all four corners. For \(i=0\), the four numbers \((u_k-e_k-d)/g_k\) must therefore coincide at a nonnegative even integer for some \(d=\pm2\). No register quadruple in either free-contact census meets this condition.

For \(i>0\), comparing corner \(k\) with the base corner forces
\[
  (u_0g_k-u_kg_0)2^i=d(g_k-g_0).
\]
Any nonzero determinant pins a unique potential scale. Check it is an integer power of two at least two, then test \((u_k2^i-d)/g_k\) at all four corners for equality and nonnegative even parity. Again there are **zero** admissible quadruples. If the determinants all vanish, nonzero \(d\) forces all \(g_k\) equal and hence all \(u_k\) equal. At any common word the four height differences then equal those of \(h_k-e_k(x\bmod2)\). No quadruple in these remaining charts forms a square with gains of absolute value two at either parity. This exhausts the independent third contact without any bound on its position or the word length.

With the compiled program above, the following commands replay the three empty tests.

~~~
/tmp/target-recovery --third < cube_search_receipt.txt
/tmp/target-recovery --third < cube_search_ten_receipt.txt
~~~
