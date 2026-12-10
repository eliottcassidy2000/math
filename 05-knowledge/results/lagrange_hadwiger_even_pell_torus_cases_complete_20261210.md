# Hadwiger–Nelson torus: the last even Pell exceptions are all repaired

For **every even \(m=2k+2\ge8\)**, there is an injective all-axial triangular-torus placement retaining exactly
\[
                    2k^2+4=\frac{(m-2)^2}{2}+4
\]
unit diagonals. This beats the balanced maximum by two. The [earlier construction](hadwiger_even_unbalanced_torus_beats_balanced_20261210.md) established the result except at the even Pell values \(k^2-3b^2=1\). This note repairs every such value by allowing the two closing steps to occur separately inside the words. The resulting count is optimal within the previously isolated three-direction, three-orbit model, but no unrestricted optimum or chromatic lower bound is claimed.

## Only a small difference strip can cause a Pell collision

Use \(u=(1+i b\sqrt3)/k,\ v=\bar u,\ w=-1\). Write \(+\), \(-\), \(0\) for these directions. Each word has \(k\) copies each of \(+,-\) and two \(0\)'s, in any order, and is closed. Encode a position in integer coordinates \((s,t)\) as \((s+i b\sqrt3\,t)/k\); the steps are respectively \((1,1),(1,-1),(-k,0)\). Rotate the second word by \(60^\circ\). A common vector of the two difference sets now requires
\[
 s=b(t-2t'),\qquad s'=b(2t-t').
\]
The real width of either walk is at most \(2k\): a forward subword can rise at most by its \(2k\) positive-real increments or fall at most by its two \(-k\) increments. Since \(2k<4b\) for the Pell parameters at hand, a common vector must satisfy
\[
 s=ab,\quad s'=a'b,\quad |a|,|a'|\le3,\qquad
 t=(2a'-a)/3,\quad t'=(a'-2a)/3 ,
\]
so \(|t|,|t'|\le3\). Call the set of nonzero \((a,t)\) in this strip the *profile* of a word. One simple first word with empty profile works against **every** simple second word of the same multiplicities. When the first profile is not empty, the exact collision test is whether some \((a,t)\) in it maps to \(((3t+a)/2,(t-a)/2)\) in the second profile. Including both signs makes this test also detect equal vertex sums.

## A single template for all even Pell \(k\ge362\)

Use the following template, with run lengths stated for \(k=362\):
\[
  +^{49}-^3+^{70}-^{99}+^{109}\,0\,
  +^{85}-^{161}\,0\, -^{21}+^{49}-^{78}.
\]
For a general \(k\), replace each **cumulative** length \(c\) of plus runs, and independently each cumulative length of minus runs, by \(\lfloor kc/362\rfloor\); a new run is the difference of consecutive rounded cumulatives. Keep the two single \(0\)'s at the indicated places. The template closes and every run stays positive for the range used here.

Scale coordinates of the resulting word by \(362/k\), so the two \(0\) steps always shift \(x\) by \(-362\). For each short-step segment the ideal endpoints (using the unrounded template) differ from the actual endpoints in each coordinate by less than \(2\cdot362/k\). The even Pell values after \(k=362\) start at \(k=5042\), so for them the error is less than \(0.15\); for \(362\) it is zero. Also
\[
 0\le 362b/k-209<0.001
\]
throughout this range: \(b/k=\sqrt{(1-1/k^2)/3}\) is increasing, equals \(209/362\) at the first value, and is bounded above by \(1/\sqrt3\).

Here is a finite rational interval certificate. In the ideal scaled coordinates a short-step segment is described by its \(x\)-interval and height line \(px+q\). The stage increases at a \(0\):
\[
\begin{array}{c|r|r|r|r|c}
i&l_i&r_i&p_i&q_i&\mathrm{stage}\\\hline
0&0&49&1&0&0\\
1&49&52&-1&98&0\\
2&52&122&1&-6&0\\
3&122&221&-1&238&0\\
4&221&330&1&-204&0\\
5&-32&53&1&158&1\\
6&53&214&-1&264&1\\
7&-148&-127&-1&-98&2\\
8&-127&-78&1&156&2\\
9&-78&0&-1&0&2
\end{array}
\]
Put \(\epsilon=154/1000\) and take \(a\ge0\) by changing the sign of the comparison if needed. For a pair \(i,j\), intersect the \(i\)-interval expanded by \(\epsilon\) with the \(j\)-interval expanded by \(\epsilon\) and shifted right by \(209a\). Every possible comparison lies in this intersection, since \(0.15+3(0.001)<\epsilon\). Over the intersection test the ideal height difference
\[
                       (p_i-p_j)x+q_i-q_j+209a p_j .
\]
Its value differs from the actual height difference by less than \(0.603\): each intercept costs at most \(0.30\), and the shifted argument costs at most \(0.003\). When \(a=0\), omit equal-stage pairs (within a stage \(x\) strictly increases), and omit pair \(\{0,9\}\) (their actual intervals touch only at the common initial/final vertex). The exhaustive endpoint check is:
\[
\begin{array}{c|r|l}
 a & \text{nonempty test intervals} & \text{minimum absolute ideal difference}\\\hline
0&12&25.692\\
1&16&4.692\\
2&2&15.692\\
3&0&\text{none}
\end{array}
\]
To replay, take the maximum of the two left endpoints and the minimum of the two right endpoints; discard empty intersections. On each remaining interval evaluate the displayed affine function at both endpoints, taking zero if the signs straddle zero and otherwise the smaller absolute value. All entries use integer arithmetic in thousandths. The minimum even after the \(0.603\) deduction is greater than \(3\). The scaled height of any putative strip difference has magnitude at most \(3\cdot362/k\le3\). Hence the word is simple and has empty profile. Pair it with the simple grouped word \(+^k-^k00\).

## The remaining finite parameter

For \((k,b)=(26,15)\) take
\[
\begin{aligned}
 A&=+^{15}-^7+\,0\, -^5+\,0\, -^7+^9-^7,\\
 B&=+^{14}\,0\, -^{12}+^8\,0\, -+^4-^{13}.
\end{aligned}
\]
The profiles, listing the values of \(t\) by nonnegative \(a\) and then adjoining the simultaneous negatives, are
\[
\begin{array}{c|c|c}
a&A&B\\\hline
0&\{-2,2\}&\{-2,2\}\\
1&\{1,3\}&\{-3,-1,1,3\}\\
2&\{2\}&\{2\}\\
3&\{3\}&\varnothing
\end{array}
\]
For an integer replay, start at \((0,0)\), append the position **before** each of the 54 steps, and add \((1,1),(1,-1),(-26,0)\) respectively; the 54 positions in each list are distinct. For every ordered pair subtract the recorded positions, divide the first component by 15 if possible, and retain the nonzero pairs with both components at most 3 in absolute value. These give the table. In its first column of profiles, the only nonnegative representatives whose transformed first component is at most 3 in absolute value are \((0,2)\mapsto(3,1)\), \((0,-2)\mapsto(-3,-1)\), and \((1,1)\mapsto(2,0)\). None belong to the second profile. Both finite words therefore give an injective vertex sum.

The Pell solutions are generated by \(k+b\sqrt3=(2+\sqrt3)^h\); the even \(k\)'s begin \(2,26,362,5042,\ldots\). The value \(2\) is outside \(m\ge8\). The earlier non-Pell and odd-Pell arguments therefore complete the coverage. In all cases \(u,v,w\) occupy different \(60^\circ\) orbits and after rotation only equal types match, so the retained count is exactly \(k^2+k^2+4\).

The useful transfer from cyclic voltage work is to test the difference *support* rather than a single grouped parametrization. Moving the two closing steps apart creates a template whose differences miss the entire dangerous strip, not just the few signatures produced by one particular second walk.
