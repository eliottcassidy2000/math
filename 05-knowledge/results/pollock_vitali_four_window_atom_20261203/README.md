# Vitali-style Pollock patches and a literal four-vertex reversal

**Finite result.** Every positive integer through **252,134,696,079,777,734,452,665,765,243** is a sum of at most seven positive octahedral numbers. This extends the [previous contiguous seven-term certificate](../pollock_graph_cancellation_and_billion_seed_20261203/) at \(4{,}796{,}639{,}237{,}271{,}682{,}143\). It does not change the separate [analytic tail](../pollock_quaternion_rotation_cutoff_20261203/) above \(\exp(8{,}926{,}520)\).

**Tournament result.** A single complete reversal of a balanced four-vertex subtournament realizes every four-port equal-moment octahedral trade. Its gap factors as \(4ab\). It preserves the total number of directed triangles of the ambient tournament, not necessarily the labelled triangle incidence at each pair.

## 1. Cover only the holes, retaining their alignment

Put \(O(a)=(2a^3+a)/3\), \(g(a)=O(a)-O(a-1)=2a(a-1)+1\). Each large summand \(O(a)\) translates a residual interval \([0,L]\) into another interval. For budget four on the residual, the translated window is not solid: its holes are the translate of the common set \(E\). Rather than demanding a fresh representation at every height, retain the addresses of these holes across neighboring windows. This is a finite covering argument inspired by the Vitali discussion, not an invocation of a measure-theoretic covering theorem. The [old Vitali continuation atlas](../strong_atom_continuation_vitali_20261026/) warns that two separately summarized responses do not preserve their joint alignment. Here the same lesson is exact: two windows' hole counts give no information about whether the *same height* is missing in both.

[Layer replay](layer.cpp) verifies the four-term coverage through \(L=4{,}000{,}000{,}000\) by bitset convolution, starting from the two-term layer. Exactly 46,431 heights are missing and the largest is \(C=65{,}285{,}683\). The ordered decimal hole list (one value per line, with final newline) has SHA-256
\[
\texttt{559eb5cc4b570002475793c110ef0a0fc9d31316c6d140d660bfccd512c16beb}.
\]
The lists from separate runs at \(10^9,\ 2\cdot10^9,\ 4\cdot10^9\) coincide. The argument needs only the last finite run, not any claim that the list has stabilized forever.

For \(N>10^9\), take the largest \(a\) with \(O(a)\le N\) and set \(r=N-O(a)\). If \(r\notin E\), the window already gives a five-term witness (provided \(r\le L\)). Otherwise the alternative windows \(O(a-j)\), \(j=1,2,3\), require the residuals
\[
 r+O(a)-O(a-j).
\]
Take \(A\) to be the largest index with \(g(A+1)-1\le L\) and \(g(A)+C\le L\). For \(a\le A\) the ordinary residual fits in \([0,L]\), and the first alternate always fits when \(r\in E\). If \(g(a)>C\), that first alternate exceeds the largest hole and succeeds. For the remaining low values of \(a\), [cover.cpp](cover.cpp) scans just \(r\in E\), \(r<g(a+1)\), \(O(a)+r>10^9\), and checks the subsequent residuals. Of 210,798,508 such cases, 210,777,655 need the first alternate, 20,851 the second, and only two the third. The two full four-choice examples are:

| target | ordinary residual | first alternate | second alternate | third alternate |
|---:|---:|---:|---:|---:|
| 1,363,409,645 | 1,043,816 | 4,262,001 | 7,475,114 | 10,683,159 |
| 2,305,016,613 | 582,957 | 5,152,222 | 9,715,443 | 14,272,624 |

Only the last column lies outside the four-term holes in each row. Thus even a three-window selection rule genuinely fails, though these targets do have five-term witnesses.

The earlier one-billion five- and six-term census had only 180 five-term misses (all at most 11,579) and 12 six-term misses (all at most 309). Those censuses supply the initial end of this concatenation. The new four-window lift proves five-term coverage above \(10^9\) through \(L_5\), so the old 180 are the only five-term holes in the entire enlarged range. Apply two further lifts with hole caps 11,579 and 309. Their first backward step already clears the whole hole cap at the lowest new index, so they do not need the three-branch audit. The exact inclusive endpoints are:
\[
\begin{array}{r|r|r}
\text{budget}&A& O(A+1)-1\\\hline
5&44355&58178948194795\\
6&5393465&104595398020115210285\\
7&7231714803&252134696079777734452665765243 .
\end{array}
\]
The first two rows retain their stated small hole sets. The third covers every height from zero. None of these lifts repeats at cost zero, so they do not by themselves extend the range to infinity.

Replay (about a gigabyte of bitset memory for the first run, with runtime depending on cores):

    g++ -O3 -march=native -fopenmp layer.cpp -o layer
    ./layer o 4000000000 4 > holes.txt
    g++ -O3 cover.cpp -o cover
    ./cover holes.txt

## 2. A degree-calibrated Vitali atom with a genuine tournament

The [March 13 Vitali atom](https://github.com/eliottcassidy2000/math/commit/cc94fcbb3a9f9cdeca9809ae6aa76fcc704f6217) reverses an entire induced four-vertex board and tests a strong labelled incidence guard. For a Pollock construction there is a different guard to preserve: the ambient triangle total. Choose the marked four-vertex board with internal scores \((1,1,2,2)\). Reversing its six arcs changes the four total outdegrees by \((1,1,-1,-1)\) and leaves every unmarked score unchanged. To calibrate arbitrary prescribed marked scores above the internal ones, add a sufficiently large odd cyclic tournament as the unmarked block. Each marked vertex beats a chosen number of its vertices, independently. Arrange each mark to have both an in-edge and an out-edge to the cyclic block; then the ambient tournament is strong before and after the reversal.

The triangle count of a tournament is \(\binom n3-\sum_i\binom{d_i}2\). Thus the reversal preserves the global triangle total exactly when the sum of squares of the four marked scores stays fixed. Write initial increments at \(x_1,x_2\) and initial decrements at \(y_1+1,y_2+1\). The guard becomes \(x_1+x_2=y_1+y_2\). Every such trade has coordinates
\[
(x_1,x_2,y_1,y_2)=(t,t-a-b,t-a,t-b)
\]
for some signed integers \(a,b\). Its octahedral sum of marked scores changes by
\[
 2\bigl(y_1y_2-x_1x_2\bigr)\cdot2=4ab.
\]
Indeed the linear terms in the increment \(O(u+1)-O(u)=2u(u+1)+1\) cancel under the guard. Conversely every such parameter choice with \(t\) sufficiently large is realized by the strong tournament construction. For example \(t=5,a=b=1\) exchanges \(O(5)+O(3)+O(5)+O(5)=274\) with \(O(6)+O(4)+O(4)+O(4)=278\), at the same ambient triangle count 70. Three additional octahedral summands, if desired, can be held fixed. See [atom.js](atom.js) for an actual adjacency-level check.

This gives a genuine tournament carrier for the prior four-index moment rectangle: it explains which cubic correction survives loss of the labels on the four scores. It does not preserve the older per-pair Vitali guard, and the sum counts **marked scores**, not the tournament's Hamiltonian paths. There is also a simple necessary limitation: \(O(u)\equiv u\pmod4\), so holding the index sum fixed locks the octahedral total modulo four. To cover an absolute target, one still needs an independently chosen anchor or a move that changes that index sum. The finite patch argument above does not rely on any such unproved transfer.
