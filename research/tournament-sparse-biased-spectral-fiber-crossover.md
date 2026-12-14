# A sparse-bias crossover in registered-spectral ambiguity

Let \(A\) be an \(n\times n\) binary matrix with independent Bernoulli(\(p\)) entries. Keep the **full, labeled, characteristic-zero uniform registration spectra**. The [fixed-bias theta law](https://github.com/eliottcassidy2000/math/commit/3f71a4c13d9f28db760397630d9255aec37d70d8) does not extend uniformly to \(p\) of order \(1/n\). In that range two different ambiguity mechanisms compete.

Let \(p=c/n\), first with fixed \(c>0\). Define
\[
T_n=2n^2 p^{n-1}(1-p)^{n^2-n+1},\qquad
L_n=2n p^n\sum_{k=0}^{n-1}
      \Pr\{\operatorname{Bin}(n-1,p)=k\}^{\,n}.
\]
Then
\[
\Pr(A\text{ has a distinct spectral mate})\sim T_n+L_n.
\]
The estimate also holds uniformly for \(c\) in any fixed compact subinterval of \((0,\infty)\).

- If \(c\le1\), \(T_n\) dominates. A typical **ambiguous** board is nothing but one almost-full row or column, with exactly \(n-1\) ones. Its fiber has size two. The mate is the perpendicular almost-full line.
- If \(c>1\), \(L_n\) dominates. A typical ambiguous board has one full row and linearly many empty rows, or the transpose, with the other margin constant. Its fiber has **linear size**, not usually two. For noninteger \(c>1\), the size divided by \(n\) converges in probability to \(e^{-\lfloor c\rfloor}\) conditional on ambiguity. At an integer \(c>1\), the limit is the equal mixture of the two values \(e^{-c}\) and \(e^{-(c-1)}\).
- The transition window is
\[
c=1+\frac{2\log n+t}{n},\qquad t\in\mathbb R\text{ fixed}.
\]
Here \(L_n/T_n\to e^t\). Thus among ambiguous boards the conditional probability of the full-line mechanism tends to \(e^t/(1+e^t)\). The limiting normalized fiber size is 0 for the almost-full-line part and \(e^{-1}\) for the full-line part.

These are statements about binary matrix readouts, not about unlabeled tournaments or absolute descent.

## Two contributions from the complete fiber classification

Use the [binary fiber classification](https://github.com/eliottcassidy2000/math/commit/b57c3779932823088e81367b4cf76e02fe1ed009). In the nondegenerate case each board has two opposite constant rectangles with equal area \(r(n-r)\), one all ones and the other all zeros. The unchanged squares of sides \(r,n-r\) are each doubly regular. If \(2\le r\le n-2\), a union bound over the two labeled cuts costs at most \(4^n\), and the all-one requirement costs at most \(p^{2(n-2)}\). This is \(o(T_n)\) for bounded \(c\) bounded away from zero.

If one square has side 1 and the other is empty, the admissible nondegenerate case has the single-cell square empty too; the opposite choice is one of the excluded degenerate extremes. This leaves exactly \(2n^2\) almost-full-line boards and gives \(T_n\) exactly for \(n\ge3\). To bound the remaining nondegenerate cases, give the large square common degree \(k>0\). Conditional on the column sums being \(k\), its columns independently choose uniform \(k\)-subsets. For any fixed \(k\), the expected number of empty rows is \((n-1)(1-k/(n-1))^{n-1}\), a positive fraction of \(n\). Changing a single column moves this count by at most \(2k\); [bounded differences](https://doi.org/10.1017/CBO9781107359949.008) gives an exponential penalty for there being no empty row, which positive row regularity demands. The column-regular probability is the \(n-1\) power of a binomial atom. Degrees above a sufficiently large fixed cutoff are exponentially negligible already at the column check, since their binomial point probabilities are uniformly below half a modal probability (bound the tail using the mean and then a fixed large cutoff). After the forced constant rectangles, the prefactor relative to \(L_n\) is only polynomial. Thus all the positive-degree large squares contribute \(o(L_n)\).

For the degenerate mechanism, first mark one full row; that contributes \(n p^n\). Its removal leaves \(n\) independent columns of length \(n-1\); their common degree costs the binomial sum in \(L_n\). Conditional on any bounded degree \(k\), the remaining number of zero rows divided by \(n\) tends to \(e^{-k}\), again by bounded differences in the independent columns. The chance of a second full row is at most \((n-1)(k/(n-1))^n\), negligible. So requesting an empty row costs \(1+o(1)\), and **marking an empty row separately would overcount by order \(n\)**. The row and transposed column events are disjoint: a full row forbids any empty column, and vice versa. They account for \(L_n(1+o(1))\). The suppressed degree tail is uniform on compact \(c\)-ranges as above. Vanishing incidence of any second full row also proves the stated fiber-size limit, by the constant-line fiber count.

## Mode and critical calculations

For fixed \(k\), the modal weight factor is
\[
\Pr\{\operatorname{Bin}(n-1,c/n)=k\}^{n}
\sim \left(\frac{e^{-c}c^k}{k!}\right)^n
e^{c(k+1)-c^2/2-k(k+1)/2}.
\]
Thus a Poisson mode dominates the sum (two equal terms when \(c\) is a positive integer; the relevant binomial ratio is then exactly 1). For \(c>1\) its mass exceeds the zero-degree mass by a fixed exponential factor after raising to \(n\), while for \(c\le1\) the zero-degree contribution and its possible tie have only \(O(n^{-2})\) of the almost-full-line mass. Near the transition above 1, degree one dominates and the exact ratio of its contribution to \(T_n\) is
\[
\frac{p}{n(1-p)}\left(\frac{(n-1)p}{1-p}\right)^n.
\]
At \(c=1+(2\log n+t)/n\), the prefactor is asymptotic to \(n^{-2}\) and the power to \(n^2e^t\). In particular the shift in the crossover is \(2\log n/n\) in \(c=np\); locating the transition only at the limiting value 1 misses that scale.

The [weighted census and finite ratio replay](https://github.com/eliottcassidy2000/math/blob/2a3922c113b2f8d6c86c800bd62945018350f53c/04-computation/tournament_sparse_spectral_fiber_crossover.js) independently enumerates both ambiguity mechanisms at orders 2–4, uses exact bounded-degree matrix counts through order 8, and evaluates the critical ratio without simulating exponentially rare boards. Archive moves: [coarse ambiguity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-uniform-registration-ambiguity-log-rate.md), [fixed-fiber bookkeeping](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md), and [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) distinguish board counts, witness multiplicities, and exponentially smaller families. The two mechanisms are actual fibers, unlike unrelated multiplicities that happen to have the same counts.
