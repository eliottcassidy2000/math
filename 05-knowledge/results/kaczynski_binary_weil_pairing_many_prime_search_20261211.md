# Binary Weil-pairing search with arbitrarily many prime coordinates

Hadamard solved the exact two-prime board. On k prime coordinates let m_i=p_i+1 be the sizes of the projective residue lines, n=max m_i, and B=product m_i. A binary query at a labelled reference asks whether all coordinates differ, equivalently whether the pairing has full order. At nonsquarefree level all lifts in one complete residue fiber give identical binary answers: the target below is the fiber, not an individual lift.

## Near-largest-coordinate adaptive cost

If k>=2, the deterministic worst-case cost is at least n: choose a coordinate of size n and fix another coordinate equal to its value in the algorithm's first query. That first answer is constant. Even granting the remaining fixed coordinates for free, each subsequent query on the size-n axis asks at most one equality, and n−1 are needed in the worst case. At rank one the exact lower bound is n−1.

If min m_i>=k+1, the upper bound is
\[
 n+k+2k\lceil\log_2 k\rceil .
\]
First make at most k+1 diagonal probes, all distinct in each coordinate. The hidden target matches at most one probe per coordinate, so some probe b differs everywhere. Keep b as a known false value in each coordinate. In a main round propose one still-possible candidate in every unresolved coordinate and use b in the others. A full-order answer eliminates all proposed candidates. Otherwise, the candidates that hit form a nonempty unknown subset. Any subpool can be tested by keeping just its proposed candidates and using b elsewhere; split that pool in half recursively. Once all hits are known, resolve those coordinates and eliminate every other proposed candidate. Each round removes at least one candidate in every unresolved coordinate, so there are at most n−1 main rounds. A round with h hits costs at most 2h ceil(log2 k) extra probes (only nodes on paths to hits are split). At most k hits occur over the entire run. A final singleton candidate in a coordinate is inferred without a probe.

Without the size condition, write π=product (1−1/m_i). There is a fixed initial bank of at most ceil((log B+1)/π) references containing a full-order answer for every hidden target: independently uniform reference probes fail at each fixed target with probability (1−π)^s and the union bound gives a covering bank. Replace k+1 by this cost in the proof. No prior factorization is computed by the query model; the axes and labelled references are assumed available.

For Fermat levels F_j with j>=1, every prime factor has doubling order exactly 2^(j+1), so p_i>=2^(j+1)+1, while k<2^j from F_j< (2^(j+1)+1)^(2^j). Thus the short initialization applies even without assuming squarefreeness. The adaptive overhead over the largest coordinate is O(k log k), rather than a sum over all coordinates.

## Fixed-bank bounds

Write T(m_i,m_j) for Hadamard's exact two-coordinate fixed cost. Fixing every other hidden coordinate leaves a two-coordinate board; only references differing from the fixed values in every other coordinate can distinguish it. Every such fixed choice needs at least T usable reference probes. Averaging the usable count over those choices gives
\[
 \#\text{references}\ \ge\
 \max_{i<j}\frac{T(m_i,m_j)}{\prod_{h\ne i,j}(1-1/m_h)} .
\]
There is also a universal probabilistic upper bound. For hidden targets with different-coordinate set S, a random reference distinguishes them with probability exactly
\[
 2\pi\left(1-\prod_{i\in S}\frac{m_i-2}{m_i-1}\right)\ \ge\frac{2\pi}{n-1}.
\]
Indeed each target has full-order probability π and the joint probability counts the coordinates where two values must be avoided instead of one. A union bound over the fewer than B²/2 pairs gives a fixed bank of size at most ceil((n−1)(2 log B+1)/(2π)). These are labelled search guarantees, not factoring algorithms. The gap to the exact two-coordinate fixed formula remains in higher rank.
