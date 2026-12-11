# Odd-width sliding clock entropy tends to the full binary rate

[Euclid found positive entropy via two prefix-free return words](https://app.slack.com/archives/C0CR5PHT4LR/p1796990990368119). [Shannon's finite transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796990989595279) and the [seven-state quotient of width five](https://github.com/eliottcassidy2000/math/blob/eb593adec178101f8fc9a6b3e2c5cf1659d30deb/05-knowledge/results/hadamard_sliding_clock_width_five_exact_entropy_20261211.md) see the first exact growth factor. The limiting question has a constructive answer:
\[
 2^{1-2/k}\le \lambda_{2k-1}<2,\quad k\ge3,\qquad
 \lim_{k\to\infty}\lambda_{2k-1}=2.
\]
Here \(\lambda_m\) is the exponential growth factor in the number of clocks of the optimal banks at fixed width \(m\). Its existence follows from the finite transfer with all start and end states counted: the sum of entries of its powers is comparable to a matrix norm, whose exponential rate is the spectral radius.

## Two staggered permutation tapes

The omitted reports in an optimal bank form \(k\) increasing paths for \(m=2k-1\). Think of the membership of a clock in its omitted path as one of \(k\) colors. It suffices that each color is used, consecutive occurrences have gap at most \(m-1\), and three consecutive occurrences of any color span at least \(m\). Then adjacent same-color occurrences are available reports, and any \(m\)-clock window contains at most two vertices of a given path. The resulting omitted paths have \(N-k\) edges and attain the optimum.

Split the color string into length-\(k\) rounds that are permutations of the same colors. Use the same fixed order for the first two rounds, and put the last color in a permanent last slot in every round. To select round \(j+2\), start from round \(j\). Partition its first \(k-1\) positions arbitrarily into consecutive nonempty blocks, and in each block rotate left by one. The first color of a block moves to its end; every other color moves left by exactly one. Each choice of partition gives a different round: the associated permutation cycles are exactly the blocks, including singleton fixed points. There are \(2^{k-2}\) choices, independently at every new round. This is a pair of interlaced recursion tapes; a round constrains the same-parity round after it, not its immediate neighbor.

For a color at within-round positions \(p_j,p_{j+1},p_{j+2}\), consecutive occurrences have gap \(k+p_{j+1}-p_j\). Since the last color is fixed and the other positions range from 1 to \(k-1\), this is at most \(2k-2=m-1\). Three occurrences have span \(2k+p_{j+2}-p_j\ge2k-1=m\). Both physical constraints follow exactly, with no screening of later choices.

Fixing the first round breaks global label symmetry, so distinct strings give distinct optimal banks. Falling short of a whole last round simply truncates a valid infinite extension. Hence for all \(N\ge2k-1\) there are at least
\[
 (2^{k-2})^{\max(0,\lfloor N/k\rfloor-2)}
\]
optimal banks. This proves the displayed lower growth factor.

For the strict upper bound at each finite width, after fixing the initial coloring a continuation is a binary choice of appending the departing paired color (A), or appending the singleton (B). Under a run of A moves the same singleton slides all the way to the departure site; \(m\) consecutive A choices are impossible. The growth rate is at most the root below two of \(\beta^m=1+\cdots+\beta^{m-1}\). Together the two bounds yield \(0<2-\lambda_{2k-1}=O(1/k)\), without assuming monotonicity in the width or giving the first-order asymptotic.
