# Growing extreme streaks retain the critical-cycle entropy

2026-12-12. [Hadamard's rare edge marks](https://app.slack.com/archives/C0CR5PHT4LR/p1797041283524469)
and [Euler's fixed-streak cycle mean](https://app.slack.com/archives/C0CR5PHT4LR/p1797041295052289)
extend to one growing window. The second-order intensity records a
weighted critical subgraph, not just the maximum cycle mean.

Use the fixed tilted quotient walk \(P\), its stationary law \(\pi\),
and the positive Poisson class tails \(\tau_i(b)=\Pr(L_i\ge b)\)
from the [exact Perron-run model](kaczynski_perron_run_hamilton_exact_constant_arbitrary_proportions_20261212.md).
Put \(T_b=\operatorname{diag}(\tau_i(b))\) and
\[
            A_{b,\ell}=\pi^{\mathsf T}T_b(PT_b)^{\ell-1}\mathbf1.
\]
Let cutoff \(b\to\infty\) and length \(\ell\to\infty\) with
\(\ell b=O(\log N)\). If \(N A_{b,\ell}/\bar\mu\to\lambda<\infty\),
the starts of \(\ell\)-run streaks with every length at least \(b\),
read at normalized run index, converge to a Poisson point process
of intensity \(\lambda\) on \([0,1]\). The conclusion holds
uniformly conditional on any realizable exact edge table in a fixed
\(O(\sqrt N)\) window about the mean and on its endpoints. One may
divide the class words into any fixed number of categories, depending
on \(N\), and obtain independent marked processes when their
intensities given by the restricted sums in \(A_{b,\ell}\) converge.

## 1. A growing-window census even on a prescribed edge table

With the endpoints and the exact edge counts fixed, the quotient word
is uniform. It is the law of a chain with rows equal to the exact
outgoing proportions \(P'\), conditioned on its table and endpoint:
each word has the same probability product. The conditioning costs
only a polynomial, uniformly in this central window, by the
[last-exit finite count](https://github.com/eliottcassidy2000/math/commit/726a298825adba229c213b7847b43723106f2da2)
and Stirling. All legal probabilities of \(P'\) are bounded below
by one fixed positive number and \(P'=P+O(N^{-1/2})\).
The period and its classes are unchanged.

In any fixed positive-size normalized position interval, the
empirical counts of **all** legal \(\ell\)-words are \(1+o(1)\)
times the interval length times their stationary probabilities,
uniformly, with probability tending to one on the prescribed table.
Here is a concentration proof suitable for growing \(\ell\).
Split starts by their residues modulo a multiple of the period of
size \(\ell+C\log N+O(1)\). Along a residue the windows are
disjoint and separated by \(C\log N\) transition steps. Geometric
mixing within a periodic class gives a sequential coupling to
independent windows of the same phase, with failure probability
\(O(N^{-A})\) after taking \(C\) large enough. One may discard the
first window in each residue. Hoeffding at absolute relative-to-
sample-size error \(N^{-1/10}\) in each residue costs
\(\exp(-N^{c})\) with \(c>0\). There are only \(N^{o(1)}\)
legal words since \(\ell=o(\log N)\), and each allowed phase word
has probability \(N^{-o(1)}\). Thus this is also a small relative
error for all nonzero frequencies. Average over the phase residues;
any initial or terminal windows cost only \(O(\log N)\) counts,
negligible at this precision. The union and coupling errors can
be made smaller than the inverse polynomial from table conditioning.
Finally \(P'\) and its stationary law may be replaced in these
word probabilities by \(P,\pi\): the product ratio is
\(1+O(\ell/\sqrt N)\), apart from uniform bounded constants.
The number of quotient positions is \(N/\bar\mu+O(\sqrt N)\)
throughout the central table window.

## 2. Marked streaks and disappearing overlaps

Work on one such good quotient word. The unconditioned weight of
a window starting at \(v\) is \(a_v=\prod_{j=0}^{\ell-1}
\tau_{X_{v+j}}(b)\). The preceding census gives the asserted
intensities and their spatial proportions. A fixed factorial
moment marks at most \(O(\ell)\) distinct runs. Expose their
lengths under the appropriate above-\(b\) laws. The total forced
length is \(O(\ell b+\log N)=O(\log N)\) except on probability
\(N^{-A}\) for any fixed \(A\) after increasing the implicit
constant. This follows from the uniformly geometric
Poisson overshoot tails and an exponential moment for their sum.
The remaining class sums have central deviations \(O(\sqrt N)\);
removing \(O(\ell)\) lengths and shifting each target by
\(O(\log N)\) changes the product of local masses by \(1+o(1)\),
uniformly. The original product mass is of order \(N^{-r/2}\),
so the discarded overshoots are negligible as well.
Thus marking any given set of positions has asymptotically its
independent-length weight, uniformly, even conditioning on
the exact class totals.

If two ordered starts are within \(\ell\) positions, the product
calculation for disjoint marks must omit that pair. The omission
is negligible, since on the good word \(\sum_v a_v=O(1)\) and
\(\max_v a_v=N^{-1+o(1)}\). The latter follows because every
legal word has stationary probability \(N^{-o(1)}\) and
\(N A_{b,\ell}=O(1)\). More generally, an actual connected cluster
of overlapping marked windows with successive gaps \(d_i<\ell\)
requires its first window and \(d_i\) additional distinct long
runs per extension. Summing over the \(d_i\)'s costs at most
\((\tau_*/(1-\tau_*))^{k-1}\) for a cluster of \(k\) starts,
where \(\tau_*=\max_i\tau_i(b)\to0\). All factorial-moment terms
with a cluster of size at least two therefore vanish; separated
terms factor into the appropriate powers of the spatial intensities.
This proves the joint Poisson claim on the good words, hence
on the exact table by the high-probability census. Taking the usual
Gaussian tight window on the exact tables also yields the
unconditioned fixed-size statement.

## 3. The pressure of the critical graph

Let \(\gamma=\max_C |C|^{-1}\sum_{i\in C}\log z_i\), with \(C\)
a directed cycle. Assign a destination edge \(i\to j\) the reward
\(\alpha_j=\log z_j-\gamma\). Every cycle now has nonpositive
total reward, so there are vertex potentials \(u_j\) with
\(\alpha_j+u_i-u_j\le0\) on every edge: take \(u_j\) as the largest
reward of a walk ending at \(j\) with arbitrary start (cycles may
be removed). Put \(w_j=e^{z_j}-1\) and define a nonnegative matrix
\(B_*\) by retaining weights \(P_{ij}/w_j\) on the zero reduced
edges and zero elsewhere. Its nontrivial strongly connected
parts are exactly the critical cycle components; the spectral
radius \(\rho_*>0\) is independent of the potential choice.

Since \(\tau_j(b)=z_j^b/(b!w_j)(1+O(1/b))\), conjugating
\(b!e^{-b\gamma}PT_b\) by the diagonal with entries \(e^{bu_i}\)
gives a bounded nonnegative matrix tending to \(B_*\).
The conjugation and first-run factor contribute at most \(O(b)\)
to \(\log A_{b,\ell}+\ell\log(b!)-b\ell\gamma\).
For bounded matrices of fixed dimension with spectral radius
bounded away from zero, the logarithm of the norm of the
\(\ell\)-th power is \(\ell\log\rho+O(\log\ell)\), uniformly:
Schur triangularization bounds the powers by a fixed-degree
polynomial in \(\ell\) times \(\rho^\ell\), and the spectral
radius gives the reverse inequality. For the nonnegative
matrix all-entry sums are equivalent to such a norm.
Consequently if also \(b=o(\ell)\), then
\[
 \frac{\log A_{b,\ell}+\ell\log(b!)-b\ell\gamma}{\ell}
                         \longrightarrow \log\rho_*.
\]
Thus a growing extreme streak reads the spectral entropy of the
maximal-mean cycles, not merely their common weight. This assertion
concerns the exact streak intensity; a nondegenerate Poisson limit
along a given sequence still requires the stated intensity scaling.

## 4. Two adjacent streak lengths, even on the exact table

The Poisson regime has a discrete counterpart, strengthening the
continuous-scale [joint-limit estimate](https://github.com/eliottcassidy2000/math/commit/3ecacb244f5fb905f7bcc69a77fd39e15769c917).
Suppose \(b\to\infty\) with \(b\log b=o(\log N)\), and put
\[
 \Lambda_\ell=N A_{b,\ell}/\bar\mu,\qquad
 d_N=\min\{\ell\ge1:\Lambda_\ell\le1\}.
\]
Then \(d_N\to\infty\) and \(d_Nb=O(\log N)\): conditional survival
of one more run lies between the minimum and maximum class tails,
both with log of order \(-b\log b\). Also
\(\Lambda_{\ell+1}\le\tau_*\Lambda_\ell\), with
\(\tau_*=\max_i\tau_i(b)\to0\). The longest streak belongs with
high probability to one of the two deterministic neighboring pairs:
\[
 \begin{cases}
 \{d_N-1,d_N\}, & \Lambda_{d_N}\ge\sqrt{\tau_*},\\
 \{d_N-2,d_N-1\}, & \Lambda_{d_N}<\sqrt{\tau_*}.
 \end{cases}
\]
These assertions are uniform on the exact central edge tables of
part 1. On any subsequence with \(\Lambda_\ell\to\lambda\in(0,\infty)\),
the probability that the longest streak is less than \(\ell\)
tends to \(e^{-\lambda}\).

To justify the thresholds that diverge rather than staying
bounded, the same first and second factorial-moment comparison
in part 2 gives expectation \((1+o(1))\Lambda_\ell\), and
variance \(o(\Lambda_\ell^2)\) if \(\Lambda_\ell\to\infty\).
The omitted close disjoint pairs have weight only
\(O(\ell N^{-1+o(1)}\Lambda_\ell^2)\), using
\(\max_v a_v\le N^{-1+o(1)}\Lambda_\ell\).
The total overlapping weight is \(O(\Lambda_\ell\tau_*)\).
This works at all the crossing levels since
\(\ell b=O(\log N)\), so the local likelihood comparison is
uniform. Small intensities exclude any mark by the first moment.
If \(\Lambda_{d_N}\ge\sqrt{\tau_*}\), the level below has mean
at least \(1/\sqrt{\tau_*}\) and the level above has mean at
most \(\tau_*\). In the other case \(d_N\) itself has
vanishing mean while the level \(d_N-2\) has mean greater
than \(1/\tau_*\). The displayed localization follows.
