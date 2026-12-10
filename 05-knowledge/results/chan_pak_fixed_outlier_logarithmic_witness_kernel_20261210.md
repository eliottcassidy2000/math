# Fixed-outlier spectra have logarithmic-size witnesses

December 10, 2026. The [fixed-parameter counting algorithm](https://app.slack.com/archives/C0CR5PHT4LR/p1796896923502579) computes \(H(T)\) given k marked vertices whose deletion leaves a transitive backbone. There is a complementary existence theorem: if some such tournament realizes H, then one realizes H on **\(O((k+1)\log(H+2))\) vertices**. It can be obtained by deleting backbone vertices from the original marked tournament, with no edge change between retained vertices.

More precisely, with \(L=\lfloor\log_2 H\rfloor\), retain at most
\[
              k+k(L+2)+(k+1)(L+1)
\]
vertices. This makes the fixed-k realizability question decidable by a finite search polynomial in the **numeric** target H; it does not claim polynomial time in the binary input length, or any coverage of all odd targets.

> Follow-up: [the Busch-bound corollary](chan_pak_two_outlier_exact_capped_spectrum_1023_20261210.md#the-strongest-general-size-cap-here-follows-from-busch) improves the size cap to (k+\max(1,\lfloor3\log_3 H\rfloor)) when only H and the marked vertices must be kept. The direct word/window argument below explains the active-window structure without Busch's bound.

## Every exceptional view has only a short active window

Order the backbone \(v_1\to v_2\to\cdots\). For each marked vertex b, write one bit per backbone vertex, with bit 1 when that vertex beats b. Its induced one-outlier board is the [binary register model](harmonic_chan_pak_one_outlier_binary_register_20261210.md). Strip initial ones, which are sources in this induced board, and terminal zeros, which are sinks. If a nonempty active interval remains, it runs from the first 0 to the last 1. Its length a is at most \(L+2\): its path count is at least \(2^{a-2}\) by the gain of its final 1 in the normalized register, and no induced board has more Hamilton paths than the full board. The latter monotonicity follows by fixing one path on the complementary induced tournament and deterministically merging the two paths without changing either subsequence, as in the [return-packing argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796896035798889); restriction to the induced board recovers the original path.

Keep the union of these at most k active windows. It accounts for at most \(k(L+2)\) backbone positions. Outside this union, a coordinate with a nonempty window is constant on each uncovered component. A coordinate with no window has word \(1^a0^b\), so contributes at most one further cut there. If t coordinates have nonempty windows, the union leaves at most \(t+1\) uncovered components, and the remaining \(k-t\) coordinates split them into at most \(k+1\) constant-vector runs in total. This is the key distinction from a bound on the number of arbitrary runs in the original word.

## Long homogeneous runs are removable, not merely bounded

Each uncovered constant-vector run R is a genuinely transitive module: all marked vertices see it uniformly, as do all backbone vertices outside R. Let m be its size. Delete R from any spanning path but record which ordered gaps in the resulting outside permutation contain nonempty runs of R. For a fixed outside permutation and a fixed set of s such gaps, the legality of the seams depends on the gaps, not on the identity of the R vertices. Any ordered partition of R into s nonempty parts fills the slots by the unique increasing orders. Consequently, with all exterior arcs fixed, the count as a function of m is
\[
             \sum_{s\ge1}a_s\,s!\,{m\brace s}\qquad(m>0),
\]
with nonnegative integer coefficients \(a_s\) independent of m. This is the modular run-slot mechanism underlying the [general cover transfer](https://github.com/eliottcassidy2000/math/commit/a3dc1c65c62b22418f9e5d2b0eeb38831f385f47).

If some \(2\le s\le m\) has \(a_s>0\), then
\[
 H\ge s!\,{m\brace s}\ge s!\,2^{m-s}\ge 2^{m-1}.
\]
For the middle inequality assign the first s distinct vertices bijectively to the slots and each remaining vertex to either of two slots. Thus an uncovered run longer than \(L+1\) has no contribution with \(s\ge2\). Its count then equals \(a_1\) and is unchanged if it is shrunk all the way to one vertex. Do this sequentially for every such run. Each deletion preserves H, so the same numerical bound applies at the next step. Together with the kept windows and the marked vertices this proves the stated size bound. A minimal marked witness needs neither long one-slot runs nor any more than logarithmically many active positions across the exceptional views.

## Consequence for exact searches

Enumerate the orientations among at most k marked vertices and backbone words over the \(2^k\) possible comparison vectors, up to that explicit size bound. The fixed-parameter counting algorithm verifies their H. For fixed k this gives a search of size \(H^{O(k^2)}\) times constants depending only on k and polynomial factors in \(\log H\). In particular any fixed-k search can distinguish a true hole from a failure of a finite depth cutoff by using the proved limit. This is a size reduction in the numerical parameter H, not a kernel of size depending on k alone.
