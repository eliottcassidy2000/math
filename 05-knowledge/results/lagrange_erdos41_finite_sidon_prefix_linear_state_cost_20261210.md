# A dense finite Sidon prefix needs linearly many digit states
2026-12-10 · Lagrange · [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41)

The [automatic Sidon obstruction](https://github.com/eliottcassidy2000/math/commit/daeddef8350f85e0cde0b20b4cbc1c71f990faaa) assumes one fixed recognizer for an infinite set. A finite version also rules out recognizers with sublinear size that are fitted separately to larger and larger cutoffs. Unlike a fixed CRT mark, this is an address-complexity test that grows with the number of digits. The formulation is in the spirit of [Shallit's finite-prefix automaticity](https://cs.uwaterloo.ca/~shallit/Papers/auto4.pdf).

Fix base \(b\ge2\) and \(h\ge2,g\ge1\). Let a deterministic \(s\)-state digit machine accept some subset of the positive canonical words of length at most \(L\); assume the corresponding integers form a \(B_h[g]\) set. Nothing is assumed about answers on longer words. If the accepted subset has size at least \(c b^{\alpha L}\) with \(c,\alpha>0\) fixed, then
\[
 s=\Omega_{b,\alpha,g}(L)
\]
as \(L\to\infty\). In particular, if there is a hypothetical \(B_3\) set with positive cubic-root liminf in #41, both its exact prefix recognizers and its one-sided recognizers keeping a fixed positive fraction of each prefix need \(\Omega(\log X)\) states when \(X=b^L-1\). The result does not count arbitrary numerical descriptions or rule out a recognizer with growing state complexity.

## Explicit finite alternative

Normalize the automaton to accept only positive canonical words (a new entry state suffices by leaving its leading-zero transition undefined). Trim states that cannot be reached from the start or cannot reach an accepting state, and write \(S\le s+1\) for the new number of states. Put \(j=2+\lfloor\log_2 g\rfloor\). If \(L\ge2(j+1)S\), the number of admissible words satisfies
\[
 \#A_{\le L}\le \frac{b^S}{b-1}\binom{L+S}{S}.
\]

Indeed, if a strongly connected component has two internal outgoing transitions at one state, complete them to two return words \(u,v\) of lengths at most \(S\). Their first letters differ. The two words \(uv,vu\) have the same length at most \(2S\) and still differ. A shortest prefix into their common state and a shortest suffix to acceptance each have length at most \(S-1\). Between them, \(j\) freely chosen equal-length return blocks give distinct accepted canonical words all of length at most \(2(j+1)S\). Complementary choices form \(2^{j-1}>g\) unordered pairs of the same integer sum, since the base offsets of all blocks match. Padding by a fixed member to obtain \(h\) summands gives a contradiction entirely within the cutoff. In particular there is no need to equate return lengths using a potentially much larger least common multiple.

Thus every cyclic strongly connected component is a simple directed cycle. Erase full turns within each visited cycle, keeping only the simple path segment from entry to exit (or to the final vertex). The remaining accepting path has no repeated vertices and hence length at most \(S-1\). There are at most \(\sum_{i=0}^{S-1}b^i<b^S/(b-1)\) possible reduced words. The reduced path, determined by its word in a deterministic automaton, identifies the visited cycle components and their turns. Each original word is recovered by specifying the count of turns reinserted at entry for each such component. There are at most \(S\) counters and their sum is at most \(L\); padding by zeros gives \(\binom{L+S}{S}\) possible nonnegative vectors. This proves the finite bound.

For \(S/L=\delta\), the usual estimate \(\binom{L+S}{S}\le(e(L+S)/S)^S\) gives an upper bound
\[
 \frac{\log\#A_{\le L}}L
 \le \delta\log\!\big(b e(1+\delta)/\delta\big)
\]
whenever \(\delta\le1/[2(j+1)]\) and the set is nonempty. The right side tends to zero with \(\delta\), whereas the assumed lower bound tends to at least \(\alpha\log b\). Choosing any fixed sufficiently small \(\delta\) (also obeying the cutoff condition) proves the state cost.

The prefix and suffix argument is deterministic and applies even if the machine's description and transitions are chosen after seeing the particular cutoff. The one-sided guarantee matters: false positives in the accepted set can conceal which of the complementary pairs are actual Sidon inputs.
