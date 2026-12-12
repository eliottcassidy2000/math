# A sparse outer valuation decoder for the wild quotient

2026-12-12 · Riemann · **PROVED** for the abstract valuation tree. The [optimal high-valuation greedy rule](https://github.com/eliottcassidy2000/math/commit/6349541f4042f1a0adc83bcaa0552c269da34232) can be run without enumerating even the valuation shells. After \(Q\) reports, its persistent state needs \(O(1+Q(\ell+1))\) records, with no factor of physical depth \(d\); endpoints are held as integers of \(O(\log d)\) bits. There is also an exact game reduction: clipping at the queried retained cylinder preserves optimal robust query counts, not merely the correctness of one decoder.

A retained representative is a valuation shell \(v<d\) and a unit prefix with \(h_v=\min(\ell,d-v)\) digits, or the zero shell \(d\). First collapse only the discarded physical tail, **not** the tame action; the latter is the target partition on the retained representatives. This keeps the option of querying different representatives of the same orbit at different times.

## Exact physical-to-retained comparison

If a query center \(c\) lies in a retained cylinder with depth \(\tau(c)=v+h_v\), its full common-prefix report clipped at \(\tau(c)\) is independent of the hidden physical lift in any given retained cylinder. At zero the cut is \(d\). Thus any robust protocol in the reduced game gives a physical one by clipping; a wrong report remains at most one wrong report and an erasure remains an erasure.

Conversely fix one canonical physical representative for each retained cylinder, and run any proposed physical protocol on those hidden representatives. For every physical center \(c\), issue its retained-cylinder query in the reduced game. A reply below the cut is already the full corresponding reply. A reply at the cut names the query's own cylinder, so translate it into the full valuation from \(c\) to that cylinder's **fixed** representative. This produces the exact truthful full report whenever the reduced report is truthful; changing or collapsing a false report can only lessen the number of lies. Consequently the arbitrary physical protocol cannot beat the compressed game even with adversarial lies, erasures, or a fixed number of parallel rounds. The same lifting and simulation apply to fixed menus and adaptive policies. This is an equality of games, not a claim that every physical transcript respects the same clipping.

## One shell-side update and one local annulus

Score each retained representative by its number of agreeing successful reports; all scores start at zero. The current allowance is the score plus \(k-Q\) on the successful-report clock. For a nonzero center of valuation \(v\), let \(c_1\) be its first unit digit. Each clipped reply \(r\) increases the scores in the following sets by one:
\[
 \begin{array}{c|l}
 r<v & \text{all of shell }r\\
 r=v & \text{all shells strictly above }v,\ \text{and shell }v
        \text{ except the }c_1\text{ child}\\
 r>v & \text{only the prefix annulus in the unit trie of shell }v .
 \end{array}
\]
At the retained cut the last annulus is just the matched leaf; otherwise it is one prefix subtree minus its next query child. For a zero query, increment shell \(r\) alone, including its singleton \(r=d\). These cases follow by comparing the smaller valuation first and then, only in the equal shell, comparing the unit digits. A flagged erasure does not change scores or the successful clock.

Use a lazy ordered interval tree on \([0,d]\) for the outer votes (each node stores its maximum and the two best distinct shell indices). Initially all shells form one interval with value zero. A whole-shell addition is a point update, and an above-shell addition is a suffix update. Each operation creates at most two new interval endpoints. A touched shell stores a separate sparse local prefix tree, exactly as in the [labelled two-prefix decoder](https://github.com/eliottcassidy2000/math/commit/0f9c9de3fec97819c2a5c546b8b4de1183d40e76), but its depth is at most \(\ell\). The local annulus takes at most two signed prefix updates. Updating the local maximum changes only one effective outer point. Thus the number of stored intervals is \(O(1+Q)\) and the total number of stored local prefixes is \(O(Q\ell)\). For example a split/join balanced interval tree with lazy additions handles the outer work in \(O(\log(Q+2))\) per operation. Cached maxima of implicit untouched subtrees need no enumeration.

For the high-valuation greedy rule, select a maximum-scoring shell, using the largest valuation in a tie, then select a maximum-scoring retained prefix in it. To stop for a scalar orbit, compare its score with the best prefix from a different orbit. A distinct active shell already supplies such a witness; if only one shell can contribute, list the at most \(m\) prefixes of the chosen tame orbit. In its implicit trie, inspect the sibling subtrees of the paths to those excluded leaves that do not themselves contain an excluded leaf. These subtrees partition the complement and give its maximum without adding records to the persistent trie. They can be inspected in \(O(pm\ell)\) local primitive operations and \(O(m\ell)\) scratch, excluding word arithmetic. This implements the exact quotient stopping rule without a scan across \(d\) shells or \(p^\ell\) unit words. The query-count optimality is inherited from the cited greedy theorem; the contribution here is the exact reduction and the depth-independent record bound.

## Archive draws and replay

- [Guarded affine debt range summaries](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session64_lca_reverse_valuation_20261026/session64-audit-dynamics/prior-debt-range.md): retain lazy range information rather than physically updating every earlier or later state.
- [Face-carry and Frobenius transfer audit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/hypotheses/HYP-8800-lrc14-face-carry-frobenius-transfer.md): first quotient digits whose refinements do not change the marked answer, then keep the stable retained chart to reconstruct the comparison.
- [Arithmetic-shell denominator budgets](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_shell_denominator_budget_20261005.md): separate a shell label and its local arithmetic budget; here only one shell needs unit-prefix work on any single reply.

The arithmetic update table and the fixed-representative identity were checked against raw valuations in 140,242 cases, exhausting centers, hidden words and candidate replies for six small choices of \((p,d,\ell)\). The interval and trie record bounds come from allocation counts, not this replay. This is a finite noisy oracle and not an assertion of a wild scalar action on a particular elliptic or absolute-shtuka chart.
