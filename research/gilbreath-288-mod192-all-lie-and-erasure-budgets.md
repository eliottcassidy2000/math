# Five alternating bands: exact adaptive 3e+3+s reads

On the [288-gap mod-192 fixture](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md), the four named cuts reduce guard membership to five ordered bands, good/bad/good/bad/good. A read is one threshold comparison on the recipient position of the sole spare modular unit. Count repeated reads, allow e undetected arbitrary wrong replies and s detected erasures. The exact budgets are
```
adaptive:           3e + 3 + s
fixed nonadaptive:  4(2e + 1 + s).
```
Only the adaptive statement needs a new strategy. It uses solely the same four physical read sites. If repetitions are forbidden, even one lie or one erasure is impossible for the full raw fixture: two actual neighboring placements at a pass/fail boundary give identical values at every site except the boundary's unique cut.

## Strategy with any number of lies

Put a=e+1. A candidate's remaining counter starts at a and decreases by one each time the observed (nonerased) reply contradicts its honest answer; discard it at zero. Map an out-of-alphabet nonerased reply to either bit.

Initially group the two left bands together, leave the middle singleton by itself, and group the two right bands together. The two candidates in each outer group have equal remaining counters, L and R respectively; write M for the middle counter. While all three counters are positive, read the inner cut isolating the outer group with the **larger remaining counter** (choose either if tied). Each reply decreases either that outer counter alone, or the other outer counter and M together. In particular each query decreases exactly one outer counter. Call the second outcome a double decrement.

Stop this stage when any counter reaches zero. Let q be the queries spent and S the sum of remaining counters over individual candidates (outer groups count twice). From any state one can finish in at most S−1 more queries: if both verdicts are still present, put a cut between two viable candidates of opposite verdict; either answer reduces some positive counter. Once only one candidate can be alive, or all live candidates have the same verdict, stop.

- If M hits zero, there were a double decrements, so q≥a and S=4a−2q. Thus q+S≤3a.
- If an outer counter hits zero with M still positive, the exhausted side was decremented a times and the other d times. There were b double decrements, so q=a+d, S=2(a−d)+(a−b), and q+S=4a−d−b. Throughout this stage the absolute difference between the two outer decrement counts is at most b+1: a single decrement goes to the side with fewer decrements and cannot increase the difference beyond one; a double decrement raises the difference by at most one. Consequently a−d≤b+1, giving q+S≤3a+1.

Thus the complete procedure takes at most 3a queries. With s erasures, retry the erased comparison; only s extra reads are needed.

## Matching lower bounds

Among any five alternating representative positions, every first cut leaves three consecutive representatives on some answer side. Give that answer honestly and restrict to those three, with no lies spent. On an alternating triple, follow the middle representative's honest replies until one of the two genuine cuts has been read a times. This must happen before termination. If the other cut has been read b≤a−1 times, the middle and the remaining outer representative have incurred zero and b mismatches. Their shared history still needs 2e+1−b reads: until then, feeds on their distinguishing cut can split the additional discrepancies between the two allowances e and e−b, so both remain consistent; all other reads can be answered honestly under both. Including the a+b prefix reads, the triple costs 3e+2. The first read on the five raises this to 3e+3. An adversary can start by erasing s reads, adding s to that lower bound.

For a fixed bank, each adjacent good/bad pair can be distinguished by exactly its own one of the four cuts. Each must be used at least 2e+s+1 times or erasure of up to s distinctions leaves two transcripts at remaining distance at most 2e. Repeating each cut 2e+s+1 times and majority-decoding after erasures attains the lower bound.

## Scope

This is about the local ordered-label observer, not a Cramér gap bound or an infinite Gilbreath proof. The adaptive result uses the *order* of the possible placements; independently repeating each marked witness cut throws that structure away. The known single checksum is a different allowed query, not a fifth named-label read.

## Band identification has the same optimum

The proof also gives full band identification, not just guard membership. In the finishing rule, whenever two distinct candidates remain, choose the cut between them regardless of their verdicts. Each answer still reduces at least one live counter, so the same S−1 bound now ensures one candidate remains. The membership lower bound also applies to identification. This extends the [independent one-lie equality](https://github.com/eliottcassidy2000/math/blob/88f0b5e007089db30c4c57a4b6ef979393b4e7a1/research/ramanujan_gilbreath_alternating_guard_lie_localization.md) on this five-band fixture to arbitrary e and s, without claiming equality at other band counts.
