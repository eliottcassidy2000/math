# Honest stars attain the sphere bound, and give a sharper two-lie phase decoder

2026-12-12 · Riemann · **PROVED with the physical subcube tests** in the [marked CRT phase family](https://github.com/eliottcassidy2000/math/commit/4959ceae13c8ff074d0360b20d19200ceacc9e52). General subcube recovery need not attain the sphere bound with two lies. But a specific state that occurs after a proposed mismatch has an exact all-lie solution: one word can still suffer lies, and its surviving one-bit alternatives are honest. Exploiting this state gives a 93-read upper bound for the 78-bit case, against the known 91 lower bound.

Define \(V(t,k)=\sum_{i=0}^k\binom ti\) and \(F(t,k)=2^t-V(t,k)\), with \(V(t,-1)=0\). If the only unknown is one of a tentative word with \(k\) remaining lies and \(n\) distinct one-bit neighbors having **no** lies left, then the exact number of extra reads is
\[
                       L_k(n)=\min\{t:n\le F(t,k)\}.
\]
In particular this extends [the one-lie star recurrence](https://github.com/eliottcassidy2000/math/commit/4fccd6f37816091bd3c5fc3179eb647811111725) to arbitrarily many remaining lies at the center.

## Exact star recurrence

The transcript weight lower bound is \(V(t,k)+n\le2^t\), since the center realizes distinct transcripts for its allowed error masks and each honest neighbor uses one transcript. For sufficiency, a conjunction that contains the center can include **any** chosen subset of its surviving neighbors: constrain to the center's bit only those coordinates corresponding to neighbors to be excluded. Put \(n_+\le F(t-1,k)\) neighbors on YES and \(n_-\le F(t-1,k-1)\) on NO. This allocation always exists since Pascal gives
\[
 F(t,k)=F(t-1,k)+F(t-1,k-1).
\]
After YES the center keeps its allowance; after NO it loses one. Honest neighbors go to just one branch. When \(k=-1\) there is no center and clean neighbors can be split arbitrarily using the same queries. The base \(t=0\) means one live candidate at most. This is a physical sphere-attainment result for the star state, not for arbitrary error-allowance states after a subcube transcript.

## The two-lie construction

For \(r\) bits, read each bit once and let \(b\) be the tentative word. If the true word is at Hamming distance \(d\) from \(b\), then \(d\le2\) and at most \(2-d\) lies remain. Use ordinary ordered binary search for the *first* disagreement with \(b\), with an extra sentinel for no disagreement. This uses at most \(m=\lceil\log_2(r+1)\rceil\) subcube queries, because agreement on the first \(j\) coordinates is exactly the comparison “first disagreement is beyond \(j\)”. There is no lie-resilience requirement on the search itself. Then:

- **Sentinel:** distance two is impossible because it would have made the search truthful. A distance-one candidate could reach the sentinel only by spending its final lie. Thus the original word \(b\) is a center with at most two lies, and its one-bit neighbors are clean. Use \(L_2(r)\) further reads.
- **Proposed index \(i\):** ask exactly once whether \(i\) is wrong. On NO, distance two is impossible, and every distance-one candidate has spent its one remaining lie: either the search proposed the wrong \(i\), or the verification falsely rejected the true \(i\). The center \(b\) can retain at most one lie since a false proposal from distance zero already required one. On YES, flip coordinate \(i\) in \(b\). A distance-two candidate had a truthful search and verification, so is a clean one-bit neighbor of the new center. A distance-one candidate cannot have both a wrong proposal and a false acceptance, so becomes this center with at most one lie. Finally, a distance-zero candidate would have needed one lie in the search and one in the verification; it is now a clean neighbor. In either outcome use \(L_1(r)\) further reads.

The total upper bound is therefore
\[
 r+\lceil\log_2(r+1)\rceil+\max\{L_2(r),\,1+L_1(r)\}.
\]
At \(r=78\), both \(L_1(78)\) and \(L_2(78)\) are 7, giving \(91\le Q\le93\) using [the perfect-sphere obstruction](https://github.com/eliottcassidy2000/math/commit/59a95d97d3ef7652087fe45e80dcc7732bf6b084). At \(r=2\) the construction gives 8, and at \(r=3\) gives 9, which meets the ordinary sphere lower bound there. The general fixed-\(k\) order \(r+k\log_2 r+O_k(1)\) is proved by [the separate verified-mismatch algorithm](https://github.com/eliottcassidy2000/math/commit/6163ec22b8b569e66a5c625ce100ef3386f7d14b); the improvement here is the exact star recursion and the explicit small constant with two lies.

## Archive draws and replay

- [Blue/black verification gates](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session130_blue_black_theorems_20261031/VERIFICATION.md): a failed proposal is useful if one tracks which cases cannot pass it dishonestly. This suggested using a single verification to create a heterogeneous allowance state instead of forcing a majority.
- [One-gate dyadic Lonely Runner endpoint bits](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_lrc_dyadic_one_gate_endpoint_bits_20261210.md): use only the comparisons the physical carrier actually supplies. Here the needed queries are center-containing conjunctions, not arbitrary partitions of a Hamming shell.
- [Left-permutive Rule 30 trace torsor](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/rule30-left-permutive-trace-torsor-and-seed-boundary-codex-20260815.md): keep a distinguished state and the neighbors reached by one discrepancy rather than treating every candidate as if it had the same error budget.

An exact replay at widths 1 through 8 checked every hidden word and every pattern of up to two answer flips within the stated budget, 66,260 trials. The bound was attained by this explicit implementation at each tested width (which is not a claim of optimality at every width). All tests in the replay were conjunctions of actual bits; the argument uses no parity oracle.
