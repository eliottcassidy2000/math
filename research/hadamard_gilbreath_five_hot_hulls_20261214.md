# Five hot gaps: geometry of sharp survivors

Use the [sparse hot-quota model and its canonical search](https://github.com/eliottcassidy2000/math/blob/5e701b0065ba15aa941be643e3864193dca92290/04-computation/gilbreath_sparse_hot_quotas_and_essential_primes_20261214.js). A word of normalized gaps has letters 0 through 6 and is hot at letters 4, 5, 6. Depth is word length minus one. Bad means the top absolute difference is at least 2; admissible means the partial-sum offsets omit a residue at each prime. One can use partial sums of g+1 instead of 2(g+1) at all odd primes. At 2 the physical offsets always omit a residue.

**Result.** With a quota of five hot gaps the first binary depth is 38. There are ten fully admissible bad words at depth 36, six at depth 37, and none at depth 38. The ten at depth 36 have hot hull diameters 13, 18, 19, 20 and 31, each twice. At depth 37 only 18, 19 and 20 remain. In particular a bad cell at *any* depth at least 36, with the same cap and quota, cannot have all its hot sites in a run of 13 raw gaps. At depth at least 37 it cannot have them in a run of 18. At depth at least 38 any bad cap-six cone contains at least six hot gaps in one contiguous depth-38 ancestor. This is a statement about admissible finite words, not the prime-3 edge or Gilbreath's conjecture.

## Verification

Feed the pinned code's `run` primes 3 through 31 and parameters D=36, H=6, K=5, node limit 8,000,000, hit limit 10,000. It visits 2,079,488 nodes and returns exactly these ten candidates. Adding prime 37 leaves all ten. No larger prime can matter at width 37, since there are at most 38 offset slots.

```
2123213123131321312321054345012321016
6101232105434501232131231313213123212
1012021012232212340134343210123210542
1012021012232216120134343210123210542
1012021012232212520134343210123210542
2232152322123122321523221231010540105
5010450101321223251232213212232512322
2450123210123434310432122322101202101
2450123210123434310216122322101202101
2450123210123434310252122322101202101
```

Every bad child has a bad parent: the absolute difference of two binary parents is binary. Every subword of an admissible word is admissible, because its offsets are a translate of a subset. The search gives both directions of extension, with a unique owner (the left parent whenever both parents are bad); through the initial seed widths it needs no parent restriction. Once depth 36 is reached we may drop the search machinery: every survivor has used all five hot digits, so append or prepend only 0,1,2,3. Recompute the absolute fold and offset sets in full. Exactly these six children survive and their apex is 2 in each case.

```
01012021012232212340134343210123210542
01012021012232216120134343210123210542
01012021012232212520134343210123210542
24501232101234343104321223221012021010
24501232101234343102161223221012021010
24501232101234343102521223221012021010
```

One more extension gives no survivor. The only extra prime to check on these extensions would need to be at most 40, so checking through 37 suffices. The depth-37 words certify sharpness. The hull claims follow by tracing a bad parent repeatedly back to the specified depth, then using the literal site sets; the ancestor already contains five hot sites so nothing is lost outside that window under the quota.

There is also a distinct wheel-only result. The smaller wheel {3,5,7,11,13,17,23} has 18, 6, 2, 0 bad candidates at depths 36 to 39 (2,090,310 visited nodes), giving binary depth 39 for that wheel. Thus extending the four-hot quota costs two layers for full admissibility but three for this smaller prime bank. The deeper 38 conclusion above uses the larger checks, not the smaller wheel.

Structural input: the [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md). In this instance the count mode tells us how many hot gaps are forced; the marked-position mode tells us which cones can pass *both* the folding and wheel tests. The extension from ten marked words removes the need to restart the search at either later depth.

At depth 38, the two small-wheel survivors are reversals of `010120210122322125201343432101232105420`. Each exhausts **only 19**. Since the small wheel leaves exactly those two, adjoining 19 gives the sharp cutoff. Conversely 19 is mandatory in *every* sufficient wheel, not just in this extension of the small wheel. This is quota-sensitive: the five-hot result brings back 19, whereas 19 was unnecessary under the four-hot quota at its first binary depth.

[Replay](../04-computation/hadamard_gilbreath_five_hot_hulls_20261214.js).
