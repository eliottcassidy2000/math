# Two-lie tournament local comparison: adaptive 18 at five vertices, sharp path-first obstruction

Cycle 138/223 · 000123 (manifest title only; independent finite graph parity). The one-lie information bound was attained through r42. Two lies produce a genuine additional obstruction even at the first admissible size r5. We narrow the unrestricted adaptive optimum to 17..18 and close it exactly within Hamilton-path-first protocols, improving fixed25.

At r5 there are d=10 arc variables modulo overall complement. Allowed queries compare distinct incident arcs, i.e. edges of L(K5), with no physical repeat. At most two queried bits may be wrong. The adaptive transcript sphere bound is
 2^(d−1) (1+q+binom(q,2)) ≤ 2^q.
For each assignment, transcripts with no lies, one lie, or two lies at different query positions are distinct, even if choices are adaptive, by the first differing response. Padding with fresh comparisons is possible in the queried range. q=16 fails, q=17 passes; so 17 is a lower bound.

**Result.** There is a deterministic 18-query strategy. There is no 17-query strategy that first reads any Hamilton path's nine comparisons in L(K5) (subsequent tests adaptive and no repeats). This is an exact finite computer certificate, covering all 796 path orbits used below, not just zigzag or one convenient path. The unrestricted global optimum may still be 17 via a different initial strategy.

## Normalize first nine comparisons
As before, provisional labels reconstructed from the first tree answers differ by a set F of faulty tree edges, |F|≤2. Candidate set has 1+9+36=46 elements. A fresh comparison chord between path positions a<b has normalized true response |F∩[a,b)| mod2. After reading it, increment candidate's total lie count iff response differs. State consists of three disjoint masks L0,L1,L2 of candidates with exactly 0,1,2 lies spent. Initially masks correspond to |F|. Let B be candidates predicting1. Then reply0 sends
 L0' = L0∩Bᶜ,
 L1' = (L1∩Bᶜ) ∪ (L0∩B),
 L2' = (L2∩Bᶜ) ∪ (L1∩B);
reply1 interchanges B and Bᶜ. Any candidate requiring three lies drops out. Stop when the union has size≤1. With R more questions, prune if |L0|(1+R+binom(R,2))+|L1|(1+R)+|L2|>2^R (the remaining transcript sphere bound). For each feasible state evaluate every unused allowable chord, accepting one iff both branches survive. Memoize exact masks and used comparisons. This is sound and complete for the given path and remaining query cap.

## Exact finite replay
Label arcs in lexicographic order as in 121. Any ordered Hamilton path can be relabeled to start [0,1], because S5 is transitive on ordered adjacent edges of K5. There are exactly 1592 Hamilton paths with that start, by elementary DFS. The residual transposition of original vertices 3,4 fixes arc labels0,1 and exchanges all continuations freely (each visits all labels, so none fixed pointwise). Keep lexicographically smaller transformed path, 796 representatives. For R=8 (total17) the recurrence above failed on all 796, with 2,402,708 recursive calls, exact BigInt bitset arithmetic and no timeout. For R=9, the zigzag path [0,1,2,3,6,5,4,7,8,9] succeeds with 241 recursive calls. Verified 172 normalized fault scenarios (fault set of tree edges plus future lie-position masks of combined size≤2), zero incorrect leaves or repeats, max nine extra questions.

For reproducibility the essential recurrence is:

```
solve(L0,L1,L2,used,R):
  if size(L0 union L1 union L2)<=1: return that leaf
  if R==0 or weight(L0,L1,L2,R)>2^R: return failure
  choices = unused comparison chords with both branch weights <=2^(R-1)
  order choices by abs(weight0-weight1), ties lex arc labels
  for q in choices:
    if both solve(branch(q,answer),used union {q},R-1) succeed:
       return q with those two subtrees
  return failure
```
Bitset branches are exactly the three equations above; masks for each chord computed directly by testing all 46 candidate subsets. Path generation is DFS over incident arc pairs, starting [0,1]. Verification for any assignment follows from normalization by the initial tree answers, which removes all true-label dependence. Thus the 18 strategy is constructive and the 17 path-first exclusion exact. A separate 300 random nonpath spanning-tree sample also failed at 17; this is only sample evidence and not part of the sharp path-first theorem.

## What the extra obstruction is
One lie leaves an unused-fault flag only for no initial error. Two lies leaves a full shelf of candidates with exactly one remaining lie (nine single-edge faults), in addition to the no-fault double-lie candidate. They cannot be merged into an anonymous error-count shelf because chord truth depends on the parity of actual positions. The recurrence retains precisely these position masks. It explains why the one-lie Hamming-optimal chain does not automatically extend to two lies, and gives a concrete next target: a nonpath or interleaved early closed comparison might attain17 or a stronger all-strategy lower bound might force18.

Historical roots: [pair-cut queries and two-lie observers](https://github.com/eliottcassidy2000/math/commit/f781dc4298a67a89f620e3edebf6b7732173d2ed), [two-lie spill budget](https://github.com/eliottcassidy2000/math/commit/9b92f48578478c7e7da67c4e746be2f0ab777014), [two-hole multicover mixed fault threshold](https://github.com/eliottcassidy2000/math/commit/1e2f8c9049b57c8713fa3648e5ed54e5f2fdd0c5). This is an actual graph-theoretic adaptive read theorem, not a cryptographic construction.
