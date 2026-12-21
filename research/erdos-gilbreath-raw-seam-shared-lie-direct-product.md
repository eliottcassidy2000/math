# One shared lie across N prime-seam panels costs exactly 4N+3 reads

**PROVED (finite report model, arbitrary adaptive interleaving).** Take \(N\) independent blocks from [Euclid's 64-member consecutive-prime seam fibre](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md), and recover all \(N\) output lanes. Any one of the logical reports, from any panel, may be wrong. Each report is a distinct available raw or output bit; there are no rereads or cross-panel queries. The exact adaptive worst case is
\[
 4N+3 .
\]
The fixed cost is \(7N\). All choices are over independently selected actual prime blocks; this does not concatenate the blocks into a longer consecutive block.

This is an instance of a general linear direct-product law. In one block, let the hidden state range over a full binary vector space, reports be affine linear bits, and the desired output be an affine linear map of rank \(d>0\). Let \(L\) be the exact one-lie adaptive complexity of that block. In \(N\) independent copies, one globally shared lie requires at least
\[
 L+(N-1)(d+1).
\]
If the one-block optimum can certify the clean path using \(d+1\) reads, this bound is attained. Queries and repeated physical reports are marked by site, even if their linear forms agree. The proof is valid with arbitrary cross-block interleaving.

## Proof of the lower bound

Absorb fixed report offsets and follow the globally zero transcript. In block \(i\), after \(k_i\) local reads with query span \(V_i\), let \(r_i\) be the dimension of the output-form space modulo \(V_i\). This is exactly the noiseless complexity \(r_i\) left on the *consistent* transcript: output forms can finish a basis, and a binary decision tree cannot distinguish \(2^{r_i}\) distinct outputs in fewer reads. If output coordinates are not individually in the query menu, \(r_i\) is still a lower bound; the lower bound below only uses that direction. The quantity \(k_i+r_i\) is nondecreasing, since adjoining one form lowers \(r_i\) by at most one.

Consider the subsequence of reads from a single block on the global zero path. It defines a one-block strategy: keep the same local order while the transcript is linearly consistent, and upon the first inconsistent answer use the best *noiseless* continuation on the now-known one-lie candidate set. If the local transcript stays consistent, the syndrome can be translated to zero by an actual state, and the set of possible outputs is translated accordingly. In particular at the end of the local zero sequence, the global certificate implies that the local output is determined against one lie. Similarly, on the first inconsistent answer at a dependent query, the candidate set is a translate of the set obtained by flipping that one answer after all previous zeros. These statements use full realizability of the raw space and linearity, not independence of the individual reports.

Thus each block has a pivotal event on the zero transcript of at least one of two types:
1. a dependent query at local index \(k\), such that answering inconsistently forces \(c\) further local queries and \(k+c\ge L\);
2. a clean terminal local path of length \(k\ge L\), taking its last query as the event.

Otherwise the just-defined one-block strategy would have worst case less than \(L\). At a type-1 event the query span has rank at most \(k-1\), hence \(k+r_i\ge d+1\). At a type-2 event \(k\ge L\ge d+1\): no independent clean bank can certify a positive-rank linear output against one lie, and with at most \(d\) reads, dependence would leave output rank unread. Monotonicity preserves the bound \(k_i+r_i\ge d+1\) after each block's pivotal event.

Pick the **last** pivotal event in the global order. For type 1, answer inconsistently at that query. This localizes the sole lie to that block, and every other block's already-read answers are now truthful (zero). The remaining input sets are a Cartesian product. With only local queries, their noiseless worst cases add: the adversary in each independent block can choose a branch dropping that block's exact residual depth by at most one. Therefore the total cost is at least \(k+c+\sum_{j\ne i}(k_j+r_j)\ge L+(N-1)(d+1)\). If the last event is type 2, stay honest. On that zero transcript the remaining reads in each other block must at least certify its residual dimension, since the strategy's truthful decision subtrees on a linear consistent transcript must fix the output forms. Concretely, if the final query span fails to contain the output space, a nonzero vector in its kernel yields a second noiseless output on that same zero path. This gives the same bound.

## Upper bound and the actual phase fibre

Run an optimal single-block policy sequentially, with a designated clean path of length \(d+1\). Translate a consistent local transcript to zero as above. If the transcript becomes inconsistent, the lie is spent in that block; finish it and then use \(d\) noiseless reads in all remaining blocks. For this general upper bound, assume the menu contains sufficient output forms for a noiseless \(d\)-read basis. The worst case is at the last block or at a completely consistent run. The fixed lower bound separately charges every block its one-lie fixed budget, since altering that block alone cannot change any reports in the others.

Here \(d=3\), and \(L=7\) by Euclid's exact local replay. The outputs are an affine four-phase vector with a single known parity check; three of the phases have a second physical copy. Read all four phase bits. If they satisfy the check they are correct, because at most one of these reports was altered. If they fail, read the three available copies to identify the erroneous phase (if all three agree with their originals, it was the fourth). This attains one-block \((4,7)\) clean and worst-case costs and uses the three noiseless output reads after detecting any inconsistency. The theorem therefore gives exactly \(4N+3\). The product carries all \(2^{6N}\) raw assignments by using independently selected representatives of the verified fibre. It is a finite fault budget, not a leading-wall or prime-adjacency bound.

## One higher-row check saves one read even in the product

With Nemenyi's [next-row check](https://github.com/eliottcassidy2000/math/blob/62844aa164926c74edf8af094bda2dcea871a675/research/nemenyi-gilbreath-next-row-checks-sharp-phase-budget.md) available per block, the same formula is exactly **4N+2**. The one-block optimum is six even with arbitrary binary reports (restrict to one raw representative per output if needed); the given policy finishes the clean transcript after four. The XOR report is itself linear in the output phases, so the same last-pivotal-event proof applies even with all original raw reads still available. This extension concerns one lie and no erasure.
