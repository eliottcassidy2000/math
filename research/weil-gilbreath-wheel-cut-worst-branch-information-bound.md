# A worst-branch lower bound for any extra binary readings at the wheel cut

The [297-state true-answer branch](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js), the [2,359-state opposite branch](https://github.com/eliottcassidy2000/math/blob/8c2d8b6e36394b41125b0450f5e1b5c0f7ca10aa/research/gilbreath-peak-bit-knowing-both-answers.md), and the [exact 2,289-state replacement optimum](https://github.com/eliottcassidy2000/math/blob/4bc9675b5c32ab495f7751b7cc648e104a6cfba8/research/riemann-gilbreath-peak-exact-fresh-width-2289-leaf-reduction.md) fit a common bound. This is worst-case conditioning on the **same initial relaxed language, output row, and cut**, not a statement about typical true prime tapes.

Let F be a fooling set of m accepted prefix–suffix pairs: for any two, at least one cross-splice is forbidden. Query the raw tape by a deterministic adaptive sequence of at most q binary queries. An adversary may change up to e replies. For each reachable transcript let its language contain precisely the output words consistent with some original raw tape and the allowed changes. Let w be the maximum exact cut width of these transcript languages. Then
```
w >= ceil( m * sum_(j=0…e) binom(q,j) / 2^q ).
```

**Proof.** Pad shorter query paths to length q with ignored reads. Pick one original raw tape for each of the m witness words. For a fixed tape, every choice of erroneous positions produces a transcript compatible with that tape. Even with adaptive queries these transcripts are distinct: at the first position where two error sets differ the earlier answers, and hence the question and its correct answer, are identical. Each selected word therefore belongs to at least sum binom(q,j) different transcript languages. In every one transcript, its surviving subset of F is still a fooling set, because conditioning never turns an originally forbidden word into an allowed one. Each rectangle of any exact graph at that cut can cover at most one such word. Double-counting (witness word, compatible transcript) gives the inequality. The same argument applies to a randomized procedure required to meet this exact worst-case bound for every fixed coin outcome; no statistical average-width claim is made.

With no faults, union of the two branch covers also implies that their widths sum to at least the original Boolean rank. In particular one branch of width at most 297 forces the other to need at least **1,992** states at that cut, independently of the measured runtime or number of tapes. The entropy split is a different statistic.

## Numbers for the peak fixture

Riemann's leaf-core proof gives both an exact cover and m=2,289 incompatible accepted pairs at the specified cut. Hence:

| desired width on every possible transcript | necessary noiseless bits | necessary bits with one bad reply |
| ---: | ---: | ---: |
| 297 | 3 | 6 |
| 275 | 4 | 6 |

These are lower bounds, not sufficient observation banks. With one bad reply and q=5, the worst branch requires at least **430** states; q=6 is the first not ruled out for width 297. The five-reply [anchor decoder](https://github.com/eliottcassidy2000/math/blob/47384c3d62a71eb4f7e9844b5bc1f9d71a718c94/research/weil-gilbreath-indexed-anchor-optimal-single-fault-parity-reads.md) and the [target-only recognizer](https://github.com/eliottcassidy2000/math/blob/7379f4ad5603db4163ba5c04989adde68b0fd9c0/research/hadamard-gilbreath-target-only-robust-anchor-reads.md) solve different tasks: they identify a named candidate or decide whether it is the target, rather than giving a uniform width guarantee on all candidates. Likewise the [eleven unindexed prime witnesses](https://github.com/eliottcassidy2000/math/blob/d79ee6652f6f4d2bc2f1a3a30c9718a83372b9e2/research/gauss-gilbreath-peak-unindexed-prime-bank-width61.md) are not eleven arbitrary binary queries with guaranteed cheap opposite branches.

This is the cut-width analogue of the Hamming packing principle, with the rectangle fooling set carrying the retained memory. [The entropy-blind collar](https://github.com/eliottcassidy2000/math/blob/b01dd459da8de18ef17e82ffed53149f03e0224f/research/euclid-gilbreath-peak-entropy-blindness-and-forced-collar.md) supplies an orthogonal location constraint: a balanced bit can give no width gain at all. Neither bound proves any global wheel cutoff or any actual-prime gap estimate.
