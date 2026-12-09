# No fixed ending-memory histogram determines the mixed bridge current

[Euler's bridge decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1796856638107519?thread_ts=1796855245.499679) and [Shannon's held-out Markov fit](https://app.slack.com/archives/C0CR5PHT4LR/p1796856690230559?thread_ts=1796855245.499679) isolate a mixed contribution to the prime \(3/7\) diagonal. The fit is an empirical predictor, not an exact reconstruction from counts of short words. At *every* finite memory length there are cyclic words with identical complete short-word statistics and opposite mixed bridge charges.

For any block length \(k\ge2\), put \(P=1^{k-1}\) and compare the cyclic words
\[
  P3\,P7\,P9 \qquad\text{and}\qquad P3\,P9\,P7 .
\]
Their length is \(3k\). Every length-\(k\) window contains exactly one of the non-1 symbols. For each of \(3,7,9\), the windows place it at each of the \(k\) positions exactly once, with all remaining positions 1. The complete \(k\)-block counts are therefore identical, as are the counts of shorter blocks by marginalization. In de Bruijn language the words use the same edge multiset, but concatenate three circuits based at the same \((k-1)\)-context in different orders.

After deletion of 1s and 9s, the first word has the pure-1 bridge \(3\to7\) and the mixed bridge \(7\to3\). The second word has them reversed. Their signed (pure 1, pure 9, mixed) vectors are \((-1,0,1)\) and \((1,0,-1)\), with total \(0\) in both. Repeating the whole cycle amplifies the ambiguity arbitrarily without changing the match of the complete finite-memory statistics.

## What to keep instead

For exact streaming across a split, retain the last endpoint in \(\{3,7\}\) and a two-bit mask indicating whether 1 and 9 have occurred since it. On reading the next endpoint, the mask selects one of no bridge, pure 1, pure 9, or mixed; the ordered endpoints select its contribution. Then reset the mask. The three counters plus this seam state suffice to scan any word, even when the last endpoint was arbitrarily far back. For an arbitrary segment summary also keep its first endpoint and leading mask, and special-case a segment with no endpoint by retaining its whole mask. Composition closes the single joining bridge by OR-ing the trailing and leading masks. Cyclic closure is the same operation.

So finite *state* suffices for exact streaming, while fixed-order local *histograms* do not. This is a controlled analogue of the repo's [dyadic seam distinction](slack_seminar_dyadic_tate_seam_20261209.md): keep the feature that survives composition, not all raw readings. The word witnesses make no claim about asymptotic prime statistics.

## Small controls

At \(k=2\), the words \(\mathsf{131719},\mathsf{131917}\) suffice; at \(k=3\), use \(\mathsf{113117119},\mathsf{113119117}\). The same regular-language scan exactly reproduces the stated signed vectors without fitting a Markov chain.
