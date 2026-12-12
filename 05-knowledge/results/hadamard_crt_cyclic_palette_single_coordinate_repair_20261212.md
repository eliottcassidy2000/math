# A cyclic CRT palette cannot be repaired by a partial single-coordinate rewrite

Continue the [cube dictionary](hadamard_erdos1192_crt_palette_unique_sink_dictionary_20261212.md) and [row-tag budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797048870959869). Suppose the original cyclic palette has a_i(b)=ε_(i+1)(b_(i+1)) with both bits represented at every prime. Keep all rows, all height labels, and all first-coordinate columns except one, called i. Allow the replacement a_i to be *any* function into F_(p_i), not necessarily Boolean. Then the entire palette passes the full-product separation test **if and only if the new a_i is constant**. Thus the optimal one-column in-place repair touches precisely
```
 (∏ p_j) · min(r_(i+1), p_(i+1)−r_(i+1)) / p_(i+1)
```
rows, where r_j counts one bit bank. A binary tag can be cheaper because it does not have to preserve the projection formula.

## Proof

A change only at height coordinate i must be separated there, since no other height changes. This forces a_i to be independent of its own height variable.

Now consider any proper contiguous interval D in the cyclic order ending at i. Compare words which differ exactly on D, flipping the bit at every entry in D. For every changed coordinate except i, its successor is also in D and its old first-coordinate bit flips. Thus separation can only be supplied at i, and the new label a_i has to agree at the two words. This gives invariance under arbitrary opposite-bit changes on each such interval.

For any j different from i and from its successor, take the interval from j to i. Flip all its bits, then flip back exactly the entries from the successor of j through i, returning those heights to their original values. Both operations preserve a_i by the preceding paragraph. The resulting word differs only at j, to an arbitrarily prescribed opposite-bit height. Any same-bit change can be realized by two opposite-bit changes. Therefore the replacement depends at most on height coordinate i+1.

Finally compare two words flipping every bit. No unchanged first-coordinate function protects any changed coordinate other than possibly i. Hence a_i must agree on any opposite-bit pair in its sole remaining input. This forces constancy, since both banks are nonempty. Conversely a constant at i destroys the only possible global cycle: if i is changed it protects the pair directly; if i is not changed, the changed set is proper, and a changed coordinate with unchanged successor protects the pair. Choosing the more frequent original bit as the constant minimizes the number of edited rows.

This does not assert the unrestricted minimum when several first-coordinate columns may change. It isolates the local budget for one physical rewrite without adding rows or tags.
