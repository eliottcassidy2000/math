# Two wrong extra reads: exact even-size budget via the truthful frontier

In the clean-anchor XOR comparison model with distinct queried pairs and at most two arbitrary wrong answers, put m=ceil(3r/2) for r unresolved labels up to common flip. Then
```
D(r)=3r/2+3          for even r≥14,
ceil(3r/2)+2 ≤ D(r) ≤ ceil(3r/2)+3   for odd r≥15.
```
The upper bounds are the [two-cycle construction with the odd vertex insertion](./dark-circle-adaptive-two-error-three-overhead-all-large.md). The new lower bound watches the first time an all-truthful execution reaches minimum queried degree three, rather than counting its final edges alone.

## The first degree-three frontier

Fix any base word, and follow its truthful execution. It cannot terminate before every label has queried degree at least three: flipping a single lower-degree label could give the same transcript with at most two lies. Let q be the first query after which all degrees are at least three. Necessarily q≥m. Its edge uv touches at least one vertex which had degree two before the query, say u.

Now replay the same first q−1 answers and reverse just the q-th answer. The strategy makes the same q-th query because the prefix is unchanged. After that reversed answer there are two possibilities:
* the base word has spent one lie and has one left;
* the word with u flipped agrees with the reversed q-th answer and has spent exactly two lies on the two previously read pairs incident with u.

One additional comparison cannot resolve these possibilities. If it distinguishes them, the base word can spend its remaining lie to imitate the other; if it does not, both answer truthfully the same way. Thus this branch needs at least two further comparisons, giving D(r)≥q+2 and hence D(r)≥m+2 for either parity.

## Even parity adds one more

If q>m the preceding argument already gives D(r)≥m+3. If q=m and r is even, the queried graph at q has exactly degree three at every vertex (sum of degrees 2m=3r). Therefore *both* endpoints u,v of the q-th edge had degree two immediately before it. With the q-th answer reversed, we now have the base word with a lie in reserve, and the two alternatives obtained by flipping u or v separately, each with no lies left.

Every fresh comparison can test at most one of these two flips: the one pair that tests both is uv, already queried and unavailable. If the first extra comparison tests one flip, its answer agreeing with the base preserves the other flip and the base with its reserve lie **still unspent**. If the comparison tests neither, it likewise preserves at least two such possibilities. By the two-possibility argument a second extra comparison cannot always resolve them. Thus this execution requires q+3≥m+3 reads, and the explicit upper bound is optimal for even r.

The proof allows arbitrary adaptive computation and does not assume a predetermined first batch. It uses the distinct-pair rule only at the two-endpoint frontier. At odd r, attaining degree three exactly at m permits one vertex of degree four, so an edge into that exceptional vertex can leave only one flipped-endpoint alternative. The remaining one-read gap is not resolved here.
