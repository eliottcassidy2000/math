# The largest killed-minimum fiber is an exact Cayley number

For an ordered Cayley ledger on n named labels, record each merge by the larger of its two block minima. [The local window bias](https://github.com/eliottcassidy2000/math/blob/803f4eda7f559ab9799c02db3efa80f38068fa36/research/gilbreath-ledger-minimum-mark-word-local-bias.md) shows that the descending word has the largest fiber. Its exact size is
```
F_n = 2^(n−1) n^(n−3)  (n≥2),   F_1=1.
```
Thus its probability among uniform ordered Cayley ledgers is 2^(n−1)/(n·(n−1)!). The first sizes starting at n=2 are 1,4,32,400,6912. The ascending word's size is (n−1)!, so the comparison is not a Mallows law in inversion count.

## Descending-word cut and generating equation

Label the minima 0,…,n−1. The last mark is 1, so just before the last merge the two components contain 0 and 1 respectively. If the first has size a, choose its other a−1 labels from the n−2 labels ≥2. Both local word orders must be descending. Their interleaving is unique, because their marks are distinct and the full word is sorted. The connecting bridge has a(n−a) possible named endpoint pairs. Therefore
```
F_n = Σ_(1≤a<n) binom(n−2,a−1) a(n−a) F_a F_(n−a).
```
Write G(z)=Σ_(n≥1) F_n z^n/n!, and H=(zG')'. The recurrence is exactly G''=H², hence H=G'+zH². Differentiating gives (1−2zH) H'=2H² with H(0)=1. This integrates formally to log H=2zH. If U=log H then U=2z exp U; Lagrange inversion gives
```
[z^k]H = 2^k (k+1)^(k−1)/k!.
```
Since the coefficient at k=n−1 is nF_n/(n−1)!, the closed form follows.

The same split is an exact recursive counter for *any* mark word: if the last killed minimum is j, it specifies the minimum of the second component; all labels less than j belong to the first. Sum over those bipartitions, pass to each shore the induced subsequence of the given word, and multiply by the number of bridge endpoint pairs. The descending case is special because each induced subsequence is again descending and the answer depends only on its size.

The [diameter marks](https://github.com/eliottcassidy2000/math/blob/05ad3da500debd6afc1a8a9e16cdd1b5a36b4b8e/research/gauss-permutation-ledger-sharp-diameter-all-orders.md), the [ordered Cayley ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md), and the [unconditioned Borel cut clock](https://github.com/eliottcassidy2000/math/blob/30ba34dd80df5a6c7a24f31bffc665d54abbcd70/research/gauss-permutation-extreme-ledger-borel-cut-clock.md) describe different levels of the same merger. Here one freezes the entire word, then counts physical bridges, not consecutive-prime realizations.
