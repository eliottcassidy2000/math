# Fixed parity, random extreme marks: an exact safe-wall criterion

The [prime-parity nonextinction note](https://github.com/eliottcassidy2000/abstract-structures/blob/b45316a308cef44a7c8dc324b06c85a3fd59d8c1/abstract-concepts/gilbreath-parity-only-odd-even-extinction-prime-tape.md) fixes the parity tape and shows that parity cannot force the maximum away. The [biased iid wall note](gilbreath-cap-three-biased-extreme-random-wall-positive.md) randomizes both registers and proves positive safe probability. Here fix **any** one-sided parity tape x containing a 1, and randomize only the extreme/interior marks, independently with extreme probability 0<θ<1.

Let k_N be the first all-even Pascal-fold layer of x[0:N], with the empty fold allowed. Start the series after the first 1 of x, so k_N≥1. The infinite Gilbreath wall of the random cap-three heights has positive probability of safety **if and only if**
```
sum_N θ^(k_N) < infinity.
```
If the series diverges, almost surely infinitely many prefixes have a bad maximum window. This does not assume that the prime parity tape satisfies either side.

## Exact bad events

For a given N, let A_N be the event that its last k_N input marks are all extreme. At layer k_N−1 the parity row is entirely odd. The [all-depth extreme-window lemma](gilbreath-cap-three-alternating-layers-fibonacci-to-ten-step.md) implies that A_N forces apex 3 on the final k_N-window. If the whole odd row consists of 3s (in particular when k_N=N), its left boundary already fails. Otherwise it contains both 1 and 3, so the next layer is all even and nonzero and its first nonzero walks left. Either way the prefix is unsafe.

Conversely, after a certified prefix, any *first* failure at length N requires A_N. If k_N<N then the previous prefix has the same first-even layer: its parity at depth k_N−1 is still a nonempty all-odd row. The two prefixes have the same shallow wall and all but the last k_N-window. If k_N=N the only newly exposed wall entry is the odd apex, which can fail only at 3. Thus the event is not merely a sufficient reason for failure: once the old prefix passes, it is the only new one.

## Necessity without a disjoint-window assumption

P(A_N)=θ^(k_N). Disjoint windows are independent. If windows ending at i<j overlap, jointly being extreme requires all j−i new positions as well as the first full window. Therefore P(A_i∩A_j)≤P(A_i)θ^(j−i). The variance of the number of events through N is at most (1+2θ/(1−θ)) times its mean. If the mean tends to infinity, select a subsequence where it exceeds j², and apply Chebyshev and the first Borel–Cantelli lemma. Almost surely the event count is unbounded. This permits windows that nest, bunch or move their left endpoints backward.

## Sufficiency with an explicit starter

Choose a long finite starter, zero up to the first odd parity, 1 there, and afterward choose all interior values (1 or 2 according to parity). This is a safe cap-two starter and has positive probability. Choose it so the original series tail past its end is less than 1. Conditional on this starter, each A_N either intersects an interior starter symbol and is impossible, or is tested wholly beyond the starter and has its original probability. In fact if it overlaps the starter at all, a suffix window intersects its final interior symbol. The union bound and the first-failure characterization show positive conditional probability of never failing.

## Relation to the marked Pascal clock

With c_j=(Δ^j x)_0, one has k_N=1+max{j<N:c_j=1} whenever the prefix contains a 1. If the 1's of c occur at j_1<j_2<..., the series is exactly the sum of plateau lengths (j_(i+1)−j_i) weighted by θ^(j_i+1), apart from initial terms. For example any subexponential plateau length in j_i suffices for **every** θ<1; growth faster than θ^−j_i along infinitely many plateaus can force failure. If c has finitely many 1's, its final plateau makes the sum diverge. This is an exact statistic to measure on the actual prime parity tape, but random independent marks are an additional assumption and are not properties of the actual primes.
