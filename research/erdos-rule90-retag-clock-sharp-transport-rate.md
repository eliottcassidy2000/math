# A sharp transport rate for the Rule 90 retag clock

The [universal retag CDF](https://github.com/eliottcassidy2000/math/blob/a7357919ff165399b8d5483d309678143ec003b1/research/nemenyi-rule90-universal-retag-clock-limit.md) has worst-case uniform error of order (2/3)^k. The clock is closer in average displacement: for every fixed nonzero finite one-parity seed P, its clock measure on the 2^k grid has 1-Wasserstein distance of exact order 2^-k from the universal limit. In fact for shifted-spike seeds P=z^a(1+z)^s the leading constant is s+2/3.

Define N=2^k, w_P(j)=wt(P(1+z)^j) over F_2, A_P(T)=sum_{j<T}w_P(j), and let mu_{P,k} put probability w_P(j)/A_P(N) at j/N. The limit mu is the law of X with independent binary digits of one-probability 2/3. (The measure supported at j/N uses a right-continuous CDF; at grid endpoints its strict prefix is A_P(j)/A_P(N).)

## Upper bound by averaging the prefix recurrence

Let A_1 be the spike prefix and let A_P(2^k)=alpha 3^k+C for sufficiently large k, as in the cited dyadic calculation, with alpha>0. Set E(T)=A_P(T)-alpha A_1(T). The prefix recurrence in that note gives for 0<=t<N
```
E(N+t)=2 E(t)+C-2 C_k(t),    0<=C_k(t)<=C.
```
This is the same recursion used for the CDF supremum. Instead average over all indices T in a block: B_k=(1/N)sum_{0<=T<N}|E(T)|. The first half contributes B_k/2 and the second at most B_k+C/2. Hence B_(k+1)<=(3/2) B_k+C/2, so B_k=O_P((3/2)^k). On each interval [j/N,(j+1)/N), the two empirical CDFs use the prefixes at j+1. Replacing the average over 0,...,N-1 by 1,...,N adds at most C/N. Divide by A_P(N) and account for the normalizer difference C to obtain an integrated CDF discrepancy O_P(2^-k). The integrated discrepancy is exactly W_1 on the line (equivalently use the monotone quantile coupling).

For the spike, the first k bits of X have exactly the finite spike law, and the discarded tail has conditional law X'/N with X' an independent copy of X. Thus monotone coupling gives W_1(mu_{1,k},mu)=E(X')/N=2/(3N). The triangle inequality completes the upper bound for P.

## Universal lower bound and exact shifted constants

For any coupling of X to a variable supported on the grid, its displacement is at least the distance of X to the larger grid N^-1 Z. Its expectation is (1/N) E min(X',1-X')=2/(9N): condition on the first tail digit and use E(X')=2/3. No regularity of the finite seed is needed for this lower bound once the output clock lives on the grid.

If P=z^a(1+z)^s, the row weights are w_1(j+s). For N>s, the finite law differs in total variation by O_s(3^-k) from the spike grid measure translated by -s/N: the first s spike rows disappear, and s new rows j=N,...,N+s-1 enter with weights 2 w_1(j-N). The normalization also changes by O_s(1) before dividing by 3^k. The supports have uniformly bounded combined diameter, so this totals O_s(3^-k) in W_1. The translated spike remains below X in the bit-truncation coupling, giving
```
W_1(mu_{z^a(1+z)^s,k},mu) = (s+2/3)2^-k + O_s(3^-k).
```
Thus a shift that changes the visible clock discrepancy can leave the exponent of mean displacement unchanged. This is a synthetic Rule 90 result, not a claim about prime tapes or other cellular automata.
