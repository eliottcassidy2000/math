# Powers of two force a logarithmic rise in the two-panel Mondrian cost

The [sharp lower envelope](https://github.com/eliottcassidy2000/math/blob/75d6192239fd0b543388ab148a458c1d7cfbdc74/research/mondrian-two-panel-sharp-two-fifths-logarithmic-dip.md) has logarithmic coefficient −2/5. In the very same two-24-panel full-cut grammar, at **N=2^k** one instead has

```
N/5 + k/5 − O(1) ≤ d_N ≤ N/5 + 3k/10 + O(log k).
```

Here d_N minimizes the exponent of 2 in the integer side, not the side itself. In particular the normalized logarithmic error genuinely changes sign infinitely often.

## Lower bound: the upper end of the valuation range matters

Use the exact three-spine ledger of the sharp envelope proof with its notation x,y,z,u, E_a,E_b,E_o. At N=2^k, every normalized width valuation lies in [−d,d−k]. This interval has length 2d−k, so each inner budget is at most 2d−k+O(1). Charging the difference Δ=|x−y| as before, their total is at most 4d−2k−Δ+O(1).

On the outer spine, let F=N/2. There are two possibilities for the sign of vertical changes:
- Negative: its vertical cuts start at odd counts and the final even index is N, so u=F and s₂(u)=1. The first-strip budget is E_o≤d.
- Positive: its vertical cuts start at even counts and the last included even index is N−2, so u=F−1 and s₂(u)=k−1. The first-strip valuation now grows *toward the upper endpoint*, giving E_o≤d−k. That loss pays for the large digit sum.

Thus E_o+s₂(u)≤d+O(1) in both directions. If the outer spine has no vertical changes, E_o=0 and s₂(u)≤k; the same estimate follows for large N from the previously proved linear lower bound on d. As in the sharp envelope proof, the remaining deficit s₂(x)+s₂(y)−s₂(z) is at most k+Δ+O(1). Summing these bounds in the ledger
`N=E_a+E_b+E_o+s₂(u)+s₂(x)+s₂(y)−s₂(z)+O(1)`
gives 5d≥N+k−O(1).

The exceptional case x=y with possible long double carries means equal even arm sizes. Equal starting cut choices then repeat a strip; opposite choices force both signed inner swings into a single interval of length 2d−k, by comparing native widths after the junction. This yields 3d≥N−O(k), stronger for large N. Zero inner length does not produce a growing carry run.

## Upper bound: balance at the periodic 2/5 address

Use the [one-late-prime construction](https://github.com/eliottcassidy2000/math/blob/97339aaabf67098f20921d6e4f81e692747d1a52/research/mondrian-two-panel-one-fifth-logarithmic-error-one-late-prime.md) with arms a,a+1, taking a even within 1 of 2N/5+k/10. This O(k) adjustment preserves the spacing and late-prime proof of perfection. Write s=s₂(a). The binary expansion of 2/5 is 0.01100110…; the adjustment changes only O(log k) low digits, possibly plus a bounded carry into the periodic prefix. Therefore s=k/2+O(log k).

With F=2^(k−1), the exact denominator budgets are
```
S = N−2a+s−1,
T−S+k = 3a−N−2s+k−18.
```
Both are N/5+3k/10+O(log k) at the chosen a. Their maximum clears the resulting square. This does not prove the optimal positive coefficient; it narrows it to [1/5,3/10] on the power-of-two subsequence.

The same carry has two different effects depending on whether it points toward the upper or lower valuation endpoint. This is the concrete overlap mark: counting set bits without the sign of the outer spine misses the logarithmic rise.
