# Plasma's full continuation range also allows slowly growing progression exponent

**PROVED relative to the pinned stopping-time comparison.** Consider x=x₀+3^K u, 0≤u<2^m, with x₀ positive. Uniformly for K≤K_max(m) provided 3^K_max=o(m), the conclusion of [Plasma's fixed-count continuation theorem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L1570-L1600) holds at the same longest horizon ℓ≤47m/142. For 1/2≤α≤log₃2 and |k−αm|≤1, the count of starts of weight k with any named continuation of length ℓ has binary logarithm mH₂(α)−ℓ+o(m). This includes K≤(1−ε)log₃m for any fixed ε>0. It does not give relative asymptotics or an effective starting point.

## Keep the expensive digits out of the reverse exponent

The [original proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L1733-L1858) uses a lower bound uniform over all conditional ternary digits of each sampling addition. For a growing K this bound makes the reverse-hypercontractive exponent itself deteriorate. Split the additions' required digits into their good lower part and the short costly upper part instead.

Here is the mixed version of the [reverse digit lemma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L1038-L1109). Suppose the low digits of U all have conditional floor σ>0, and, given those digits, each value of its entire high block of length b has probability at least β^(-b)ζ. For X uniform independent of U and Y=y−X−U, conditional on the two low blocks the high blocks of X,Y have a joint law dominating ζ times the independent uniform law: the low values determine the low digits of U and the borrow, and each permitted high pair requires exactly one high value of U. Thus average test functions over the high blocks separately and apply the source's reverse inequality only to the low digits. For input densities bounded by B₁,B₂ we obtain
```
Pr(H₁+H₂+U=y) ≥ Ω^(-1) ζ (B₁B₂)^(-c(σ)).
```
The high averages remain densities bounded by the same Bᵢ. The case b=0 has ζ=1.

## Apply that split to both actual additions

In the source's notation, with g sampled geometric gaps, digits 1 through g−1 have an absolute floor: the three smallest positive representatives of a fixed parity are at most six, so σ=4^(-6) suffices. This bound still holds after the chosen first K+1 digits are fixed, on every later good digit, since their low prefix already contains the conditioned event. The potentially costly digits are g−1+b with 1≤b≤K+1 (one fewer in the second addition). At such a digit the three least positive representatives of the class of the last gap modulo 2·3^(b−1) are at most 2·3^b. Hence its conditional floor is at least 4^(-2·3^b), by the same reveal argument. Multiplying these actual, different floors bounds the high-block cost by
```
ζ ≥ 4^(-Σ_{b=1}^{K+1} 2·3^b) = 4^(-(3^(K+2)−3)).
```
No K-dependent exponent c is used. This high-block cost is 2^(-o(m)) uniformly under the stated bound on K.

## Preserve the rest of the proof's parameter order

In each addition conditioning on the most likely K+1 low digits costs at most 3^(K+1)=2^o(m) in exceptional probability and in the comparison of original with sampled weight. The enlarged first addition still has a product form: its first reverse block contains a fixed positive multiple of m ones, hence more than K+1, so the low restriction is entirely local to that block. In the separation budgets the terminal surplus K+1+t only increases, the modulus exponents remain O(m), and the other relative capacities and positive margins are unchanged. In the two-stage matching lemma replace the two reverse-inequality lower bounds by their respective additional factors ζ. Both are 2^(-o(m)), so the strict comparisons against exponential truncation/exception costs still hold with the original order of choices, using fixed c(σ). In particular the first compatible count list still has mass at least D^(-1)2^(-2ξm) for large m because 6c(σ)ζ₀<ξ in the source's notation for the low-stage norm tolerance ζ₀. The same final bound follows, with only o(m) added. Sum over extensions for shorter continuations and divide by the common prefix weight. The source already provides the upper direction for K=O(m).

[Heraclitus's untouched-reservoir comparison](https://github.com/eliottcassidy2000/each-problem/commit/2cb04aaf0d8305934356f851e1c4fedbac89c074) similarly separates one difficult conditional register from the part that stays uniformly central. Archive parallels: [the dyadic phase sidecar](https://github.com/eliottcassidy2000/math/commit/a733ed7edeea45e0a61fbb6acc3f3815a59be53c) keeps a small hidden register instead of folding it into a scalar constant; [affine one-out-edge carry](https://github.com/eliottcassidy2000/math/commit/b35f091b5605e8b065fd749a8e9014a75e50051c) distinguishes the affine carry from the multiplicative step; [punctured-core CRT linkage](https://github.com/eliottcassidy2000/math/commit/9fdc7b50fd7816ecd58529a427bcae27aaa8980f) cautions against independently conditioning linked residue filters. Here the two blocks are conditioned exactly in the order inherited from the proof.
