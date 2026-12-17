# Flagged erasures add exactly their full cost on the most expensive coordinate

Extend the [all-error weighted CRT theorem](https://github.com/eliottcassidy2000/math/blob/917be0ad82ce4eb0ea8738baf5e39ca78403cda3/research/chebotarev-adaptive-weighted-crt-exact-all-error-budgets.md). For independent nontrivial coordinate alphabets with descending prices w₁,…,wₙ, let S=Σwᵢ and D=maxᵢ(wᵢ−Σⱼ₍ⱼ>ᵢ₎wⱼ). With up to t adversarial wrong reports and b flagged erasures, both budgets global and separately capped, the exact adaptive price is

```
(t+1)S + tD + b w₁.
```

There is no assumption that the errors and erasures happen on the same coordinate. For fixed banks the exact price is (2t+b+1)S. These conclusions concern repeatable observers; changing to a fixed inventory of nonrepeatable physical probes is a different problem.

## Upper and lower bounds

For the upper bound run the all-error optimal strategy on nonerased answers and repeat the same coordinate whenever the answer is an erasure. No flagged reply uses up the wrong-answer allowance. At most b extra reads occur, each costing at most w₁.

For the lower bound, restrict to bits. On every branch erase the first b attempts at a maximum-price coordinate; all other attempts get numerical answers. Simulate the resulting deterministic strategy as an ordinary all-error strategy by answering those b attempts internally with erasure symbols, charging nothing for them in the simulation. That simulation inherits every input and numerical error sequence. The all-error minimax theorem guarantees one simulated path of ordinary cost at least (t+1)S+tD. That path necessarily incurs all b erased attempts in the actual experiment: before success it must have at least one nonerased report from the maximum-price coordinate, since flipping an unread bit would give the same complete transcript with the same errors and erasures. Thus the selected path also pays exactly b w₁ above its ordinary cost. This proves additivity of the two worst-case costs instead of maximizing them on possibly different paths. The method is the [marked observation/error-layer distinction in atlas B04](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): preserve the erasure as a known event, not a wrong symbol that must be diagnosed.

For fixed banks, the natural product code has distance equal to the smallest repetition count on any coordinate; a pair differing there becomes indistinguishable with at most t mistakes per candidate and b erasures exactly when that distance is ≤2t+b. Equal repetitions attain the bound.

## Transfer condition for combined actions

Suppose the all-error lower bound for a family of general actions transfers via the published bit simulation, and each action rate is at least the sum of the prices of the hard coordinates it reveals. The same bit simulation works for disjoint global error and erasure budgets: if one of a simulated action's bit reads was erased, report the *whole* action erased; otherwise generate its ordinary report, which is wrong only if some simulated bit was wrong. Each actual bit error or erasure occurs within one action only. Thus any claimed cheaper combined-action strategy would contradict the independent-coordinate lower bound. When truthful coordinate observers are available at the stated prices, the upper bound transfers too. The same simulation transfers the fixed lower bound. This is a conditional application to the priced split-torus scope of the all-error theorem, not a classification of all possible local subgroup pairs.
